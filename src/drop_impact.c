/**
 * drop_impact.c — 液滴撞击壁面附着液滴的轴对称 VOF 求解器
 *
 * 物理模型
 *   直径 D=1 的入射液滴以初速度 V=1 沿对称轴下落，撞击刚性壁面（x=0）上
 *   体积比为 V* 的半球形附着液滴。长度、速度与液体密度无量纲化：
 *   D=1、V=1、rho_l=1，时间单位为 D/V。坐标系采用 Basilisk axi.h 约定：
 *   x 为轴向（壁面位于 x=0），y 为径向（对称轴为 y=0）。
 *
 * 编译期参数（可用 qcc -D<NAME>=<VALUE> 覆盖）
 *   WE       Weber 数 rho V^2 D / sigma
 *   RE       Reynolds 数 rho V D / mu_l
 *   RHOR     液气密度比 rho_l / rho_g（水--空气约 850）
 *   MUR      液气黏度比 mu_l / mu_g（水--空气约 55）
 *   BO       Bond 数 rho g D^2 / sigma，重力加速度 g = BO / WE
 *   VSTAR    体积比 V* = Vp / Vi；半球靶液滴半径 Rs/D = (VSTAR/4)^(1/3)
 *   GAP      初始时刻入射液滴底面与附着液滴顶点的间距（以 D 计）
 *   LBOX     正方形计算域边长，域为 [0, LBOX]^2
 *   MAXLEVEL 四叉树自适应网格最高加密层级
 *   TEND     终止时刻
 *   HIT      1：含入射液滴的撞击算例；0：仅含附着液滴的平衡检验算例
 *
 * 数值设置
 *   1) 同种液体、互溶、等温、无相变；
 *   2) 接触角 90°：半球形附着液滴为毛细平衡形状，体积分数场在壁面采用
 *      零梯度外推；
 *   3) 气膜排液未解析：气膜厚度小于网格尺度时 VOF 界面直接聚并，其网格
 *      敏感性由收敛性检验单独评估；
 *   4) 重力项采用 reduced.h 的静水平衡格式离散，以抑制虚假静水压力。
 *
 * 输出
 *   stderr: LOG  t dt KE Esigma Eg Vol apex crown Fwall   每步诊断
 *           SAT  t nclusters v1 v2 ...                   液相连通域统计
 *   f.gif.ppm: 界面形态帧序列（output_ppm 输出的多帧原始 PPM）
 *   facets.dat: 界面线段，帧头为 "# t <t>"
 */

#include "axi.h"
#include "navier-stokes/centered.h"

// 黏度按体积分数作调和平均，以提高大密度比下的稳定性
#define mu(f)  (1./(clamp(f,0,1)*(1./mu1 - 1./mu2) + 1./mu2))
#include "two-phase.h"
#include "navier-stokes/conserving.h"
#include "tension.h"
#include "reduced.h"
#include "tag.h"

// --- 无量纲参数 ---
#ifndef WE
# define WE  15.
#endif
#ifndef RE
# define RE  2000.
#endif
#ifndef RHOR
# define RHOR 850.
#endif
#ifndef MUR
# define MUR  55.
#endif
#ifndef BO
# define BO  0.5
#endif
#ifndef VSTAR
# define VSTAR 1.
#endif
#ifndef GAP
# define GAP  0.3
#endif
#ifndef LBOX
# define LBOX 4.
#endif
#ifndef MAXLEVEL
# define MAXLEVEL 10
#endif
#ifndef TEND
# define TEND 8.
#endif
#ifndef HIT
# define HIT 1
#endif

scalar f2[];          // 入射液滴标记，用于初始化速度场
double Rs;            // 附着半球液滴半径

// --- 边界条件 ---
u.n[left]   = dirichlet (0.);   // 壁面 x=0：法向无穿透
u.t[left]   = dirichlet (0.);   // 壁面：无滑移
u.n[bottom] = dirichlet (0.);   // 对称轴 y=0：径向速度为零
p[right]    = dirichlet (0.);   // 远场出流
p[top]      = dirichlet (0.);   // 远场出流
// f 在边界采用零梯度外推，壁面处等效镜像对称，对应 90° 接触角，与半球毛细平衡一致

int main (void)
{
  size (LBOX);
  init_grid (64);

  rho1 = 1.;            // 液相密度
  rho2 = 1./RHOR;       // 气相密度
  mu1  = 1./RE;         // 液相动力黏度
  mu2  = mu1/MUR;       // 气相动力黏度
  f.sigma = 1./WE;      // 表面张力系数
  G.x = -BO/WE;         // 重力加速度；Bo = ρgD²/σ = g·We

  TOLERANCE = 1e-4;     // 压力泊松收敛容差
  NITERMAX  = 300;

  Rs = pow (VSTAR/4., 1./3.);   // 由 (2/3)πRs^3 = V* (π/6) 得 Rs/D = (V*/4)^(1/3)

  run();
}

// --- 初始化 ---
event init (t = 0)
{
  double Ri = 0.5, xc = Rs + GAP + Ri;

  // 初始时刻在液滴邻域加密至 MAXLEVEL，保证界面几何解析
  refine (sq(x) + sq(y)     < sq (Rs + 0.2) && level < MAXLEVEL);
  if (HIT)
    refine (sq(x - xc) + sq(y) < sq (Ri + 0.2) && level < MAXLEVEL);

  // 附着液滴：球心位于壁面与对称轴交点 (x=y=0)，与计算域求交后得到半球
  // fraction 填充 level-set 函数为正的区域（'25-02-26 版本约定）
  if (HIT) {
    fraction (f, union (sq(Rs) - sq(x) - sq(y),
                        sq(Ri) - sq(x - xc) - sq(y)));
    fraction (f2, sq(Ri) - sq(x - xc) - sq(y));
  }
  else {
    fraction (f, sq(Rs) - sq(x) - sq(y));
    foreach()
      f2[] = 0.;
  }

  // 入射液滴以 V=1 沿 -x 下落，附着液滴与气相静止
  foreach()
    u.x[] = - f2[];
}

// --- 自适应加密 ---
event adapt (i++)
{
  adapt_wavelet ((scalar *){f, u.x, u.y},
                 (double[]){1e-4, 1e-2, 1e-2}, MAXLEVEL, 6);
}

// --- 每步诊断 ---
event diagnostics (i++)
{
  double ke = 0., vol = 0., fw = 0., es = 0., eg = 0.;
  double apex = -HUGE, crown = -HUGE;
  foreach (reduction (+:ke) reduction (+:vol) reduction (+:fw)
           reduction (+:es) reduction (+:eg)
           reduction (max:apex) reduction (max:crown)) {
    // rho[] 与 dv() 均含轴对称度量因子，动能积分须使用物理密度
    double rhoph = f[]*rho1 + (1. - f[])*rho2;
    ke  += 0.5*rhoph*(sq(u.x[]) + sq(u.y[]))*dv();
    vol += f[]*dv();
    if (f[] > 1e-6 && f[] < 1. - 1e-6) {
      if (x + Delta/2. > apex)  apex  = x + Delta/2.;   // 界面最高点
      if (x < Rs + 0.25 && y + Delta/2. > crown)
        crown = y + Delta/2.;                            // 近壁最大径向铺展半径（液冠半径）
      // 表面能：界面线段长度 Delta 乘质心半径（轴对称形式，与 dv() 一致）
      coord n = interface_normal (point, f), p;
      double alpha = plane_alpha (f[], n);
      double len = plane_area_center (n, alpha, &p);
      es += len*Delta*(y + p.y*Delta);
    }
    // 重力势能（reduced 形式，g 沿 -x）
    eg += rhoph*(-G.x)*x*dv();
    if (x - Delta/2. < Delta/4.)     // 紧邻壁面的网格单元
      fw += p[]*y*Delta;             // 壁面压力积分（轴对称形式，无 2π 约定）
  }
  fprintf (ferr, "LOG %g %g %g %g %g %g %g %g %g\n",
           t, dt, ke, es, eg, vol, apex, crown, fw);
}

// --- 液相连通域识别（每 0.2 D/V 采样）---
event satellites (t = 0.8; t += 0.2; t <= TEND)
{
  scalar m[];
  foreach()
    m[] = f[] > 0.5;
  int n = tag (m);
  double vol[n];
  for (int i = 0; i < n; i++) vol[i] = 0.;
  foreach()
    if (m[] > 0)
      vol[(int)(m[] - 1.)] += f[]*dv();
  fprintf (ferr, "SAT %g %d", t, n);
  for (int i = 0; i < n; i++)
    fprintf (ferr, " %g", vol[i]);
  fprintf (ferr, "\n");
}

// --- 场输出 ---
event movies (t += 0.05)
{
  // 输出界面形态帧序列。文件名使用 .gif 后缀：若未安装 ffmpeg，
  // Basilisk 将其回退为多帧追加的原始 PPM 文件 f.gif.ppm；使用 .ppm 后缀则逐帧覆盖。
  output_ppm (f, file = "f.gif", n = 512,
              box = {{0,0},{LBOX,LBOX}}, min = 0, max = 1);
}

// 输出界面线段，用于提取界面轮廓与几何量
event facets_out (t += 0.1)
{
  FILE * fp = fopen ("facets.dat", "a");
  fprintf (fp, "# t %g\n", t);
  output_facets (f, fp);
  fclose (fp);
}
