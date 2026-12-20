/**
 * drop_impact_viz.c — 四叉树网格可视化数据导出程序
 *
 * 在 drop_impact.c 的物理模型与数值设置基础上，于 t=0 与 t=0.6 增加网格
 * 与界面导出事件，用于绘制真实自适应网格（论文图 2）：
 *   mesh_t0.dat   / mesh_t06.dat   ：每个叶子网格单元一行 "x0 y0 Delta level"
 *   facets_t0.dat / facets_t06.dat ：对应时刻的界面线段
 *
 * 编译示例
 *   qcc -disable-dimensions -O2 -fopenmp -DWE=15 -DVSTAR=1 \
 *       -DMAXLEVEL=10 -DLBOX=5 -DTEND=0.7 -DHIT=1 \
 *       -autolink drop_impact_viz.c -o sim_viz -lm
 */
#include "axi.h"
#include "navier-stokes/centered.h"
#define mu(f)  (1./(clamp(f,0,1)*(1./mu1 - 1./mu2) + 1./mu2))
#include "two-phase.h"
#include "navier-stokes/conserving.h"
#include "tension.h"
#include "reduced.h"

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
# define LBOX 5.
#endif
#ifndef MAXLEVEL
# define MAXLEVEL 10
#endif
#ifndef TEND
# define TEND 0.7
#endif

scalar f2[];          // 入射液滴标记，用于初始化速度场
double Rs;            // 附着半球液滴半径

// 边界条件：壁面 x=0 无滑移，对称轴 y=0 径向速度为零，远场为出流
u.n[left]   = dirichlet (0.);
u.t[left]   = dirichlet (0.);
u.n[bottom] = dirichlet (0.);
p[right]    = dirichlet (0.);
p[top]      = dirichlet (0.);

int main (void)
{
  size (LBOX);
  init_grid (64);
  rho1 = 1.;
  rho2 = 1./RHOR;
  mu1  = 1./RE;
  mu2  = mu1/MUR;
  f.sigma = 1./WE;
  G.x = -BO/WE;
  TOLERANCE = 1e-4;
  NITERMAX = 300;
  Rs = pow (VSTAR/4., 1./3.);
  run();
}

// 初始化：在液滴邻域加密至 MAXLEVEL，并设置两液滴的体积分数与入射速度
event init (t = 0)
{
  double Ri = 0.5, xc = Rs + GAP + Ri;
  refine (sq(x) + sq(y)     < sq (Rs + 0.2) && level < MAXLEVEL);
  refine (sq(x - xc) + sq(y) < sq (Ri + 0.2) && level < MAXLEVEL);
  fraction (f, union (sq(Rs) - sq(x) - sq(y),
                      sq(Ri) - sq(x - xc) - sq(y)));
  fraction (f2, sq(Ri) - sq(x - xc) - sq(y));
  foreach()
    u.x[] = - f2[];
}

// 自适应加密：体积分数与速度场小波容差分别为 1e-4 与 1e-2
event adapt (i++)
{
  adapt_wavelet ((scalar *){f, u.x, u.y},
                 (double[]){1e-4, 1e-2, 1e-2}, MAXLEVEL, 6);
}

/* ---------- 四叉树网格与界面导出 ---------- */
void dump_mesh (const char * mname, const char * fname)
{
  FILE * fp = fopen (mname, "w");
  foreach_leaf()
    fprintf (fp, "%g %g %g %d\n", x - Delta/2., y - Delta/2., Delta, level);
  fclose (fp);
  fp = fopen (fname, "w");
  output_facets (f, fp);
  fclose (fp);
  fprintf (ferr, "MESH_DUMP %s at t=%g\n", mname, t);
}

// 在初始时刻 t=0 与接触时刻 t=0.6 D/V 导出网格与界面数据
event dump_t0 (t = 0)    { dump_mesh ("mesh_t0.dat",  "facets_t0.dat"); }
event dump_t06 (t = 0.6) { dump_mesh ("mesh_t06.dat", "facets_t06.dat"); }
