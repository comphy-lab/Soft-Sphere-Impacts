/**
# Contact time of a Kelvin–Voigt sphere on a non-wetting wall

An axisymmetric Kelvin–Voigt sphere hits a rigid wall through a gas film.
The wall is the left boundary. It imposes no slip and keeps the volume
fraction at zero, so the sphere never wets the wall.

The scales are the sphere radius $R$, the impact velocity $V$ and the
sphere density $\rho$. The Weber number $We = \rho V^2 R/\gamma = 1$, so
these units are also capillary units. The inputs are

- $Oh = \eta/\sqrt{\rho\gamma R}$, the solvent (Kelvin–Voigt) viscosity of
  the sphere;
- $Ec = GR/\gamma$, the elastocapillary number, so the dimensionless
  modulus is $G/(\rho V^2) = Ec/We = Ec$.

The gas has $Oh_g = 10^{-5}$, the density ratio is $10^{-3}$ and gravity is
absent. $G$ and $\eta$ are independent. The elastic stress uses the
infinite-relaxation limit of `twoPhase-ve.h`. Build with `-DNEWTONIAN` to
remove the elastic stress entirely; at $Ec = 0$ the two builds use the same
adaptation criteria and should agree.

## Contact diagnostics

Every `tlog` the run records the minimum gap $h_{\min}$ between the interface
and the wall, the footprint radius (the largest radius at which the
interface is closer than $h^*$) and the centre-of-mass velocity $V_{cm}$,
positive away from the wall. Contact begins when $h_{\min} < h^*$. Take-off
is the first later time with $h_{\min} > h^*$ and $V_{cm} > 0$. The default
$h^* = 0.004R$.

The detector is in `src-local/takeoff-detect.h`. The run stops `TAFTER` after take-off, when the kinetic energy has decayed
below `KEFLOOR` times its initial value while in contact, or at `tmax`. It
then writes one row to `takeoff-summary.dat`.

## Usage

```
takeoff-kv Oh Ec [MAXlevel=12] [tmax=10] [hstar=0.004]
```
*/

#include "axi.h"
#include "navier-stokes/centered.h"
#ifdef NEWTONIAN
#include "twoPhase.h"
#else
#define INFINITE_RELAXATION
#include "twoPhase-ve.h"
#endif
#include "tension.h"
#include "takeoff-detect.h"

// Adaptation tolerances and domain; override at build time with -D.
#ifndef fErr
#define fErr (1e-3)
#endif
#ifndef VelErr
#define VelErr (1e-3)
#endif
#ifndef KErr
#define KErr (1e-3)
#endif
#ifndef AErr
#define AErr (1e-3)
#endif

#define WE (1.0)
#define OHGAS (1e-5)
#define RHO21 (1e-3)
#ifndef LDOMAIN
#define LDOMAIN (4.0)
#endif
#ifndef MINLEVEL
#define MINLEVEL (6)
#endif

// Initial centre: gap of 0.02R between the sphere and the wall.
#define XDIST (1.02)
#define R2DROP(x,y) (sq(x - XDIST) + sq(y))

// Wall-adjacent band kept at the maximum level under the footprint.
#define BANDX (0.0125)
#define BANDY (0.05)

// Run control.
#define TAFTER (0.5)
#define KEFLOOR (1e-5)
#define FTHR (1e-3)

#define tsnap (0.05)
#define tlog (5e-4)

u.t[left] = dirichlet(0.0);
f[left] = dirichlet(0.0);

/**
With `-DOPEN_BOUNDARIES` the top and right boundaries are open (outflow:
zero pressure and zero normal gradient of the normal velocity), as in the
driver of Sanjay, Chantelot & Lohse (J. Fluid Mech. 2023). Otherwise they
keep Basilisk's default closed (symmetry) condition. */

#ifdef OPEN_BOUNDARIES
u.n[right] = neumann(0.);
p[right] = dirichlet(0.);
u.n[top] = neumann(0.);
p[top] = dirichlet(0.);
#define OPEN_FLAG 1
#else
#define OPEN_FLAG 0
#endif

int MAXlevel;
double Oh, Ec, tmax, hstar;

#ifndef NEWTONIAN
scalar Gpd[];
#endif

/**
Contact state, written to `takeoff-state` with every log line so that a
restart from `dump` resumes the detection. */

static TakeoffState det;
static TakeoffParams detp;
static int stop_run = 0;
static int summary_written = 0;
static double vcm_last = 0.;

static void save_state (void) {
  if (pid() != 0)
    return;
  FILE * fp = fopen ("takeoff-state", "w");
  fprintf (fp, "%d %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
           det.state, det.t_touch, det.t_off, det.vcm_off, det.hmin_off,
           det.hmin_low, det.ke0, det.t_stop);
  fclose (fp);
}

static void load_state (void) {
  FILE * fp = fopen ("takeoff-state", "r");
  if (!fp)
    return;
  if (fscanf (fp, "%d %lf %lf %lf %lf %lf %lf %lf", &det.state,
              &det.t_touch, &det.t_off, &det.vcm_off, &det.hmin_off,
              &det.hmin_low, &det.ke0, &det.t_stop) != 8) {
    fprintf (ferr, "Cannot parse takeoff-state.\n");
    exit (1);
  }
  fclose (fp);
}

int main (int argc, char const * argv[]) {
  if (argc < 3 || argc > 6) {
    fprintf (ferr, "Usage: %s Oh Ec [MAXlevel] [tmax] [hstar]\n", argv[0]);
    return 1;
  }
  Oh = atof (argv[1]);
  Ec = atof (argv[2]);
  MAXlevel = argc > 3 ? atoi (argv[3]) : 12;
  tmax = argc > 4 ? atof (argv[4]) : 10.;
  hstar = argc > 5 ? atof (argv[5]) : 0.004;
#ifdef NEWTONIAN
  if (Ec != 0.) {
    fprintf (ferr, "The NEWTONIAN build requires Ec = 0.\n");
    return 1;
  }
#endif

  det = takeoff_initial();
  detp = (TakeoffParams){hstar, TAFTER, KEFLOOR, tmax, tlog};

  L0 = LDOMAIN;
  X0 = 0.; Y0 = 0.;
  init_grid (1 << MINLEVEL);

  if (pid() == 0)
    system ("mkdir -p intermediate");

  rho1 = 1.0; mu1 = Oh/sqrt(WE);
  rho2 = RHO21; mu2 = OHGAS/sqrt(WE);
  f.sigma = 1.0/WE;

#ifndef NEWTONIAN
  Gp = Gpd;
#endif

  fprintf (ferr, "Level %d tmax %g We %g Oh %g Ec %g Ohg %g hstar %g Ldomain %g "
           "fErr %g VelErr %g KErr %g AErr %g open %d\n", MAXlevel, tmax, WE, Oh,
           Ec, OHGAS, hstar, LDOMAIN, fErr, VelErr, KErr, AErr, OPEN_FLAG);
  run();
}

#ifndef NEWTONIAN
event properties (i++) {
  foreach ()
    Gpd[] = (f[] < 1e-6) ? 0.0 : Ec/WE;
}
#endif

event init (t = 0) {
  if (!restore (file = "dump")) {
    refine (R2DROP(x,y) < sq(1.03) && R2DROP(x,y) > sq(0.97) &&
            level < MAXlevel);
    fraction (f, 1. - R2DROP(x,y));
    foreach () {
      u.x[] = -1.0*f[];
      u.y[] = 0.0;
    }
  }
  else
    load_state();
}

/**
## Adaptation

At $Ec = 0$ the conformation fields are left out of the criteria, so the
elastic and `NEWTONIAN` builds refine identically. The wall band keeps the
gas film at the maximum level wherever the sphere lies within `BANDX` of
the wall. */

scalar KAPPA[];
event adapt (i++) {
  curvature (f, KAPPA);
#ifndef NEWTONIAN
  if (Ec > 0.)
    adapt_wavelet ((scalar *){f, u.x, u.y, KAPPA, conform_p.x.x,
                              conform_p.x.y, conform_p.y.y, conform_qq},
                   (double[]){fErr, VelErr, VelErr, KErr, AErr, AErr, AErr, AErr},
                   MAXlevel, MINLEVEL);
  else
#endif
    adapt_wavelet ((scalar *){f, u.x, u.y, KAPPA},
                   (double[]){fErr, VelErr, VelErr, KErr},
                   MAXlevel, MINLEVEL);

  double yband = -1.;
  foreach (reduction(max:yband))
    if (f[] > FTHR && x < BANDX + Delta && y + Delta > yband)
      yband = y + Delta;
  if (yband > 0.)
    refine (x < BANDX && y < yband + BANDY && level < MAXlevel);
}

/**
## Contact geometry

The minimum gap comes from the PLIC facets of interfacial cells. A full
cell touching the wall gives a zero gap. The footprint radius is the largest
radius with interface closer than `hstar`; `rfoot3` uses three smallest
cells instead, a threshold tied to the grid. */

static void contact_geometry (double * hmin, double * rfoot, double * rfoot3) {
  double hm = HUGE, rf = 0., rf3 = 0.;
  double h3 = 3.*L0/(1 << MAXlevel);
  foreach (reduction(min:hm) reduction(max:rf) reduction(max:rf3)) {
    if (f[] > 1. - FTHR) {
      if (x < Delta && hm > 0.)
        hm = 0.;
    }
    else if (f[] > FTHR) {
      coord n = interface_normal (point, f);
      double alpha = plane_alpha (f[], n);
      coord segment[2];
      if (facets (n, alpha, segment) == 2)
        for (int k = 0; k < 2; k++) {
          double xs = x + segment[k].x*Delta, ys = y + segment[k].y*Delta;
          if (xs < hm)
            hm = xs;
          if (xs < hstar && ys > rf)
            rf = ys;
          if (xs < h3 && ys > rf3)
            rf3 = ys;
        }
    }
  }
  *hmin = hm;
  *rfoot = rf;
  *rfoot3 = rf3;
}

static void write_summary (const char * outcome) {
  if (summary_written)
    return;
  summary_written = 1;
  if (pid() != 0)
    return;
  double tc = takeoff_contact_time (&det);
  FILE * fp = fopen ("takeoff-summary.dat", "w");
  fprintf (fp, "Oh Ec level hstar t_touch t_off t_c vcm_off vcm_end hmin_min "
           "hmin_off_cells t_end outcome\n");
  fprintf (fp, "%g %g %d %g %.6g %.6g %.6g %.6g %.6g %.6g %.4g %.6g %s\n",
           Oh, Ec, MAXlevel, hstar, det.t_touch, det.t_off, tc, det.vcm_off,
           vcm_last, det.hmin_low, det.hmin_off/(L0/(1 << MAXlevel)), t,
           outcome);
  fclose (fp);
  fprintf (ferr, "SUMMARY %s t_touch %g t_off %g t_c %g vcm_off %g\n",
           outcome, det.t_touch, det.t_off, tc, det.vcm_off);
}

/**
## Outputs

Snapshots include pressure for force post-processing. */

event writingFiles (t = 0, t += tsnap; t <= tmax) {
  p.nodump = false;
  dump (file = "dump");
  char nameOut[80];
  sprintf (nameOut, "intermediate/snapshot-%5.4f", t);
  dump (file = nameOut);
  if (stop_run)
    return 1;
}

event logWriting (t = 0, t += tlog; t <= tmax) {
  double ke = 0., Vcm = 0., Xcm = 0., vol = 0.;
  foreach (reduction(+:ke) reduction(+:Vcm) reduction(+:Xcm) reduction(+:vol)) {
    double dv = 2*pi*y*sq(Delta);
    ke += dv*0.5*rho(f[])*(sq(u.x[]) + sq(u.y[]));
    Vcm += dv*f[]*u.x[];
    Xcm += dv*f[]*x;
    vol += dv*f[];
  }
  Vcm /= vol;
  Xcm /= vol;
  vcm_last = Vcm;

  double hmin, rfoot, rfoot3;
  contact_geometry (&hmin, &rfoot, &rfoot3);

  int code = takeoff_update (&det, &detp, t, hmin, Vcm, ke);

  if (pid() == 0) {
    static FILE * fp = NULL;
    if (!fp) {
      int fresh = (i == 0);
      fp = fopen ("log", fresh ? "w" : "a");
      if (fresh) {
        fprintf (fp, "Level %d tmax %g We %g Oh %g Ec %g Ohg %g hstar %g Ldomain %g "
                 "fErr %g VelErr %g KErr %g AErr %g open %d\n", MAXlevel, tmax,
                 WE, Oh, Ec, OHGAS, hstar, LDOMAIN, fErr, VelErr, KErr, AErr,
                 OPEN_FLAG);
        fprintf (fp, "i dt t ke Vcm Xcm hmin rfoot cells wall state mgp mgpf mgu rfoot3\n");
      }
    }
    fprintf (fp, "%d %g %g %g %g %g %g %g %ld %g %d %d %d %d %g\n", i, dt, t,
             ke, Vcm, Xcm, hmin, rfoot, (long) grid->tn, perf.t, det.state,
             mgp.i, mgpf.i, mgu.i, rfoot3);
    fflush (fp);
    fprintf (ferr, "%d %g %g %g %g %g %g %d\n", i, dt, t, ke, Vcm, hmin,
             rfoot, det.state);
  }
  save_state();

  if (code != TAKEOFF_CONTINUE) {
    write_summary (takeoff_outcome (&det, code));
    stop_run = 1;
  }

  if (stop_run) {
    dump (file = "dump");
    tmax = t;
    return 1;
  }
}

/**
Safety net: if the run ends without a summary, record the last state. */

event finish (t = end) {
  write_summary (takeoff_outcome (&det, TAKEOFF_STOP_TMAX));
}
