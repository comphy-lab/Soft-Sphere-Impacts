/**
Unit tests for `src-local/takeoff-detect.h` on synthetic traces.

    gcc -std=c99 -Wall -Wextra -I src-local tests/test_takeoff_detect.c -o /tmp/t -lm && /tmp/t
*/

#include <stdio.h>
#include <string.h>
#include <math.h>
#include "takeoff-detect.h"

static int failures = 0;

#define CHECK(cond, ...) do { if (!(cond)) { failures++; \
  fprintf (stderr, "FAIL %s:%d: ", __FILE__, __LINE__); \
  fprintf (stderr, __VA_ARGS__); fprintf (stderr, "\n"); } } while (0)

#define CLOSE(a, b, tol) (fabs ((a) - (b)) <= (tol))

static const TakeoffParams P = {0.004, 0.5, 1e-5, 10., 5e-4};

typedef struct { double hmin, vcm, ke; } Sample;
typedef Sample (*Trace) (double t);

typedef struct {
  TakeoffState s;
  int code;
  double t_end;
} Result;

static Result drive (Trace trace, TakeoffParams p) {
  Result r = {takeoff_initial(), TAKEOFF_CONTINUE, 0.};
  for (long n = 0;; n++) {
    double t = n*p.tlog;
    Sample x = trace (t);
    r.code = takeoff_update (&r.s, &p, t, x.hmin, x.vcm, x.ke);
    r.t_end = t;
    if (r.code != TAKEOFF_CONTINUE)
      return r;
  }
}

/**
A clean bounce. The gap closes linearly from 0.0202 to a floor of 0.001
and crosses h* = 0.004 at t = 0.0162, so contact starts at the sample
t = 0.0165. The velocity reverses at t = 1.5, before separation. The gap
reopens at t = 3 and crosses h* at t = 3.02925, so take-off is at the sample
t = 3.0295. Crossings sit between samples to avoid ties. */

static Sample clean_bounce (double t) {
  Sample x;
  if (t < 0.019)
    x.hmin = 0.0202 - t;
  else if (t < 3.)
    x.hmin = 0.001;
  else
    x.hmin = 0.001075 + 0.1*(t - 3.);
  x.vcm = t < 1.5 ? -1. + t/1.5 : 0.3*(t - 1.5)/1.5;
  x.ke = 1.;
  return x;
}

/**
The gap rises above h* while the sphere still moves toward the wall (a film
fluctuation at t in [0.5, 0.6]). That must not count as take-off. The real
separation is after t = 2.0002 with V_cm > 0. */

static Sample flicker (double t) {
  Sample x;
  x.hmin = t < 0.019 ? 0.0202 - t : 0.002;
  if (t > 0.5 && t < 0.6)
    x.hmin = 0.006;
  if (t > 2.0002)
    x.hmin = 0.006;
  x.vcm = t < 1. ? -0.5 : 0.2;
  x.ke = 1.;
  return x;
}

/**
V_cm turns positive at t = 1 while the film stays below h*: no take-off
until the gap opens after t = 2.5002. */

static Sample positive_in_contact (double t) {
  Sample x;
  x.hmin = t < 0.019 ? 0.0202 - t : (t < 2.5002 ? 0.003 : 0.01);
  x.vcm = t < 1. ? -0.5 : 0.1;
  x.ke = 1.;
  return x;
}

/**
A viscous arrest: contact at t = 0.0165, kinetic energy decays as
exp(-5 t) and reaches 1e-5 at t = ln(1e5)/5 ≈ 2.3026. */

static Sample arrest (double t) {
  Sample x;
  x.hmin = t < 0.019 ? 0.0202 - t : 0.001;
  x.vcm = -0.1*exp (-2.5*t);
  x.ke = exp (-5.*t);
  return x;
}

/**
A slow sticker that keeps some kinetic energy: contact, no take-off,
stop at tmax. */

static Sample sticky (double t) {
  Sample x;
  x.hmin = t < 0.019 ? 0.0202 - t : 0.002;
  x.vcm = 0.;
  x.ke = 0.5;
  return x;
}

/** The sphere never comes within h*. */

static Sample no_contact (double t) {
  (void) t;
  Sample x = {0.01, -0.1, 1.};
  return x;
}

/**
Round-trip the state through the text format of `takeoff-state`, as a
restart does. */

static TakeoffState round_trip (TakeoffState s) {
  char buf[512];
  TakeoffState q;
  snprintf (buf, sizeof buf, "%d %.17g %.17g %.17g %.17g %.17g %.17g %.17g",
            s.state, s.t_touch, s.t_off, s.vcm_off, s.hmin_off, s.hmin_low,
            s.ke0, s.t_stop);
  int n = sscanf (buf, "%d %lf %lf %lf %lf %lf %lf %lf", &q.state, &q.t_touch,
                  &q.t_off, &q.vcm_off, &q.hmin_off, &q.hmin_low, &q.ke0,
                  &q.t_stop);
  CHECK (n == 8, "round trip parsed %d fields", n);
  return q;
}

static Result drive_with_restart (Trace trace, TakeoffParams p, double t_restart) {
  Result r = {takeoff_initial(), TAKEOFF_CONTINUE, 0.};
  for (long n = 0;; n++) {
    double t = n*p.tlog;
    if (fabs (t - t_restart) < 0.5*p.tlog)
      r.s = round_trip (r.s);
    Sample x = trace (t);
    r.code = takeoff_update (&r.s, &p, t, x.hmin, x.vcm, x.ke);
    r.t_end = t;
    if (r.code != TAKEOFF_CONTINUE)
      return r;
  }
}

int main (void) {
  double tol = 1e-9;
  Result r;

  r = drive (clean_bounce, P);
  CHECK (r.code == TAKEOFF_STOP_BOUNCE, "clean: code %d", r.code);
  CHECK (!strcmp (takeoff_outcome (&r.s, r.code), "bounce"), "clean: outcome");
  CHECK (CLOSE (r.s.t_touch, 0.0165, tol), "clean: t_touch %.17g", r.s.t_touch);
  CHECK (CLOSE (r.s.t_off, 3.0295, tol), "clean: t_off %.17g", r.s.t_off);
  CHECK (CLOSE (takeoff_contact_time (&r.s), 3.013, tol),
         "clean: t_c %.17g", takeoff_contact_time (&r.s));
  CHECK (r.s.vcm_off > 0., "clean: vcm_off %g", r.s.vcm_off);
  CHECK (r.s.hmin_off > P.hstar, "clean: hmin_off %g", r.s.hmin_off);
  CHECK (CLOSE (r.s.hmin_low, 0.001, tol), "clean: hmin_low %g", r.s.hmin_low);
  CHECK (fabs (r.t_end - (r.s.t_off + P.tafter)) <= P.tlog + tol,
         "clean: stop %g", r.t_end);

  Result rr = drive_with_restart (clean_bounce, P, 1.2);
  CHECK (rr.code == r.code && rr.s.t_touch == r.s.t_touch &&
         rr.s.t_off == r.s.t_off && rr.t_end == r.t_end,
         "restart changes the result");

  r = drive (flicker, P);
  CHECK (r.code == TAKEOFF_STOP_BOUNCE, "flicker: code %d", r.code);
  CHECK (CLOSE (r.s.t_off, 2.0005, tol), "flicker: t_off %.17g", r.s.t_off);

  r = drive (positive_in_contact, P);
  CHECK (CLOSE (r.s.t_off, 2.5005, tol), "positive: t_off %.17g", r.s.t_off);

  r = drive (arrest, P);
  CHECK (r.code == TAKEOFF_STOP_ARRESTED, "arrest: code %d", r.code);
  CHECK (!strcmp (takeoff_outcome (&r.s, r.code), "no-bounce-arrested"),
         "arrest: outcome");
  CHECK (CLOSE (r.t_end, 2.303, tol), "arrest: stop %.17g", r.t_end);
  CHECK (takeoff_contact_time (&r.s) < 0., "arrest: t_c");

  r = drive (sticky, P);
  CHECK (r.code == TAKEOFF_STOP_TMAX, "sticky: code %d", r.code);
  CHECK (!strcmp (takeoff_outcome (&r.s, r.code), "no-takeoff-by-tmax"),
         "sticky: outcome");
  CHECK (CLOSE (r.t_end, 9.9995, tol), "sticky: stop %.17g", r.t_end);

  r = drive (no_contact, P);
  CHECK (r.code == TAKEOFF_STOP_TMAX, "no contact: code %d", r.code);
  CHECK (!strcmp (takeoff_outcome (&r.s, r.code), "no-contact"),
         "no contact: outcome");
  CHECK (r.s.t_touch < 0. && r.s.t_off < 0., "no contact: times");

  if (failures == 0)
    printf ("takeoff-detect: all checks passed\n");
  return failures != 0;
}
