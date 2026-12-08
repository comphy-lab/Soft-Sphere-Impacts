/**
# Contact and take-off detection

A pure state machine on the sampled minimum wall gap $h_{\min}(t)$, the
centre-of-mass velocity $V_{cm}(t)$ (positive away from the wall) and the
kinetic energy. It uses no Basilisk fields, so it compiles as plain C for
unit tests.

- Contact starts at the first sample with $h_{\min} < h^*$.
- Take-off is the first later sample with $h_{\min} > h^*$ and
  $V_{cm} > 0$. The sphere is then airborne for the rest of the run.
- The run stops `tafter` after take-off, when the kinetic energy falls below
  `kefloor` times its initial value during contact, or at the last sample
  before `tmax`.
*/

#ifndef SOFT_SPHERE_TAKEOFF_DETECT_H
#define SOFT_SPHERE_TAKEOFF_DETECT_H

#include <math.h>

enum { TAKEOFF_APPROACH = 0, TAKEOFF_CONTACT = 1, TAKEOFF_AIRBORNE = 2 };

enum {
  TAKEOFF_CONTINUE = 0,
  TAKEOFF_STOP_BOUNCE,
  TAKEOFF_STOP_ARRESTED,
  TAKEOFF_STOP_TMAX
};

typedef struct {
  double hstar, tafter, kefloor, tmax, tlog;
} TakeoffParams;

typedef struct {
  int state;
  double t_touch, t_off, vcm_off, hmin_off, hmin_low, ke0, t_stop;
} TakeoffState;

static inline TakeoffState takeoff_initial (void) {
  TakeoffState s = {TAKEOFF_APPROACH, -1., -1., 0., 0., HUGE_VAL, -1.,
                    HUGE_VAL};
  return s;
}

/**
Advance the state with one sample and return a stop code. */

static inline int takeoff_update (TakeoffState * s, const TakeoffParams * p,
                                  double t, double hmin, double vcm,
                                  double ke) {
  if (s->ke0 < 0.)
    s->ke0 = ke;
  if (s->state >= TAKEOFF_CONTACT && hmin < s->hmin_low)
    s->hmin_low = hmin;

  if (s->state == TAKEOFF_APPROACH && hmin < p->hstar) {
    s->state = TAKEOFF_CONTACT;
    s->t_touch = t;
    s->hmin_low = hmin;
  }
  else if (s->state == TAKEOFF_CONTACT && hmin > p->hstar && vcm > 0.) {
    s->state = TAKEOFF_AIRBORNE;
    s->t_off = t;
    s->vcm_off = vcm;
    s->hmin_off = hmin;
    s->t_stop = t + p->tafter;
  }

  if (s->state == TAKEOFF_AIRBORNE && t >= s->t_stop)
    return TAKEOFF_STOP_BOUNCE;
  if (s->state == TAKEOFF_CONTACT && ke < p->kefloor*s->ke0)
    return TAKEOFF_STOP_ARRESTED;
  if (t + 1.5*p->tlog > p->tmax)
    return TAKEOFF_STOP_TMAX;
  return TAKEOFF_CONTINUE;
}

/**
Outcome label for the summary row. */

static inline const char * takeoff_outcome (const TakeoffState * s,
                                            int code) {
  if (code == TAKEOFF_STOP_ARRESTED)
    return "no-bounce-arrested";
  if (s->state == TAKEOFF_AIRBORNE)
    return "bounce";
  if (s->state == TAKEOFF_CONTACT)
    return "no-takeoff-by-tmax";
  return "no-contact";
}

static inline double takeoff_contact_time (const TakeoffState * s) {
  return (s->t_touch >= 0. && s->t_off >= 0.) ? s->t_off - s->t_touch : -1.;
}

#endif // SOFT_SPHERE_TAKEOFF_DETECT_H
