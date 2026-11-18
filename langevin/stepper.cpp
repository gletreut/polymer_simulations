//----------------------------------------------------------------------------
//  2019-03-29
//  G. Le Treut - Jun Lab, UC San Diego.
//
//  file: stepper.cpp
//----------------------------------------------------------------------------
#include "stepper.h"

using namespace std;

// Contains the Verlet Algorithm
// Code calculates Cumulative Forces

//****************************************************************************
// MDStepper
//****************************************************************************
MDStepper::MDStepper(MDWorld *world, double dt, double gam) :
  m_world(world), m_dt(dt), m_gam(gam) {

  // copy the reference to world positions, velocities and forces vector
  m_x = m_world->m_x;
  m_v = m_world->m_v;
  m_f = m_world->m_forces;

  // other variables to be used
  m_mass_i = 1./m_world->m_mass;
}

MDStepper::~MDStepper(){
}

void MDStepper::call_forces(){
  /*
   * Force computation
   */
  m_world->update_energy_forces();    // update the forces
  return;
}

void MDStepper::call_constraints_x(){
  /*
   * Apply constraint projection for positions
   */
  m_world->constrain_x();        // apply constraints
  return;
}

void MDStepper::call_constraints_v(){
  /*
   * Apply constraint projection for velocities
   */
  m_world->constrain_v();        // apply constraints
  return;
}

void
MDStepper::print_infos(ostream &mystream) {
  /*
   * print some information on the stepper object
   */

  mystream << left << dec << fixed;
  mystream << setw(20) << "dt" << setw(20) << setprecision(6) << noshowpos << m_dt << endl;
  mystream << setw(20) << "gamma" << setw(20) << setprecision(6) << showpos << m_gam << endl;
  mystream << setw(20) << "1/m" << setw(20) << setprecision(6) << showpos << m_mass_i << endl;
  return;
}

//****************************************************************************
// MDStepper_VVerlet
//****************************************************************************
MDStepper_VVerlet::MDStepper_VVerlet(MDWorld *world, double dt, double gam) :
  MDStepper::MDStepper(world, dt, gam) {

  m_dt_half = 0.5*m_dt;
  m_gam_m = (1. - m_gam*m_dt_half);           // 1.-\gamma x dt / 2
  m_gam_i = 1./(1. + m_gam*m_dt_half);        // 1./(1.+\gamma x dt / 2)
  m_pref_force = m_mass_i*m_dt_half;    // 1/M . dt/2

  m_gamr_m = 1. - m_world->m_gamma_rot*m_dt_half;
  m_gamr_i = 1./(1. + m_world->m_gamma_rot*m_dt_half);
  m_pref_dir = m_dt_half/m_world->m_inertia;
}

void MDStepper_VVerlet::project_director_velocities(){
  /*
   * u <- (1 - n n^T) u: the director velocities stay tangent to the unit sphere.
   */
  gsl_matrix *n = m_world->m_n, *u = m_world->m_u;
  for (size_t i=0; i<n->size1; ++i){
    double un = 0.;
    for (size_t a=0; a<3; ++a)
      un += gsl_matrix_get(u, i, a)*gsl_matrix_get(n, i, a);
    for (size_t a=0; a<3; ++a)
      gsl_matrix_set(u, i, a, gsl_matrix_get(u, i, a) - un*gsl_matrix_get(n, i, a));
  }
}

void MDStepper_VVerlet::move_directors(){
  /*
   * Exact geodesic flow on the unit sphere for a time dt. With w = |u|,
   * e = u/w and theta = w dt:
   *   n <- n cos(theta) + e sin(theta),  u <- w (e cos(theta) - n sin(theta)).
   * It keeps |n| = 1, u.n = 0 and |u|.
   */
  gsl_matrix *n = m_world->m_n, *u = m_world->m_u;
  for (size_t i=0; i<n->size1; ++i){
    double w = 0.;
    for (size_t a=0; a<3; ++a)
      w += gsl_matrix_get(u, i, a)*gsl_matrix_get(u, i, a);
    w = sqrt(w);
    if (w == 0.)
      continue;
    double c = cos(w*m_dt), s = sin(w*m_dt);
    for (size_t a=0; a<3; ++a){
      double na = gsl_matrix_get(n, i, a), ea = gsl_matrix_get(u, i, a)/w;
      gsl_matrix_set(n, i, a, na*c + ea*s);
      gsl_matrix_set(u, i, a, w*(ea*c - na*s));
    }
  }
}

MDStepper_VVerlet::~MDStepper_VVerlet(){
}

void MDStepper_VVerlet::step() {
  /*
   * This method uses the Velocity-Verlet algorithm to step the dynamics.
   * Reference: Tamar Schlick. Molecular Modeling and Simulation. Springer.
   * p437.
   */

  // the algorithm assumes that the forces are updated with respect to the
  // current positions
  // update velocities -- first half-step
  linalg_dscal(m_gam_m, m_v);             // V <- (1 - \gamma dt/2) V
  linalg_daxpy(m_pref_force, m_f, m_v);   // V <- V + 1/M dt/2 * F
  call_constraints_v();
  if (m_world->m_directors) {
    linalg_dscal(m_gamr_m, m_world->m_u);                 // U <- (1 - \gamma_r dt/2) U
    linalg_daxpy(m_pref_dir, m_world->m_g, m_world->m_u); // U <- U + 1/I dt/2 * G
    project_director_velocities();
  }
  // update positions
  linalg_daxpy(m_dt, m_v, m_x);           // X <- X + dt * V
  call_constraints_x();
  if (m_world->m_directors)
    move_directors();
  call_forces();                          // F <- forces(X)
  // update velocities -- second half-step
  linalg_daxpy(m_pref_force, m_f, m_v);   // V <- V + 1/M dt/2 * F
  linalg_dscal(m_gam_i, m_v);             // V <- 1/(1 + \gamma dt/2) V
  call_constraints_v();
  if (m_world->m_directors) {
    linalg_daxpy(m_pref_dir, m_world->m_g, m_world->m_u);
    linalg_dscal(m_gamr_i, m_world->m_u);
    project_director_velocities();
  }

  return;
}

void
MDStepper_VVerlet::print_infos(ostream &mystream) {
  /*
   * print some information on the stepper object
   */

  MDStepper::print_infos(mystream);
  mystream << left << dec << fixed;
  mystream << setw(20) << "dt/2" << setw(20) << setprecision(6) << noshowpos << m_dt_half << endl;
  mystream << setw(20) << "1-\\gamma.dt/2" << setw(20) << setprecision(6) << showpos << m_gam_m << endl;
  mystream << setw(20) << "1/(1+\\gamma.dt/2)" << setw(20) << setprecision(6) << showpos << m_gam_i << endl;
  mystream << setw(20) << "1/m . dt/2" << setw(20) << setprecision(6) << showpos << m_pref_force << endl;
  return;
}

//****************************************************************************
// LangStepper_VVerlet
//****************************************************************************
LangStepper_VVerlet::LangStepper_VVerlet(MDWorld *world, gsl_rng *rng, double dt, double gam) :
  MDStepper_VVerlet::MDStepper_VVerlet(world, dt, gam), m_rng(rng) {

  /* initialize some parameters */

  m_s12 = sqrt(12.);
  m_fbd_norm = m_mass_i*sqrt(2.*world->m_mass*m_gam*world->m_temp) * sqrt(m_dt_half);
  m_rbd_norm = sqrt(2.*world->m_gamma_rot*world->m_temp/world->m_inertia) * sqrt(m_dt_half);
}

void LangStepper_VVerlet::add_brownian_director_forces(){
  /*
   * Add the random kicks to the director velocities, in R^3; the projection
   * that follows keeps their 2 components tangent to the sphere.
   */
  gsl_matrix *u = m_world->m_u;
  for (size_t i=0; i<u->size1; ++i)
    for (size_t a=0; a<3; ++a)
      gsl_matrix_set(u, i, a, gsl_matrix_get(u, i, a) + m_rbd_norm*m_s12*(gsl_rng_uniform(m_rng) - 0.5));
}

LangStepper_VVerlet::~LangStepper_VVerlet(){
}

void LangStepper_VVerlet::add_brownian_forces(){
  /*
   * Compute and add brownian forces to velocities
   */

  // declaration
  double r;
  gsl_vector *rforce(0);

  // initialize
  rforce = gsl_vector_calloc(3);

  // iterate over atoms
  for (size_t i=0; i<m_v->size1; ++i){
    // compute random force
    for (size_t a=0; a<m_world->m_dim; ++a){
      r = m_s12*(gsl_rng_uniform(m_rng) - 0.5); // uniform with mean zero and variance 1.
      gsl_vector_set(rforce,a,r);
    }

    // update forces
    gsl_vector_view vi = gsl_matrix_row(m_v, i);
    linalg_daxpy(m_fbd_norm, rforce, &vi.vector);
  }

  /* exit */
  gsl_vector_free(rforce);

  return;
}

void LangStepper_VVerlet::step() {
  /*
   * This method uses the Velocity-Verlet algorithm to step the dynamics.
   * Reference: Tamar Schlick. Molecular Modeling and Simulation. Springer.
   * p437.
   */

  // the algorithm assumes that the forces are updated with respect to the
  // current positions
  // update velocities -- first half-step
  linalg_dscal(m_gam_m, m_v);             // V <- (1 - \gamma dt/2) V
  linalg_daxpy(m_pref_force, m_f, m_v);   // V <- V + 1/M dt/2 * F
  add_brownian_forces();
  call_constraints_v();
  if (m_world->m_directors) {
    linalg_dscal(m_gamr_m, m_world->m_u);                 // U <- (1 - \gamma_r dt/2) U
    linalg_daxpy(m_pref_dir, m_world->m_g, m_world->m_u); // U <- U + 1/I dt/2 * G
    add_brownian_director_forces();
    project_director_velocities();
  }
  // update positions
  linalg_daxpy(m_dt, m_v, m_x);           // X <- X + dt * V
  call_constraints_x();
  if (m_world->m_directors)
    move_directors();
  call_forces();                          // F <- forces(X)
  // update velocities -- second half-step
  linalg_daxpy(m_pref_force, m_f, m_v);   // V <- V + 1/M dt/2 * F
  add_brownian_forces();
  linalg_dscal(m_gam_i, m_v);             // V <- 1/(1 + \gamma dt/2) V
  call_constraints_v();
  if (m_world->m_directors) {
    linalg_daxpy(m_pref_dir, m_world->m_g, m_world->m_u);
    add_brownian_director_forces();
    linalg_dscal(m_gamr_i, m_world->m_u);
    project_director_velocities();
  }

  return;
}

void
LangStepper_VVerlet::print_infos(ostream &mystream) {
  /*
   * print some information on the stepper object
   */

  MDStepper_VVerlet::print_infos(mystream);
  mystream << left << dec << fixed;
  mystream << setw(20) << "std noise" << setw(20) << setprecision(6) << showpos << m_fbd_norm << endl;
  return;
}

