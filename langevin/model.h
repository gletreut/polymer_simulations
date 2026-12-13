//*******************************************************************************
//*
//* Langevin Dynamics
//*	model.h
//*	Definition of model.h
//*
//* Author: Guillaume Le Treut
//*	UCSD - 2019
//*
//
//  Model:
//    * the damping term is taken to unity: \gamma = 1. Note that the
//    diffusion coefficient is given by: m \gamma D = T
//*******************************************************************************

#ifndef POLYSIM_MODEL_H
#define POLYSIM_MODEL_H

#include <cstdlib>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <cmath>
#include <vector>
#include <string>
#include <limits>
#include <stdexcept>

#include <gsl/gsl_vector.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_spmatrix.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>

#include "forcefield.h"
#include "constraint.h"
#include "neighborlist.h"
#include "utils.h"

class MDWorld {
	public:
    /* attributes */
    size_t m_npart;
    double m_lx, m_ly, m_lz;                  // dimensions of the box
    double m_gamma;
    double m_temp;
    double m_mass;
    size_t m_dim;                             // dimension for the dynamics.
    double m_energy_pot, m_energy_kin;
    gsl_matrix *m_x;                          // positions
    gsl_matrix *m_v;                          // velocities
    gsl_matrix *m_forces;                     // forces
    std::vector<ForceField*> m_ffields;       // list of active force fields (minus gradient of positional potential)
    std::vector<Constraint*> m_constraints;   // list of active constraints
    std::vector<NeighborList*> m_neighbors;   // list of neighbor lists
    gsl_spmatrix_uint *m_bonds;               // is there bonds (0 or 1) between particles. If 1 then non-bonded interactions not computed.

    // directors: unit vectors n, independent degrees of freedom, active if a force field uses them.
    // Rigid-body equivalents (linear rotor, no spin about n): angular velocity w = n x u,
    // angular momentum L = I n x u, torque T = n x g; only the tangent part (1 - n n^T) g acts.
    bool m_directors = false;
    double m_inertia = 1.0;                   // moment of inertia I: rotational kinetic energy I |dn/dt|^2 / 2
    double m_gamma_rot = 1.0;                 // rotational friction rate
    double m_energy_rot = 0.;                 // rotational kinetic energy
    std::string m_directors_file;             // initial n and u (dump_directors format); random if empty
    gsl_matrix *m_n;                          // directors n
    gsl_matrix *m_u;                          // director velocities u = dn/dt, u.n = 0
    gsl_matrix *m_g;                          // generalized forces -dU/dn

    /* constructor / destructor */
    MDWorld(size_t npart=1, double lx=1., double ly=1., double lz=1.,
            double gamma=1.0, double temp=1.0, double mass=1.0, size_t dim=3);
    virtual ~MDWorld();

    /* methods */
    // clearing/init
    void init();
    void clear();

    // initiation methods
    void init_positions_lattice(double delta);
    void init_velocities(gsl_rng *rng);
    void set_constraints();
    void init_directors(gsl_rng *rng);

    // update methods
    void update_energy_forces();
    void update_energy_kinetics();
    void constrain_x();
    void constrain_v();
    size_t m_iter = 0;              // current iteration (for neighbor-list statistics)
    bool m_nlist_updated = false;   // a neighbor list was rebuilt since this flag was reset
    bool update_neighbor_lists(size_t iter, bool force=false);

    // dump methods
    void dump_pos(std::ostream &mystream, bool index=true, bool positions=true, bool velocities=false, bool forces=false);
    void dump_thermo(std::ostream &mystream);
    void dump_dat(std::string fileout);
    void dump_xyz(std::string fileout, size_t iter);
    void dump_neighbors(std::ostream &mystream);
    void dump_neighbors(std::string fileout);
    void dump_polarity_vectors(std::ostream &mystream);
    void dump_polarity_vectors(std::string fileout);
    void dump_directors(std::string fileout);
    void load_directors(std::string filein);

    // loading methods
    void load_dat(std::string filein);
    void load_xyz(std::string filein);

    // miscellaneous
    void print_infos(std::ostream &mystream);
};

#endif

