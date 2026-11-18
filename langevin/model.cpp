//*******************************************************************************
//*
//* Langevin Dynamics
//*	model.cpp
//*	Implementation of model.h
//*
//* Author: Guillaume Le Treut
//*	CEA - 2014
//*
//*******************************************************************************
#include "model.h"

using namespace std;

//****************************************************************************
//* MDWorld
//****************************************************************************
MDWorld::MDWorld(size_t npart, double lx, double ly, double lz,
                 double gamma, double temp, double mass, size_t dim) :
  m_npart(npart), m_lx(lx), m_ly(ly), m_lz(lz),
  m_gamma(gamma), m_temp(temp), m_mass(mass), m_dim(dim){
  /* check */
  if (m_npart == 0){
    throw invalid_argument("Number of particles must be larger than zero!");
  }

  init();
}

MDWorld::~MDWorld() {
  clear();
}

void MDWorld::init() {

  // energy
  m_energy_pot=0.;
  m_energy_kin=0.;

  // gsl vectors
  m_x = gsl_matrix_calloc(m_npart, 3);
  gsl_matrix_set_all(m_x, 0.0);
  m_v = gsl_matrix_calloc(m_npart, 3);
  gsl_matrix_set_all(m_v, 0.0);
  m_forces = gsl_matrix_calloc(m_npart, 3);
  gsl_matrix_set_all(m_forces, 0.0);
  m_n = gsl_matrix_calloc(m_npart, 3);
  m_u = gsl_matrix_calloc(m_npart, 3);
  m_g = gsl_matrix_calloc(m_npart, 3);

  // vectors
  m_ffields.clear();
  m_constraints.clear();
  m_neighbors.clear();

  // bond matrix
  m_bonds = gsl_spmatrix_uint_alloc(m_npart, m_npart);

  return;
}

void MDWorld::clear() {
  /* clear vectors and matrices */

  /* delete gsl objects */
  if (m_x != nullptr){
    gsl_matrix_free(m_x);
  }
  if (m_v != nullptr){
    gsl_matrix_free(m_v);
  }
  if (m_forces != nullptr){
    gsl_matrix_free(m_forces);
  }
  for (gsl_matrix *mat : {m_n, m_u, m_g})
    if (mat != nullptr)
      gsl_matrix_free(mat);

  /* delete forcefields */
  for (vector<ForceField*>::iterator it=m_ffields.begin(); it!=m_ffields.end(); ++it){
    if (*it != nullptr){
      delete (*it);
    }
  }

  /* delete constraints */
  for (vector<Constraint*>::iterator it=m_constraints.begin(); it!=m_constraints.end(); ++it){
    if (*it != nullptr){
      delete (*it);
    }
  }

  /* delete neighbor lists */
  for (vector<NeighborList*>::iterator it=m_neighbors.begin(); it!=m_neighbors.end(); ++it){
    if (*it != nullptr){
      delete (*it);
    }
  }

  /* delete weight matrix */
  gsl_spmatrix_uint_free(m_bonds);

  return;
}

void MDWorld::init_positions_lattice(double delta){
  /*
   * Initialize positions on a lattice.
   */

  size_t counter;
  double x,y,z,u;
  int dirx, diry;

  u =pow(2.,1./6);

  dirx = diry = 1;
  x = -0.5*m_lx + u;
  y = -0.5*m_ly + u;
  z = m_dim==3?-0.5*m_lz + u:0.;
  counter = 0 ;
  for (;;) {

    // place one particle
    gsl_matrix_set(m_x, counter, 0, x);
    gsl_matrix_set(m_x, counter, 1, y);
    gsl_matrix_set(m_x, counter, 2, z);
    counter += 1;

    // if all molecules placed exit
    if (counter == m_npart) break;

    // update coordinates
    double xnew = x + dirx*delta;
    if (fabs(xnew) > 0.5*m_lx - u) {
      dirx *= -1;
      double ynew = y + diry*delta;
      if (fabs(ynew) > 0.5*m_ly - u) {
        diry *= -1;
        if (m_dim == 3) {
          double znew = z + delta;
          if (fabs(znew) > 0.5*m_lz-u) {
            throw runtime_error("Box is too small to position all particles on a lattice!");
          }
          else {
            z = znew;
          }
        }
        else {
          throw runtime_error("Box (2d) is too small to position all particles on a lattice!");
        }
      }
      else {
        y = ynew;
      }
    }
    else {
      x = xnew;
    }
  }
  cout << "finished lattice init" << endl;
  return;
}

void MDWorld::init_velocities(gsl_rng *rng){
  /*
   * Initialize velocities
   */
  // declarations
  double vsqm, vvar;
  gsl_vector *vm(0);
  double fs;

  // initializations
  vsqm = 0.;
  vm = gsl_vector_calloc(3);

  // random velocities
  for (size_t n=0; n<m_npart; ++n){
    gsl_vector_view v = gsl_matrix_row(m_v, n);
    for (size_t i=0; i<m_dim; i++){
      gsl_vector_set(&v.vector, i, gsl_rng_uniform(rng));
    }

    // update average velocity
    linalg_daxpy(1., &v.vector, vm);

    // update average square velocity
    vsqm += linalg_ddot(&v.vector, &v.vector);
  }

  // compute mean velocity
  linalg_dscal(1./m_npart, vm);

  // compute variance
  vsqm /= m_npart;
  vvar = vsqm - linalg_ddot(vm, vm);  // var = <v^2> - <v>^2

  // shift and rescale velocities
  if (m_npart == 1){
    fs = sqrt(m_dim * m_temp / m_mass / vsqm);  // <v^2> = dim T/m
      gsl_vector_view v = gsl_matrix_row(m_v, 0);
      linalg_dscal(fs, &v.vector);
  }
  else {
    fs = sqrt(m_dim * m_temp / m_mass / vvar);  // <v^2> = dim T/m
    for (size_t n=0; n<m_npart; ++n){
      gsl_vector_view v = gsl_matrix_row(m_v, n);
      // shift
      linalg_daxpy(-1., vm, &v.vector);

      // rescale
      linalg_dscal(fs, &v.vector);
    }
  }

  // exit
  gsl_vector_free(vm);
}

void MDWorld::init_directors(gsl_rng *rng){
  /*
   * Activate the directors if a force field uses them. Draw n uniformly on the
   * sphere and u from the Maxwell distribution in the tangent plane,
   * <I |u|^2> = 2 T.
   */
  m_directors = false;
  for (vector<ForceField*>::iterator it=m_ffields.begin(); it!=m_ffields.end(); ++it)
    m_directors |= (*it)->uses_directors();
  if (!m_directors)
    return;
  if (m_dim != 3)
    throw invalid_argument("Directors require MDWorld.dim = 3.");
  if (!(m_inertia > 0.))
    throw invalid_argument("MDWorld.inertia must be positive.");
  if (!(m_gamma_rot >= 0.))
    throw invalid_argument("MDWorld.gamma_rot must be non-negative.");
  if (!m_directors_file.empty()){
    load_directors(m_directors_file);
    return;
  }

  double su = sqrt(m_temp/m_inertia);
  for (size_t i=0; i<m_npart; ++i){
    double n[3], u[3], nn = 0., un = 0.;
    do {
      nn = 0.;
      for (size_t a=0; a<3; ++a){
        n[a] = gsl_ran_gaussian(rng, 1.);
        nn += n[a]*n[a];
      }
    } while (nn < 1.0e-12);
    nn = sqrt(nn);
    for (size_t a=0; a<3; ++a){
      n[a] /= nn;
      u[a] = gsl_ran_gaussian(rng, su);
      un += u[a]*n[a];
    }
    for (size_t a=0; a<3; ++a){
      gsl_matrix_set(m_n, i, a, n[a]);
      gsl_matrix_set(m_u, i, a, u[a] - un*n[a]);
    }
  }
  return;
}

void MDWorld::set_constraints() {
  /*
   * Set constraints.
   */

  constrain_x();
  constrain_v();

  return;
}

void MDWorld::update_energy_forces(){
  /*
   * compute all forces
   */
  /* neighbor lists must be complete at the current positions */
  if (update_neighbor_lists(m_iter))
    m_nlist_updated = true;

  m_energy_pot = 0;
  gsl_matrix_set_all(m_forces, 0.);
  gsl_matrix_set_all(m_g, 0.);

  /* iterate over force fields */
  for (vector<ForceField*>::iterator it=m_ffields.begin(); it!=m_ffields.end(); ++it){
      if ((*it)->uses_directors() && !m_directors)
        throw logic_error("A force field uses directors: call MDWorld::init_directors first.");
      (*it)->energy_force_directors(m_x, m_n, &m_energy_pot, m_forces, m_g);
  }

  return;
}

void MDWorld::constrain_x(){
  /*
   * Apply constraints on positions
   */

  /* iterate over constraints */
  for (vector<Constraint*>::iterator it=m_constraints.begin(); it!=m_constraints.end(); ++it){
      (*it)->constrain_x(m_x);
  }

  return;
}

void MDWorld::constrain_v(){
  /*
   * Apply constraints on velocities
   */
  /* iterate over constraints */
  for (vector<Constraint*>::iterator it=m_constraints.begin(); it!=m_constraints.end(); ++it){
      (*it)->constrain_v(m_v);
  }

  return;
}

void MDWorld::update_energy_kinetics(){
  /*
   * compute all forces
   */

  m_energy_kin = 0.5*m_mass*linalg_ddot(m_v, m_v);
  if (m_directors)
    m_energy_rot = 0.5*m_inertia*linalg_ddot(m_u, m_u);

  return;
}

bool MDWorld::update_neighbor_lists(size_t iter, bool force){
  /*
   * Rebuild the neighbor lists that need it, or all of them if force is true.
   * Return true if at least one list was rebuilt.
   */
  bool rebuilt = false;

  for (vector<NeighborList*>::iterator it=m_neighbors.begin(); it!=m_neighbors.end(); ++it){
    if (force || (*it)->check(m_x)) {
      (*it)->build(m_x, m_bonds);
      (*it)->update_counter(iter);
      rebuilt = true;
    }
  }

  return rebuilt;
}

void
MDWorld::dump_thermo(ostream &mystream){
  /*
   * Dump thermodynamic quantities.
   */

  mystream << left << dec;
  mystream << setw(10) << setprecision(0) << fixed << noshowpos << m_npart;
  mystream << setw(18) << setprecision(8) << scientific << showpos << m_energy_pot;
  mystream << setw(18) << setprecision(8) << scientific << showpos << m_energy_kin;
  if (m_directors)
    mystream << setw(18) << setprecision(8) << scientific << showpos << m_energy_rot;
  return;
}

void
MDWorld::print_infos(ostream &mystream) {
  /*
   * print some information on the world object
   */

  mystream << left << dec << fixed;
  mystream << setw(20) << "npart" << setw(20) << setprecision(0) << noshowpos << m_npart << endl;
  mystream << setw(20) << "gamma" << setw(20) << setprecision(6) << showpos << m_gamma << endl;
  mystream << setw(20) << "temp" << setw(20) << setprecision(6) << showpos << m_temp << endl;
  mystream << setw(20) << "mass" << setw(20) << setprecision(6) << showpos << m_mass << endl;
  mystream << setw(20) << "box" << setw(20) << setprecision(6) << showpos << m_lx << setw(20) << m_ly << setw(20) << m_lz << endl;
  return;
}

void
MDWorld::dump_pos(ostream &mystream, bool index, bool positions, bool velocities, bool forces){
  /*
   * Dump configuration
   */

	if (m_npart == 0)
		throw invalid_argument("MDWorld is empty!");

  mystream << left << dec << fixed;

	for (size_t i=0; i<m_npart;i++){
    if (index) {
      mystream << setw(10) << setprecision(0) << noshowpos << i;
    }
    if (positions) {
      mystream << setw(18) << setprecision(8) << showpos << gsl_matrix_get(m_x,i,0);
      mystream << setw(18) << setprecision(8) << showpos << gsl_matrix_get(m_x,i,1);
      mystream << setw(18) << setprecision(8) << showpos << gsl_matrix_get(m_x,i,2);
    }
    if (velocities) {
      mystream << setw(18) << setprecision(8) << showpos << gsl_matrix_get(m_v,i,0);
      mystream << setw(18) << setprecision(8) << showpos << gsl_matrix_get(m_v,i,1);
      mystream << setw(18) << setprecision(8) << showpos << gsl_matrix_get(m_v,i,2);
    }
    if (forces) {
      mystream << setw(18) << setprecision(8) << showpos << gsl_matrix_get(m_forces,i,0);
      mystream << setw(18) << setprecision(8) << showpos << gsl_matrix_get(m_forces,i,1);
      mystream << setw(18) << setprecision(8) << showpos << gsl_matrix_get(m_forces,i,2);
    }
		mystream << endl;
	}
  return;
}

void
MDWorld::dump_dat(std::string fileout) {
  /*
   * Dump configuration in .dat format.
   */
  ofstream fout;
  fout.open(fileout.c_str());

  dump_pos(fout, true, true, true, true);

  fout.close();
  return;
}

void
MDWorld::dump_xyz(std::string fileout, size_t iter) {
  /*
   * Dump configuration in .xyz format.
   */
  ofstream fout;
  fout.open(fileout.c_str());

  fout << left << dec << fixed << setw(10) << setprecision(0) << noshowpos << m_npart << endl;
  fout << "Atoms. Timestep:" << setw(10) << iter << endl;
  dump_pos(fout, true, true, false, false);

  fout.close();
  return;
}

void
MDWorld::load_dat(std::string filein) {
  /*
   * Load configuration in .dat format.
   */
  /* declarations */
  ifstream fin;
  stringstream convert;
  string line;

  size_t n;
  double rx, ry, rz, vx, vy, vz;

  /* initializations */
  fin.open(filein.c_str());

  /* reading file */
  while (getline(fin, line)) {
    convert.clear();
    convert.str(line);
    if (!(
          (convert >> n) &&
          (convert >> rx) &&
          (convert >> ry) &&
          (convert >> rz) &&
          (convert >> vx) &&
          (convert >> vy) &&
          (convert >> vz)
         )
       ) {
      throw runtime_error("Problem in configuration import");
    }

    /* checks */
    if ( !(n < m_npart) ){
      cout << "n = " << n << endl;
      throw runtime_error("Problem in configuration import: n too large!");
    }

    // set position
    gsl_matrix_set(m_x, n, 0, rx);
    gsl_matrix_set(m_x, n, 1, ry);
    gsl_matrix_set(m_x, n, 2, rz);

    // set velocity
    gsl_matrix_set(m_v, n, 0, vx);
    gsl_matrix_set(m_v, n, 1, vy);
    gsl_matrix_set(m_v, n, 2, vz);

    // verbose
    cout << "particle " << n << " loaded." << endl;
  }

  fin.close();
  return;
}

void
MDWorld::load_xyz(std::string filein) {
  /*
   * Load configuration in .xyz format.
   */
  /* declarations */
  ifstream fin;
  stringstream convert;
  string line;

  size_t n,skiprows;
  double rx, ry, rz;

  /* initializations */
  skiprows=2;
  fin.open(filein.c_str());

  /* reading file */
  for (size_t i=0; i<skiprows; ++i){
    getline(fin,line);
  }

  while (getline(fin, line)) {
    convert.clear();
    convert.str(line);
    if (!(
          (convert >> n) &&
          (convert >> rx) &&
          (convert >> ry) &&
          (convert >> rz)
         )
       ) {
      throw runtime_error("Problem in configuration import");
    }

    /* checks */
    if ( !(n < m_npart) ){
      cout << "n = " << n << endl;
      throw runtime_error("Problem in configuration import: n too large!");
    }

    // set position
    gsl_matrix_set(m_x, n, 0, rx);
    gsl_matrix_set(m_x, n, 1, ry);
    gsl_matrix_set(m_x, n, 2, rz);

    // verbose
    cout << "particle " << n << " loaded." << endl;
  }

  fin.close();
  return;
}

void
MDWorld::dump_neighbors(ostream &mystream){
  /*
   * Dump neighbor list
   */

	if (m_npart == 0)
		throw invalid_argument("MDWorld is empty!");

  mystream << left << dec << fixed;
  for (vector<NeighborList*>::iterator it=m_neighbors.begin(); it!=m_neighbors.end(); ++it){
    (*it)->dump(mystream);
    mystream << endl;
  }
  return;
}

void
MDWorld::dump_neighbors(string fileout){
  /*
   * Dump neighbor list
   */
  ofstream fout;
  fout.open(fileout.c_str());

  dump_neighbors(fout);

  fout.close();

  return;
}

void
MDWorld::dump_polarity_vectors(ostream &mystream){
  /*
   * Dump polarity vectors
   */

  mystream << left << dec << fixed;
  for (vector<ForceField*>::iterator it=m_ffields.begin(); it!=m_ffields.end(); ++it){
    PolarChains *ffield = dynamic_cast<PolarChains*>(*it);
    if ( ffield != nullptr ){
      gsl_matrix *pol_vec = ffield->m_pol_vec;

      for (size_t i=0; i<pol_vec->size1;i++){
        mystream << setw(10) << setprecision(0) << noshowpos << i;
        mystream << setw(18) << setprecision(8) << showpos << gsl_matrix_get(pol_vec,i,0);
        mystream << setw(18) << setprecision(8) << showpos << gsl_matrix_get(pol_vec,i,1);
        mystream << setw(18) << setprecision(8) << showpos << gsl_matrix_get(pol_vec,i,2);
        mystream << endl;
      }
    }
  }
  return;
}

void
MDWorld::dump_polarity_vectors(string fileout){
  /*
   * Dump polarity vectors
   */
  ofstream fout;
  fout.open(fileout.c_str());

  dump_polarity_vectors(fout);

  fout.close();

  return;
}

void
MDWorld::dump_directors(string fileout){
  /*
   * Dump the directors: index, n, u = dn/dt
   */
  ofstream fout(fileout.c_str());
  fout << left << dec << fixed;
  for (size_t i=0; i<m_npart; i++){
    fout << setw(10) << setprecision(0) << noshowpos << i;
    for (size_t a=0; a<3; ++a)
      fout << setw(18) << setprecision(8) << showpos << gsl_matrix_get(m_n, i, a);
    for (size_t a=0; a<3; ++a)
      fout << setw(18) << setprecision(8) << showpos << gsl_matrix_get(m_u, i, a);
    fout << endl;
  }
  return;
}

void
MDWorld::load_directors(string filein){
  /*
   * Load the directors in the dump_directors format: index, n, u. The loaded
   * n is normalized and u projected on its tangent plane.
   */
  ifstream fin(filein.c_str());
  if (!fin)
    throw runtime_error("Cannot open the director file: " + filein);
  string line;
  vector<bool> seen(m_npart, false);
  while (getline(fin, line)) {
    stringstream convert(line);
    size_t i;
    double n[3], u[3];
    if (!(convert >> i >> n[0] >> n[1] >> n[2] >> u[0] >> u[1] >> u[2]))
      throw runtime_error("Problem in director import: " + filein);
    if (!(i < m_npart))
      throw runtime_error("Problem in director import: index too large.");
    double nn = sqrt(n[0]*n[0] + n[1]*n[1] + n[2]*n[2]);
    if (!(nn > 0.))
      throw runtime_error("Problem in director import: zero director.");
    double un = 0.;
    for (size_t a=0; a<3; ++a){
      n[a] /= nn;
      un += u[a]*n[a];
    }
    for (size_t a=0; a<3; ++a){
      gsl_matrix_set(m_n, i, a, n[a]);
      gsl_matrix_set(m_u, i, a, u[a] - un*n[a]);
    }
    seen[i] = true;
  }
  for (size_t i=0; i<m_npart; ++i)
    if (!seen[i])
      throw runtime_error("Problem in director import: missing particles.");
  return;
}
