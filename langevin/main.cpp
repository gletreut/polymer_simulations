//*******************************************************************************
//*
//* Langevin Dynamics
//*	main.cpp
//*
//*
//* Author: Guillaume Le Treut
//*	UCSD - 2019
//*
//*******************************************************************************
#include <cstdlib>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <map>
#include <filesystem>
#include <stdexcept>

// external library
// 1) GSL
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include <gsl/gsl_vector.h>

// 2) yaml-cpp
#include <yaml-cpp/yaml.h>

// local library
#include "global.h"
#include "utils.h"
#include "linalg.h"
#include "model.h"
#include "stepper.h"
#include "neighborlist.h"
#include "integration.h"
#include "yaml_config.h"

using namespace std;
using namespace utils;
namespace fs = std::filesystem;
namespace yc = yaml_config;

//** GLOBAL
/* random number generator type */
const gsl_rng_type* RDT = gsl_rng_ranlxs1;

/* remove all entries of a directory */
static void clear_directory(const fs::path &dir) {
  vector<fs::path> entries;
  for (const fs::directory_entry &entry : fs::directory_iterator(dir))
    entries.push_back(entry.path());
  for (const fs::path &path : entries)
    fs::remove_all(path);
}

//** MAIN
int main(int argc, char *argv[]) try {
	string pathtooutput, pathtoinitconf, pathname, trajname;
	stringstream convert;
  fs::path traj_dat, traj_xyz, traj_neighbor, traj_polarity, traj_director, state_path;
	ofstream fthermo;
  YAML::Node config;
  gsl_rng *rng(0);

  MDWorld *world(0);
  MDStepper *stepper(0);
  IntegrationParams iparams;
  bool nlist_updated=false;
  size_t iter=0;

//-----------------------------------------------
// INITIALIZATION
//-----------------------------------------------
	if ( (argc != 1) && (argc != 2) ){
		cout << "SYNTAX ERROR: arguments are [<initial conf>]" << endl;
		return 1;
	}
		if (argc == 2){
			convert.clear();
			convert.str(argv[1]);
			convert >> pathtoinitconf;
		}
    else {
      pathtoinitconf = "";
    }

  /* load parameters */
  cout << "Enter parameters:" << endl;
  config = YAML::Load(cin);  // load yaml from standard input
  cout << config << endl;

  /* initialize random number generator */
  rng = gsl_rng_alloc(RDT);
  yc::init_rng(config, rng);

  /* initialize MDWorld */
  world = new MDWorld();
  yc::init_world(config, rng, world);
  world->print_infos(cout);

  /* initialize MDStepper */
  yc::init_stepper(config, rng, world, stepper);
  stepper->print_infos(cout);

  /* load force fields */
  yc::init_forcefields(config, world);

  /* directors: active if a force field uses them */
  world->init_directors(rng);

  /* load constraints */
  yc::init_constraints(config, world);

  /* init integration parameters */
  yc::init_integration_params(config, iparams);
  iparams.print_infos(cout);

  /* I/O */
  // root directory for trajectories
  pathname = "trajectory";
  fs::path traj_dir(pathname.c_str());
  if (fs::create_directory(traj_dir))
  {
    cout << "Directory created: " << traj_dir.string() << endl;
  }
  // directory for dat format
  pathname = "dat";
  traj_dat = traj_dir;
  traj_dat /=  fs::path(pathname.c_str());
  cout << traj_dat.string() << endl;
  if (iparams.pos_dat) {
    if (fs::create_directory(traj_dat))
    {
      cout << "Directory created: " << traj_dat.string() << endl;
    }

    // remove all existing configurations
    clear_directory(traj_dat);
  }

  // directory for xyz format
  pathname = "xyz";
  traj_xyz = traj_dir;
  traj_xyz /=  fs::path(pathname.c_str());
  if (iparams.pos_xyz) {
    cout << traj_xyz.string() << endl;
    if (fs::create_directory(traj_xyz))
    {
      cout << "Directory created: " << traj_xyz.string() << endl;
    }
    // remove all existing configurations
    clear_directory(traj_xyz);
  }

  // directory for neighbor lists
  pathname = "neighbor";
  traj_neighbor = traj_dir;
  traj_neighbor /=  fs::path(pathname.c_str());
  if (iparams.neighbor) {
    cout << traj_neighbor.string() << endl;
    if (fs::create_directory(traj_neighbor))
    {
      cout << "Directory created: " << traj_neighbor.string() << endl;
    }
    // remove all existing configurations
    clear_directory(traj_neighbor);
  }

  // directory for polarity vector format
  pathname = "polarity";
  traj_polarity = traj_dir;
  traj_polarity /=  fs::path(pathname.c_str());
  cout << traj_polarity.string() << endl;
  if (fs::create_directory(traj_polarity))
  {
    cout << "Directory created: " << traj_polarity.string() << endl;
  }
  // remove all existing configurations
  clear_directory(traj_polarity);

  // directory for directors
  traj_director = traj_dir;
  traj_director /= fs::path("director");
  if (fs::is_directory(traj_director))
    clear_directory(traj_director);   // no stale frames from an earlier run
  if (world->m_directors) {
    cout << traj_director.string() << endl;
    if (fs::create_directory(traj_director))
    {
      cout << "Directory created: " << traj_director.string() << endl;
    }
  }

  // trajname
  trajname = "state";

  // thermo
	convert.clear();
	convert.str("");
	convert << "thermo.dat";
  pathtooutput = convert.str();
	fthermo.open(pathtooutput.c_str());
	fthermo << left;
  cout << "output file: " << pathtooutput << endl;

  /* initialize simulation */
  if (pathtoinitconf != "") {
    fs::path path(pathtoinitconf.c_str());
    string ext;

    ext = path.extension().string();
    if (ext == ".dat") {
      cout << "Init from DAT format..." << endl;
      cout << "Initializing positions from input" << endl;
      cout << "Initializing velocities from input" << endl;
      world->load_dat(pathtoinitconf);
    }
    else if (ext == ".xyz") {
      cout << "Init from XYZ format..." << endl;
      cout << "Initializing positions from input" << endl;
      world->load_xyz(pathtoinitconf);
    }
    else {
      cout << path.string() << endl;
      throw invalid_argument("Extension not recognized.");
    }
  }

  world->set_constraints();
  world->update_energy_kinetics();

  /* initialize neighbor lists, before the first force evaluation */
  world->update_neighbor_lists(0, true);
  stepper->call_forces(); // compute forces at current position
  nlist_updated = true;

  /* integration */
  for (iter = 0; iter < iparams.itermax; ++iter){
    /* dump */
    if (iter % iparams.idump_thermo == 0){
      // thermo dump
      fthermo << setw(10) << fixed << setprecision(0) << noshowpos << iter;
      world->dump_thermo(fthermo);
      fthermo << endl;
    }
    if (iter % iparams.idump_pos == 0){
      // generate file name
      convert.clear();
      convert.str("");
      convert << trajname << setw(iparams.iterwidth) << setfill('0') << setprecision(0) << fixed << dec << iter;
      // conf dump -- standard
      if (iparams.pos_dat) {
        state_path = traj_dat;
        state_path /=  convert.str();
        state_path += ".dat";
        world->dump_dat(state_path.string());
      }
      // conf dump -- xyz format
      if (iparams.pos_xyz) {
        state_path = traj_xyz;
        state_path /=  convert.str();
        state_path += ".xyz";
        world->dump_xyz(state_path.string(), iter);
      }
      // polarity vector dump
      state_path = traj_polarity;
      state_path /=  convert.str();
      state_path += ".dat";
      world->dump_polarity_vectors(state_path.string());
      // director dump
      if (world->m_directors) {
        state_path = traj_director;
        state_path /=  convert.str();
        state_path += ".dat";
        world->dump_directors(state_path.string());
      }
    }

    if (iparams.neighbor && nlist_updated) {
      convert.clear();
      convert.str("");
      convert << trajname << setw(iparams.iterwidth) << setfill('0') << setprecision(0) << fixed << dec << iter;
      state_path = traj_neighbor;
      state_path /=  convert.str();
      state_path += ".dat";
      world->dump_neighbors(state_path.string());
    }

    /* step */
    world->m_iter = iter;
    world->m_nlist_updated = false;
    stepper->step();

    /* update energy */
    // potential energy already updated when calling the forces in the stepper
    world->update_energy_kinetics();

    /* neighbor lists */
    // A list is rebuilt before each force evaluation when a particle has moved
    // by more than half its skin since the last build (MDWorld::update_energy_forces).
    // If ineighbor_build > 0, all lists are also rebuilt every ineighbor_build steps.
    if ((iparams.ineighbor_build > 0) && (iter % iparams.ineighbor_build == 0))
      world->m_nlist_updated |= world->update_neighbor_lists(iter, true);
    nlist_updated = world->m_nlist_updated;
  }

  /* final dump */
  // thermo dump
  fthermo << setw(10) << fixed << setprecision(0) << noshowpos << iter;
  world->dump_thermo(fthermo);
  fthermo << endl;
  // configuration dump
  convert.clear();
  convert.str("");
  convert << trajname << setw(iparams.iterwidth) << setfill('0') << setprecision(0) << fixed << dec << iter;
  // conf dump -- standard
  if (iparams.pos_dat) {
    state_path = traj_dat;
    state_path /=  convert.str();
    state_path += ".dat";
    world->dump_dat(state_path.string());
  }
  // conf dump -- xyz format
  if (iparams.pos_xyz) {
    state_path = traj_xyz;
    state_path /=  convert.str();
    state_path += ".xyz";
    world->dump_xyz(state_path.string(), iter);
  }
  // polarity dump -- xyz format
  state_path = traj_polarity;
  state_path /=  convert.str();
  state_path += ".dat";
  world->dump_polarity_vectors(state_path.string());
  if (world->m_directors) {
    state_path = traj_director;
    state_path /=  convert.str();
    state_path += ".dat";
    world->dump_directors(state_path.string());
    world->dump_directors("directors_final.dat");
  }

  // thermo
  ofstream fthermo_final("thermo_final.dat");
  fthermo_final << left;
  world->dump_thermo(fthermo_final);
  fthermo_final << endl;

  // positions
  ofstream fpos_final("positions_final.dat");
  fpos_final << left << dec << fixed;
  world->dump_pos(fpos_final, true, true, true, false);

  /* print statistics */
  cout << "STATISTICS" << endl;
  for (vector<NeighborList*>::iterator it=world->m_neighbors.begin(); it!=world->m_neighbors.end(); ++it){
    cout << setw(40) << "number of builds:";
    cout << setw(20) << setprecision(0) << noshowpos << (*it)->m_ibuild_count;
    cout << endl;
    cout << setw(40) << "average build interval:";
    cout << setw(20) << setprecision(1) << noshowpos << double((*it)->m_ibuild_sum)/((*it)->m_ibuild_count);
    cout << endl;
    cout << endl;
  }

//-----------------------------------------------
//	EXIT
//-----------------------------------------------
  delete stepper;
  delete world;
  gsl_rng_free(rng);

	cout << "normal exit" << endl;
	return 0;
}
catch (const std::exception &e) {
  std::cerr << "ERROR: " << e.what() << std::endl;
  return 1;
}
