/* ------- file: -------------------------- solveray.c --------------

       Version:       rh2.0, 1-D plane-parallel
       Author:        Han Uitenbroek (huitenbroek@nso.edu)
       Last modified: Fri Jan 20 14:51:15 2012 --

       --------------------------                      ----------RH-- */

/* --- Solves radiative transfer for given atmosphere and model atom
       along a ray with arbitrary \mu_z, assuming the atom's population
       numbers and angle-averaged radiation field is given.


       Expects input file ``ray.input'' containing two lines of the form

         muz
         Nspect  wave_index1  ....   wave_indexNspect
       --                                              -------------- */

#include <fcntl.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "../rh.h"
#include "../atom.h"
#include "../atmos.h"
#include "geometry.h"
#include "../spectrum.h"
#include "../background.h"
#include "../statistics.h"
#include "../inputs.h"
#include "../error.h"
#include "../../headers/xdr.h"
#include "../constant.h"

#include "pyrh_compute1dray.h"

/* --- Function prototypes --                          -------------- */


/* --- Global variables --                             -------------- */

// enum Topology topology = ONE_D_PLANE;

// extern Atmosphere atmos;
// extern Geometry geometry;
// extern InputData input;
// extern Spectrum spectrum;


/* --- Global variables --- */

extern Atmosphere atmos;
extern Geometry geometry;
extern Spectrum spectrum;
extern ProgramStats stats;
extern InputData input;
extern CommandLine commandline;
extern char messageStr[MAX_LINE_SIZE];

// functions declaration
int _getnumber(int* z);

int _getnumber(int* z)
{
  int a = 1;
  printf("z = %d\n", z[0]);
  return a+z[0];
}

double interp1d(double *x, double **y, int n, double *xq, double *yq, int Nelements)
{
    double t;
    int i, j;

    // if (n < 2) {
    //     return 0.0;  // not enough points
    // }

    for (j=0; j<Nelements; j++){
      if (xq[j] <= x[0]) {
          yq[j] = y[0][0];  // clamp left
      }

      if (xq[j] >= x[n - 1]) {
          yq[j] = y[n - 1][0];  // clamp right
      }

      i = 0;
      while (i < n - 1 && xq[j] > x[i + 1]) {
          i++;
      }

      t = (xq[j] - x[i]) / (x[i + 1] - x[i]);
      yq[j] = y[i][0] + t * (y[i + 1][0] - y[i][0]);
    }
}

/* ------- begin -------------------------- solveray.c -------------- */

void _solveray(double muz, mySpectrum *spec, double *lam, int Nwave, double *pyrh_spectrum, double *pyrh_rfs)
{
  bool_t  result, exit_on_EOF, to_obs, initialize, crosscoupling,
          analyze_output, equilibria_only;
  
  /* --- Solve radiative transfer equations --         -------------- */

  if (input.solve_NLTE){
    input.startJ = OLD_J;
    spectrum.updateJ = FALSE;
    input.limit_memory = FALSE;

    atmos.Nrays = geometry.Nrays = 1;
    geometry.muz[0] = muz;
    geometry.mux[0] = sqrt(1.0 - SQ(geometry.muz[0]));
    geometry.muy[0] = 0.0;
    geometry.wmu[0] = 1.0;
    if (atmos.Stokes) Bproject();

    if (atmos.moving || input.StokesMode) {
      Background(analyze_output=FALSE, equilibria_only=FALSE);
    } else {
      Background(analyze_output=FALSE, equilibria_only=TRUE);
    }

    getProfiles();
    // spectrum.J is already filled with correct values; do we need this initSolution() here? 
    // It seems not (tested on H in ACTIVE state; everything was exactly the same as from original RH)
    // initSolution(FALSE);
    initScatter();
    
    solveSpectrum(FALSE, FALSE);
  }
  
  spec->sQ = NULL;
  spec->sU = NULL;
  spec->sV = NULL;
  spec->J = NULL;
  spec->J20 = NULL;

  int Nlw = spec->nlw;
  Nlw -= 1;

  spec->stokes = 0;

  int idl;
  int index = 0;
  int index_rfs = 0;
  double tmp;

  if (input.solve_NLTE){
    interp1d(spectrum.lambda, spectrum.I, spectrum.Nspect, lam, pyrh_spectrum, Nwave);
    interp1d(spectrum.lambda, spectrum.Stokes_Q, spectrum.Nspect, lam, pyrh_spectrum+Nwave, Nwave);
    interp1d(spectrum.lambda, spectrum.Stokes_U, spectrum.Nspect, lam, pyrh_spectrum+2*Nwave, Nwave);
    interp1d(spectrum.lambda, spectrum.Stokes_V, spectrum.Nspect, lam, pyrh_spectrum+3*Nwave, Nwave);

    return;
  }

  // for (idl=0; idl<Nlw+1; idl++){
  //   // printf("%f\n", spectrum.lambda[idl]);
  //   // skip referent wavelength
  //   if (spectrum.lambda[idl]==atmos.lambda_ref) continue;
  //   pyrh_spectrum[index] = spectrum.I[idl][0];
  //   if (atmos.Stokes){
  //     pyrh_spectrum[index+1] = spectrum.Stokes_Q[idl][0];
  //     pyrh_spectrum[index+2] = spectrum.Stokes_U[idl][0];
  //     pyrh_spectrum[index+3] = spectrum.Stokes_V[idl][0];
  //     spec->stokes = 1;
  //   }
  //   if (input.get_atomic_rfs){
  //     for (int ids=0; ids<4; ids++){
  //       for (int idp=0; idp<input.n_atomic_pars; idp++){
  //         pyrh_rfs[index_rfs] = atmos.atomic_rfs[idl][ids][idp];
  //         index_rfs += 1;
  //       }
  //     }
  //   }

  //   index += 4;
  // }
  for (idl=0; idl<Nlw+1; idl++){
    // skip referent wavelength
    if (spectrum.lambda[idl]==atmos.lambda_ref) continue;

    pyrh_spectrum[index] = spectrum.I[idl][0];
    if (atmos.Stokes){
      pyrh_spectrum[index+Nwave] = spectrum.Stokes_Q[idl][0];
      pyrh_spectrum[index+2*Nwave] = spectrum.Stokes_U[idl][0];
      pyrh_spectrum[index+3*Nwave] = spectrum.Stokes_V[idl][0];
      spec->stokes = 1;
    }
    if (input.get_atomic_rfs){
      for (int ids=0; ids<4; ids++){
        for (int idp=0; idp<input.n_atomic_pars; idp++){
          pyrh_rfs[index_rfs] = atmos.atomic_rfs[idl][ids][idp];
          index_rfs += 1;
        }
      }
    }

    index += 1;
  }

  spec->nlw = Nlw;

  Atom *atom;

  if (input.get_populations){
    spec->atom_pops = malloc(atmos.Nactiveatom * sizeof(AtomPops));
    spec->Nactive_atoms = atmos.Nactiveatom;
    for (int nact = 0;  nact < atmos.Nactiveatom;  nact++) {
      atom = atmos.activeatoms[nact];

      // spec->atom_pops[nact].ID = atom->ID;
      strcpy(&spec->atom_pops[nact].ID[0], &atom->ID[0]);
      spec->atom_pops[nact].Nlevel = atom->Nlevel;
      spec->atom_pops[nact].Nz = atmos.Nspace;
      spec->atom_pops[nact].n = atom->n;
      spec->atom_pops[nact].nstar = atom->nstar;
    } 
  }
}