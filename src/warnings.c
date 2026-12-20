/*************************************************************************************************************
 The MIT License

 Copyright (C) 2006-2019 David Dubbeldam, Sofia Calero, Thijs Vlugt, Donald E. Ellis, and Randall Q. Snurr.

     D.Dubbeldam@uva.nl            http://www.uva.nl/profiel/d/u/d.dubbeldam/d.dubbeldam.html
     scaldia@upo.es                http://www.upo.es/raspa/
     t.j.h.vlugt@tudelft.nl        http://homepage.tudelft.nl/v9k6y
     don-ellis@northwestern.edu    http://dvworld.northwestern.edu/
     snurr@northwestern.edu        http://zeolites.cqe.northwestern.edu/

 Permission is hereby granted, free of charge, to any person
 obtaining a copy of this software and associated documentation
 files (the "Software"), to deal in the Software without
 restriction, including without limitation the rights to use,
 copy, modify, merge, publish, distribute, sublicense, and/or sell
 copies of the Software, and to permit persons to whom the
 Software is furnished to do so, subject to the following
 conditions:

 The above copyright notice and this permission notice shall be
 included in all copies or substantial portions of the Software.

 THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
 EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES
 OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
 NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT
 HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY,
 WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
 FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR
 OTHER DEALINGS IN THE SOFTWARE.
**************************************************************************************************************/

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include "warnings.h"
#include "framework.h"
#include "molecule.h"
#include "potentials.h"
#include "simulation.h"
#include "output.h"
#include "movies.h"
#include "sample.h"
#include "utils.h"
#include "ewald.h"
#include "minimization.h"
#include "thermo_baro_stats.h"
#include "mc_moves.h"

int *NumberOfWarnings;
int (*Warnings)[MAX_NUMBER_OF_WARNINGS];
int (*NumberOfWarningValues)[MAX_NUMBER_OF_WARNINGS];
char (*WarningValues)[MAX_NUMBER_OF_WARNINGS][MAX_NUMBER_OF_WARNING_ARGUMENTS][32];


// whether the cell of system 'sys' can change during the run (moves, hybrid moves, MD ensembles, or cell variables
// in a minimization or a numerical-derivative check)
// an atom of a RATTLE constraint that RATTLE can not handle: fixed in only one or two directions, or an atom of a rigid
// framework (the integrator never moves those, while RATTLE would)
static int ConstraintAtomNotSupported(int sys,ATOM *atom)
{
  int f1,n;

  n=atom->Fixed.x+atom->Fixed.y+atom->Fixed.z;
  if((n>0)&&(n<3)) return TRUE;
  for(f1=0;f1<Framework[sys].NumberOfFrameworks;f1++)
    if((Framework[sys].FrameworkModels[f1]!=FLEXIBLE)&&(Framework[sys].Atoms[f1]!=NULL)&&
       (atom>=Framework[sys].Atoms[f1])&&(atom<Framework[sys].Atoms[f1]+Framework[sys].NumberOfAtoms[f1])) return TRUE;
  return FALSE;
}

static int CellCanChange(int sys)
{
  int e;

  // the cell-changing Monte Carlo moves are only used in Monte Carlo, and in the Monte Carlo initialization cycles of
  // molecular dynamics and minimization
  if((SimulationType==MONTE_CARLO)||
     (((SimulationType==MOLECULAR_DYNAMICS)||(SimulationType==MINIMIZATION))&&(NumberOfInitializationCycles>0)))
  {
    if((ProbabilityGibbsVolumeChangeMove>0.0)||(ProbabilityHybridNPHMove>0.0)||(ProbabilityHybridNPHPRMove>0.0)) return TRUE;
    // the volume and box-shape moves skip a system with a rigid framework (same test as in 'VolumeMove' and 'BoxShapeChangeMove')
    if(((ProbabilityVolumeChangeMove>0.0)||(ProbabilityBoxShapeChangeMove>0.0))&&
       (!((Framework[sys].FrameworkModel!=NONE)&&(Framework[sys].FrameworkModel!=FLEXIBLE)))) return TRUE;
  }

  // minimization and the numerical derivatives use the cell as variable according to 'Ensemble' (not 'InitEnsemble'/'RunEnsemble')
  if((SimulationType==MINIMIZATION)||(SimulationType==GLOBAL_MINIMIZATION)||(SimulationType==NUMERICAL))
  {
    switch(Ensemble[sys])
    {
      case NPT: case NPH: case NPTPR: case NPHPR:
        return TRUE;
      default:
        return FALSE;
    }
  }

  if((SimulationType==MOLECULAR_DYNAMICS)||(SimulationType==BARRIER_RECROSSING))
  {
    for(e=0;e<2;e++)
    {
      // barrier recrossing only integrates in the 'RunEnsemble' (the 'InitEnsemble' is not used)
      if((e==0)&&(SimulationType==BARRIER_RECROSSING)) continue;
      switch(e==0?InitEnsemble[sys]:RunEnsemble[sys])
      {
        case NPT: case NPH: case NPTPR: case NPHPR:
          return TRUE;
        case MuPT: case MuPTPR:
          if((SimulationType==MOLECULAR_DYNAMICS)||(SimulationType==BARRIER_RECROSSING)) return TRUE;
          break;
        default:
          break;
      }
    }
  }
  return FALSE;
}

// whether an atom is 'fixed' for the Ewald summation (same definition as 'EWALD_MOLECULE_ATOM_FIXED' in ewald.c): an atom of
// a rigid group when the group is fixed (center of mass and orientation), an atom of a flexible group when it is fixed itself
static int EwaldGroupFixed(GROUP *g)
{
  return (g->FixedCenterOfMass.x&&g->FixedCenterOfMass.y&&g->FixedCenterOfMass.z&&
          g->FixedOrientation.x&&g->FixedOrientation.y&&g->FixedOrientation.z);
}

static int EwaldMoleculeAtomFixed(int type,ATOM *atoms,GROUP *groups,int a)
{
  int g=Components[type].group[a];

  if(Components[type].Groups[g].Rigid) return EwaldGroupFixed(&groups[g]);
  return (atoms[a].Fixed.x&&atoms[a].Fixed.y&&atoms[a].Fixed.z);
}

// whether system 'sys' has Ewald sites that are stored once at the start ('PrecomputeFixedEwaldContributions') and whose
// structure factors change with the cell: bond dipoles with both atoms fixed, and fixed charged atoms of adsorbates/cations
// (fixed framework charges are handled correctly)
static int HasCellDependentFixedEwaldSites(int sys)
{
  int f1,i,j,type;
  PAIR pair;
  ATOM *atoms;

  for(f1=0;f1<Framework[sys].NumberOfFrameworks;f1++)
  {
    atoms=Framework[sys].Atoms[f1];
    for(i=0;i<Framework[sys].NumberOfBondDipoles[f1];i++)
    {
      pair=Framework[sys].BondDipoles[f1][i];
      if(atoms[pair.A].Fixed.x&&atoms[pair.A].Fixed.y&&atoms[pair.A].Fixed.z&&
         atoms[pair.B].Fixed.x&&atoms[pair.B].Fixed.y&&atoms[pair.B].Fixed.z) return TRUE;
    }
  }
  for(i=0;i<NumberOfAdsorbateMolecules[sys];i++)
  {
    type=Adsorbates[sys][i].Type;
    for(j=0;j<Adsorbates[sys][i].NumberOfAtoms;j++)
      if((fabs(Adsorbates[sys][i].Atoms[j].Charge)>1e-10)&&EwaldMoleculeAtomFixed(type,Adsorbates[sys][i].Atoms,Adsorbates[sys][i].Groups,j)) return TRUE;
    for(j=0;j<Components[type].NumberOfBondDipoles;j++)
    {
      pair=Components[type].BondDipoles[j];
      if(EwaldMoleculeAtomFixed(type,Adsorbates[sys][i].Atoms,Adsorbates[sys][i].Groups,pair.A)&&
         EwaldMoleculeAtomFixed(type,Adsorbates[sys][i].Atoms,Adsorbates[sys][i].Groups,pair.B)) return TRUE;
    }
  }
  for(i=0;i<NumberOfCationMolecules[sys];i++)
  {
    type=Cations[sys][i].Type;
    for(j=0;j<Cations[sys][i].NumberOfAtoms;j++)
      if((fabs(Cations[sys][i].Atoms[j].Charge)>1e-10)&&EwaldMoleculeAtomFixed(type,Cations[sys][i].Atoms,Cations[sys][i].Groups,j)) return TRUE;
    for(j=0;j<Components[type].NumberOfBondDipoles;j++)
    {
      pair=Components[type].BondDipoles[j];
      if(EwaldMoleculeAtomFixed(type,Cations[sys][i].Atoms,Cations[sys][i].Groups,pair.A)&&
         EwaldMoleculeAtomFixed(type,Cations[sys][i].Atoms,Cations[sys][i].Groups,pair.B)) return TRUE;
    }
  }
  return FALSE;
}

void CheckForErrors(void)
{
  int i,j;
  // check reactions

  for(i=0;i<NumberOfReactions;i++)
  {
    for(j=0;j<NumberOfComponents;j++)
    {
      if((ReactantsStoichiometry[i][j]>0)&&(Components[j].ExtraFrameworkMolecule))
      {
        printf("ERROR: rxmc can only be defined for adsorbates and not for cation-components.\n");
        printf("       change your ExtraFrameworkMolecule for reaction-components from YES to NO.\n");
        exit(0);
      }
      if((ProductsStoichiometry[i][j]>0)&&(Components[j].ExtraFrameworkMolecule))
      {
        printf("ERROR: rxmc can only be defined for adsorbates and not for cation-components.\n");
        printf("       change your ExtraFrameworkMolecule for reaction-components from YES to NO.\n");
        exit(0);
      }
    }
  }
  
  // check the exchange of configurations between systems
  // The box is exchanged together with the configuration. When the volume can not change, systems with different
  // boxes would no longer be at their own volume.
  if((ProbabilityParallelTemperingMove>0.0)||(ProbabilityHyperParallelTemperingMove>0.0)||(ProbabilityParallelMolFractionMove>0.0))
  {
    if(NumberOfReactions>0)
    {
      fprintf(stderr, "ERROR: parallel tempering can not be combined with reactions.\n");
      exit(1);
    }

    for(i=1;i<NumberOfSystems;i++)
    {
      int variable_volume=(((ProbabilityVolumeChangeMove>0.0)||(ProbabilityBoxShapeChangeMove>0.0)||
                            (ProbabilityHybridNPHMove>0.0)||(ProbabilityHybridNPHPRMove>0.0))&&
                           ((Framework[0].FrameworkModel==NONE)||(Framework[0].FrameworkModel==FLEXIBLE)));
      int different_box=((fabs(Box[i].ax-Box[0].ax)>1e-6)||(fabs(Box[i].bx-Box[0].bx)>1e-6)||(fabs(Box[i].cx-Box[0].cx)>1e-6)||
                         (fabs(Box[i].ay-Box[0].ay)>1e-6)||(fabs(Box[i].by-Box[0].by)>1e-6)||(fabs(Box[i].cy-Box[0].cy)>1e-6)||
                         (fabs(Box[i].az-Box[0].az)>1e-6)||(fabs(Box[i].bz-Box[0].bz)>1e-6)||(fabs(Box[i].cz-Box[0].cz)>1e-6));
      int different_framework=((Framework[i].FrameworkModel!=Framework[0].FrameworkModel)||
                               (Framework[i].NumberOfFrameworks!=Framework[0].NumberOfFrameworks)||
                               (Framework[i].TotalNumberOfAtoms!=Framework[0].TotalNumberOfAtoms));

      if((different_box&&(!variable_volume))||different_framework)
      {
        fprintf(stderr, "ERROR: parallel tempering needs systems with the same framework, and with the same box unless the\n");
        fprintf(stderr, "       volume can change (volume- or box-shape moves), but system 0 and %d are different.\n",i);
        exit(1);
      }
    }
  }

  // residence times are stored per molecule, and can not be followed when molecules are inserted, deleted, or exchanged
  for(j=0;j<NumberOfSystems;j++)
  {
    if(ComputeResidenceTimes[j]&&(SimulationType==MONTE_CARLO))
    {
      int molecules_change=((NumberOfReactions>0)||(ProbabilityParallelTemperingMove>0.0)||
                            (ProbabilityHyperParallelTemperingMove>0.0)||(ProbabilityParallelMolFractionMove>0.0));
      for(i=0;i<NumberOfComponents;i++)
      {
        if((Components[i].FractionOfSwapMove>0.0)||(Components[i].FractionOfIdentityChangeMove>0.0)||
           (Components[i].FractionOfGibbsChangeMove>0.0)||(Components[i].FractionOfGibbsIdentityChangeMove>0.0)||
           Components[i].CFMoleculePresent[j])
          molecules_change=TRUE;
      }
      if(molecules_change)
      {
        fprintf(stderr, "ERROR: 'ComputeResidenceTimes' needs a fixed number of molecules. It can not be combined with moves\n");
        fprintf(stderr, "       that insert, delete, or exchange molecules.\n");
        exit(1);
      }
    }
    // molecular dynamics in the open ensembles inserts and deletes molecules as well
    if(ComputeResidenceTimes[j]&&(SimulationType==MOLECULAR_DYNAMICS)&&
       ((InitEnsemble[j]==MuVT)||(InitEnsemble[j]==MuPT)||(InitEnsemble[j]==MuPTPR)||
        (RunEnsemble[j]==MuVT)||(RunEnsemble[j]==MuPT)||(RunEnsemble[j]==MuPTPR)))
    {
      fprintf(stderr, "ERROR: 'ComputeResidenceTimes' needs a fixed number of molecules. It can not be combined with moves\n");
      fprintf(stderr, "       that insert, delete, or exchange molecules (molecular dynamics in the MuVT, MuPT, or MuPTPR ensemble).\n");
      exit(1);
    }
    // the msd/vacf/rvacf/orientation samplers follow individual molecules: the production run needs a fixed number of molecules
    if((SimulationType==MOLECULAR_DYNAMICS)&&
       ((RunEnsemble[j]==MuVT)||(RunEnsemble[j]==MuPT)||(RunEnsemble[j]==MuPTPR))&&
       (ComputeMSD[j]||ComputeMSDOrderN[j]||ComputeVACF[j]||ComputeVACFOrderN[j]||ComputeRVACFOrderN[j]||
        ComputeMolecularOrientationOrderN[j]))
    {
      fprintf(stderr, "ERROR: mean-squared displacements and (rotational) velocity/orientation autocorrelation functions follow\n");
      fprintf(stderr, "       individual molecules and need a fixed number of molecules in the production run (system %d is\n",j);
      fprintf(stderr, "       in the MuVT, MuPT or MuPTPR ensemble).\n");
      exit(1);
    }
  }

  // switch off properties that are not sampled in this type of simulation
  for(i=0;i<NumberOfSystems;i++)
  {
    if(SimulationType==MONTE_CARLO)
    {
      if(ComputeMSD[i]||ComputeMSDOrderN[i]||ComputeVACF[i]||ComputeVACFOrderN[i]||ComputeRVACFOrderN[i]||
         ComputeMolecularOrientationOrderN[i]||ComputeBondOrientationOrderN[i]||ComputeInfraRedSpectra[i])
      {
        fprintf(stderr, "WARNING: mean-squared displacements, autocorrelation functions, and infra-red spectra are only\n");
        fprintf(stderr, "         computed in molecular dynamics (switched off for system %d)\n",i);
        ComputeMSD[i]=ComputeMSDOrderN[i]=ComputeVACF[i]=ComputeVACFOrderN[i]=ComputeRVACFOrderN[i]=FALSE;
        ComputeMolecularOrientationOrderN[i]=ComputeBondOrientationOrderN[i]=ComputeInfraRedSpectra[i]=FALSE;
      }
    }
    else if(SimulationType==MOLECULAR_DYNAMICS)
    {
      if(ComputePSDHistogram[i]||ComputeThermoDynamicFactor[i])
      {
        fprintf(stderr, "WARNING: the pore-size distribution and the thermodynamic factor are only computed in\n");
        fprintf(stderr, "         Monte Carlo (switched off for system %d)\n",i);
        ComputePSDHistogram[i]=ComputeThermoDynamicFactor[i]=FALSE;
      }
    }
  }

  // the reaction-ensemble (CFC-RXMC) energy routines do not contain bond-dipole interactions
  for(i=0;i<NumberOfComponents;i++)
  {
    for(j=0;j<NumberOfSystems;j++)
    {
      if((Components[i].RXMCMoleculesPresent[j])&&(Components[i].NumberOfBondDipoles>0))
      {
        fprintf(stderr, "ERROR: component '%s' takes part in a reaction (CFC-RXMC) and has bond dipoles:\n",Components[i].Name);
        fprintf(stderr, "       bond dipoles are not supported in the reaction ensemble.\n");
        exit(1);
      }
    }
  }

  // the framework-shift move: its energy routines have no loops over the replica cells
  // the framework-change move: the replica branch of its charge routine has no bond-dipole terms
  for(j=0;j<NumberOfSystems;j++)
  {
    if((ProbabilityFrameworkShiftMove>0.0)&&UseReplicas[j]&&(Framework[j].NumberOfFrameworks>1))
    {
      fprintf(stderr, "ERROR: the framework-shift move can not be combined with replica cells (system %d): increase the number of\n",j);
      fprintf(stderr, "       unit cells such that the box is larger than twice the cutoff, or switch off the framework-shift move.\n");
      exit(1);
    }
    if((ProbabilityFrameworkChangeMove>0.0)&&(ChargeMethod!=NONE)&&UseReplicas[j]&&(Framework[j].FrameworkModel==FLEXIBLE))
    {
      int f1;
      for(f1=0;f1<Framework[j].NumberOfFrameworks;f1++)
      {
        if(Framework[j].NumberOfBondDipoles[f1]>0)
        {
          fprintf(stderr, "ERROR: the framework-change move can not be combined with replica cells and framework bond dipoles (system %d):\n",j);
          fprintf(stderr, "       increase the number of unit cells such that the box is larger than twice the cutoff, or switch off the move.\n");
          exit(1);
        }
      }
    }
  }

  // barrier recrossing: trajectory B is the time-reversal of trajectory A, which needs the reversed velocity of the cell
  // (implemented for the isotropic barostat, NPT and NPH, but not for the flexible cell of the Parrinello-Rahman ensembles)
  if(SimulationType==BARRIER_RECROSSING)
  {
    for(j=0;j<NumberOfSystems;j++)
    {
      if((RunEnsemble[j]==NPTPR)||(RunEnsemble[j]==NPHPR)||(RunEnsemble[j]==MuPTPR)||(RunEnsemble[j]==MuPT))
      {
        fprintf(stderr, "ERROR: barrier recrossing is not supported in the NPTPR, NPHPR, MuPT, or MuPTPR ensemble (system %d).\n",j);
        exit(1);
      }
    }
  }

  // the reaction-ensemble (CFC-RXMC) framework-energy routines compute the energies explicitly (no grid interpolation),
  // while the total energy uses the grid for the integer reaction molecules
  for(j=0;j<NumberOfSystems;j++)
  {
    if((NumberOfReactions>0)&&(Framework[j].FrameworkModel==GRID))
    {
      fprintf(stderr, "ERROR: the reaction ensemble (CFC-RXMC) can not be combined with energy grids ('UseTabularGrid')\n");
      fprintf(stderr, "       for the framework (system %d).\n",j);
      exit(1);
    }
  }

  // the alchemical transformation and Widom-osmostat moves add transient pseudo atoms (with lambda-dependent parameters)
  // during the move: these have no energy grids (and the VDW-grid array is sized for the pseudo atoms at start-up)
  if((NumberAlchemicalReactions>0)&&((ProbabilityAlchemicalTransformationMove>0.0)||(ProbabilityWidomOsmostatCalculationMove>0.0)))
  {
    for(j=0;j<NumberOfSystems;j++)
    {
      if(Framework[j].FrameworkModel==GRID)
      {
        fprintf(stderr, "ERROR: the alchemical transformation and Widom-osmostat moves can not be combined with energy grids\n");
        fprintf(stderr, "       ('UseTabularGrid') for the framework (system %d).\n",j);
        exit(1);
      }
    }
  }


  // check fractional molecules of components with a net charge
  // The Ewald net-charge terms are not carried along the steps of the CFCMC, CB/CFCMC and CFC-RXMC moves
  // (the energy difference misses a term and the net charge of the system is not updated).
  if(ChargeMethod==EWALD)
  {
    for(i=0;i<NumberOfComponents;i++)
    {
      REAL net_charge_component=0.0;
      for(j=0;j<Components[i].NumberOfAtoms;j++)
        net_charge_component+=Components[i].Charge[j];
      for(j=0;j<NumberOfSystems;j++)
      {
        if(((Components[i].CFMoleculePresent[j])||(Components[i].RXMCMoleculesPresent[j]))&&(fabs(net_charge_component)>1e-8))
        {
          fprintf(stderr, "ERROR: fractional molecules (CFCMC, CB/CFCMC, CFC-RXMC) are not supported for a component with a net charge\n");
          fprintf(stderr, "       (component '%s', net charge %g) when using the Ewald summation.\n",Components[i].Name,(double)net_charge_component);
          exit(1);
        }
      }
    }
  }

  // check polarization in combination with fractional molecules
  // The electric field and the polarization energy do not depend on lambda, i.e. a fractional molecule
  // at lambda=0 would still polarize its surroundings at full strength.
  if(ComputePolarization)
  {
    if(!OmitIntraFrameworkPolarization)
    {
      fprintf(stderr, "\nERROR: 'OmitIntraFrameworkPolarization no' is not supported: the real-space part of the electric field of\n");
      fprintf(stderr, "       the framework on its own atoms is not implemented. Use 'OmitIntraFrameworkPolarization yes' (the default).\n");
      exit(1);
    }
    for(i=0;i<NumberOfComponents;i++)
    {
      for(j=0;j<NumberOfSystems;j++)
      {
        if((Components[i].CFMoleculePresent[j])||(Components[i].RXMCMoleculesPresent[j]))
        {
          fprintf(stderr, "ERROR: polarization can not be combined with fractional molecules (component '%s'):\n",Components[i].Name);
          fprintf(stderr, "       the polarization is not scaled with lambda. Use moves without fractional molecules instead of\n");
          fprintf(stderr, "       the CFCMC, CB/CFCMC, and reaction moves, or switch off 'ComputePolarization'.\n");
          exit(1);
        }
      }
    }

    // the framework moves do not compute the change in the polarization energy
    if((ProbabilityFrameworkChangeMove>0.0)||(ProbabilityFrameworkShiftMove>0.0))
    {
      fprintf(stderr, "ERROR: the framework-change and framework-shift moves can not be combined with polarization.\n");
      fprintf(stderr, "       Switch off these moves or 'ComputePolarization'.\n");
      exit(1);
    }

    // the polarization forces are incomplete: the Fourier part of the Ewald summation, the framework-cation part,
    // and the back-polarization of the framework are missing or inexact
    // (hybrid MC/MD-moves remain valid, because these are accepted based on the energy)
    if((SimulationType==MOLECULAR_DYNAMICS)||(SimulationType==MINIMIZATION)||(SimulationType==GLOBAL_MINIMIZATION)||
       (SimulationType==SPECTRA)||(SimulationType==PHONON_DISPERSION)||(SimulationType==BARRIER_RECROSSING)||
       (SimulationType==BARRIER_RUIZ_MONTERO)||(SimulationType==NUMERICAL))
    {
      fprintf(stderr, "ERROR: polarization is only implemented for Monte Carlo simulations: the polarization forces, needed for\n");
      fprintf(stderr, "       molecular dynamics, minimization, numerical derivatives, spectra, and barrier recrossing, are incomplete.\n");
      fprintf(stderr, "       Use 'SimulationType MonteCarlo' or switch off 'ComputePolarization'.\n");
      exit(1);
    }
  }

  // the minimizer ('EvaluateDerivatives', also used for the vibrational spectra) has no bond-dipole interactions
  // (neither the real-space part nor the Fourier part of the Ewald summation)
  if((SimulationType==MINIMIZATION)||(SimulationType==GLOBAL_MINIMIZATION)||(SimulationType==SPECTRA))
  {
    int f1,sys,HasBondDipoles=FALSE;

    for(sys=0;sys<NumberOfSystems;sys++)
      for(f1=0;f1<Framework[sys].NumberOfFrameworks;f1++)
        if(Framework[sys].NumberOfBondDipoles[f1]>0) HasBondDipoles=TRUE;
    for(i=0;i<NumberOfComponents;i++)
      if(Components[i].NumberOfBondDipoles>0) HasBondDipoles=TRUE;
    if(HasBondDipoles&&(ChargeMethod!=NONE))
    {
      fprintf(stderr, "ERROR: bond dipoles are not supported in minimization and vibrational spectra: the derivatives used\n");
      fprintf(stderr, "       by the minimizer do not contain the bond-dipole interactions.\n");
      exit(1);
    }
  }

  // Ewald: the structure factors of the fixed sites are computed once at the start and are not updated when the cell changes
  if((ChargeMethod==EWALD)&&(!OmitEwaldFourier))
  {
    for(j=0;j<NumberOfSystems;j++)
    {
      if(CellCanChange(j)&&HasCellDependentFixedEwaldSites(j))
      {
        fprintf(stderr, "ERROR: system %d has fixed bond dipoles or fixed charged adsorbate/cation atoms (or rigid groups) and a cell that\n",j);
        fprintf(stderr, "       changes (volume/box-shape/Gibbs-volume or hybrid NPH moves, NPT-type MD, or cell variables in a\n");
        fprintf(stderr, "       minimization): the Ewald structure factors of these fixed sites are not updated with the cell.\n");
        exit(1);
      }
    }
  }

  // rigid and flexible frameworks together: the rigid sub-frameworks are not handled in the cell derivatives and volume changes
  for(j=0;j<NumberOfSystems;j++)
  {
    int f1,HasRigid=FALSE,HasFlexible=FALSE;

    for(f1=0;f1<Framework[j].NumberOfFrameworks;f1++)
    {
      if(Framework[j].FrameworkModels[f1]==FLEXIBLE) HasFlexible=TRUE;
      else HasRigid=TRUE;
    }
    if(HasRigid&&HasFlexible&&CellCanChange(j))
    {
      fprintf(stderr, "ERROR: system %d combines rigid and flexible frameworks with a cell that changes (volume or box-shape moves,\n",j);
      fprintf(stderr, "       NPT-type MD, or cell variables in a minimization): this is not supported.\n");
      exit(1);
    }
  }

  // polarization and bond dipoles: the static electric field of the bond dipoles is not computed (for any charge method), and the
  // static Fourier-space field has no intra-molecular charge-bond-dipole exclusion
  if(ComputePolarization&&(ChargeMethod!=NONE))
  {
    int f1,sys,HasBondDipoles=FALSE;

    for(sys=0;sys<NumberOfSystems;sys++)
      for(f1=0;f1<Framework[sys].NumberOfFrameworks;f1++)
        if(Framework[sys].NumberOfBondDipoles[f1]>0) HasBondDipoles=TRUE;
    for(i=0;i<NumberOfComponents;i++)
      if(Components[i].NumberOfBondDipoles>0) HasBondDipoles=TRUE;
    if(HasBondDipoles)
    {
      fprintf(stderr, "ERROR: polarization is not supported for systems with bond dipoles: the static electric field of the bond\n");
      fprintf(stderr, "       dipoles is not computed (and the Ewald Fourier field lacks the intra-molecular charge-bond-dipole exclusions).\n");
      exit(1);
    }
  }

  // the bond-dipole and induced-dipole potentials (potentials.c) only implement the truncated/shifted/smoothed Coulomb methods
  // and the Ewald summation: the Wolf methods (and WOLF_TEST, SPME) end there in exit(0)
  if((ChargeMethod!=NONE)&&(ChargeMethod!=EWALD)&&(ChargeMethod!=TRUNCATED_COULOMB)&&(ChargeMethod!=SHIFTED_COULOMB)&&(ChargeMethod!=SMOOTHED_COULOMB))
  {
    int f1,sys,HasBondDipoles=FALSE;

    for(sys=0;sys<NumberOfSystems;sys++)
      for(f1=0;f1<Framework[sys].NumberOfFrameworks;f1++)
        if(Framework[sys].NumberOfBondDipoles[f1]>0) HasBondDipoles=TRUE;
    for(i=0;i<NumberOfComponents;i++)
      if(Components[i].NumberOfBondDipoles>0) HasBondDipoles=TRUE;
    if(HasBondDipoles||ComputePolarization)
    {
      fprintf(stderr, "ERROR: the Wolf methods are not supported for bond dipoles or polarization: the bond-dipole and induced-dipole\n");
      fprintf(stderr, "       interactions are only implemented for 'ChargeMethod Ewald' and the truncated/shifted/smoothed Coulomb methods.\n");
      exit(1);
    }
  }

  // the Hessian (minimization, numerical derivatives, vibrational spectra) does not support anisotropic sites
  if((SimulationType==MINIMIZATION)||(SimulationType==GLOBAL_MINIMIZATION)||(SimulationType==NUMERICAL)||(SimulationType==SPECTRA))
  {
    int f1,sys,HasAnisotropicSites=FALSE;

    for(sys=0;sys<NumberOfSystems;sys++)
      for(f1=0;f1<Framework[sys].NumberOfFrameworks;f1++)
        for(i=0;i<Framework[sys].NumberOfAtoms[f1];i++)
          if(PseudoAtoms[Framework[sys].Atoms[f1][i].Type].AnisotropicCorrection) HasAnisotropicSites=TRUE;
    for(i=0;i<NumberOfComponents;i++)
      for(j=0;j<Components[i].NumberOfAtoms;j++)
        if(PseudoAtoms[Components[i].Type[j]].AnisotropicCorrection) HasAnisotropicSites=TRUE;
    if(HasAnisotropicSites)
    {
      fprintf(stderr, "ERROR: anisotropic pseudo atoms are not supported in minimization, numerical derivatives, and vibrational\n");
      fprintf(stderr, "       spectra: the second derivatives (Hessian) do not contain the anisotropic sites.\n");
      exit(1);
    }
  }

  // elastic constants: the Born term is only computed in molecular dynamics, and contains no anisotropic sites
  if(ComputeElasticConstants&&(SimulationType==MONTE_CARLO))
  {
    fprintf(stderr, "ERROR: 'ComputeElasticConstants' is not available in Monte Carlo (the Born term is only computed in\n");
    fprintf(stderr, "       molecular dynamics or in a minimization).\n");
    exit(1);
  }
  if(ComputeBornTerm)
  {
    int f1,sys,HasAnisotropicSites=FALSE;

    for(sys=0;sys<NumberOfSystems;sys++)
      for(f1=0;f1<Framework[sys].NumberOfFrameworks;f1++)
        for(i=0;i<Framework[sys].NumberOfAtoms[f1];i++)
          if(PseudoAtoms[Framework[sys].Atoms[f1][i].Type].AnisotropicCorrection) HasAnisotropicSites=TRUE;
    for(i=0;i<NumberOfComponents;i++)
      for(j=0;j<Components[i].NumberOfAtoms;j++)
        if(PseudoAtoms[Components[i].Type[j]].AnisotropicCorrection) HasAnisotropicSites=TRUE;
    if(HasAnisotropicSites)
    {
      fprintf(stderr, "ERROR: anisotropic pseudo atoms are not supported for elastic constants: the Born term does not\n");
      fprintf(stderr, "       contain the anisotropic sites.\n");
      exit(1);
    }
  }
  // the constraint forces (RATTLE and harmonic constraints) have no contribution to the Born term
  if(ComputeBornTerm&&((SimulationType==MOLECULAR_DYNAMICS)||(SimulationType==NUMERICAL)))
  {
    for(j=0;j<NumberOfSystems;j++)
    {
      if((NumberOfDistanceConstraints[j]>0)||(NumberOfAngleConstraints[j]>0)||(NumberOfDihedralConstraints[j]>0)||
         (NumberOfImproperDihedralConstraints[j]>0)||(NumberOfInversionBendConstraints[j]>0)||
         (NumberOfHarmonicDistanceConstraints[j]>0)||(NumberOfHarmonicAngleConstraints[j]>0)||
         (NumberOfHarmonicDihedralConstraints[j]>0)||(NumberOfOutOfPlaneDistanceConstraints[j]>0))
      {
        fprintf(stderr, "ERROR: system %d: elastic constants (Born term) are not supported with distance/angle/dihedral constraints\n",j);
        fprintf(stderr, "       (RATTLE or harmonic): the constraint contributions to the Born term are not computed.\n");
        exit(1);
      }
    }
  }

  // reaction MC (RXMC) does not support anisotropic sites or replica cells
  if((NumberOfReactions>0)&&(ProbabilityCFCRXMCLambdaChangeMove>0.0))
  {
    int sys,HasAnisotropicSites=FALSE;

    for(i=0;i<NumberOfComponents;i++)
      for(j=0;j<Components[i].NumberOfAtoms;j++)
        if(PseudoAtoms[Components[i].Type[j]].AnisotropicCorrection) HasAnisotropicSites=TRUE;
    if(HasAnisotropicSites)
    {
      fprintf(stderr, "ERROR: reaction Monte Carlo (CFC-RXMC) is not supported for molecules with anisotropic pseudo atoms.\n");
      exit(1);
    }
    for(sys=0;sys<NumberOfSystems;sys++)
      if(UseReplicas[sys])
      {
        fprintf(stderr, "ERROR: reaction Monte Carlo (CFC-RXMC) is not supported with replica cells (system %d): use enough\n",sys);
        fprintf(stderr, "       unit cells so that the box is larger than twice the cutoff.\n");
        exit(1);
      }
  }

  // the distance/angle/dihedral/inversion-bend/out-of-plane and harmonic constraints keep pointers to the atoms
  // ('ATOM*', minimization.h): a move that inserts or deletes molecules reallocates or reorders the adsorbate and cation
  // lists, after which a constraint on an adsorbate or cation atom points to freed memory or to another molecule
  {
    int MoleculesChange=FALSE;

    for(i=0;i<NumberOfComponents;i++)
      if((Components[i].FractionOfSwapMove>0.0)||(Components[i].FractionOfIdentityChangeMove>0.0)||
         (Components[i].FractionOfCFSwapLambdaMove>0.0)||(Components[i].FractionOfCBCFSwapLambdaMove>0.0)||
         (Components[i].FractionOfGibbsChangeMove>0.0)||(Components[i].FractionOfGibbsIdentityChangeMove>0.0)||
         (Components[i].FractionOfCFGibbsChangeMove>0.0)||(Components[i].FractionOfCBCFGibbsChangeMove>0.0)||
         (Components[i].FractionOfExchangeFractionalParticleMove>0.0)||
         (Components[i].FractionOfCFGibbsSwapFractionalMoleculeToOtherBoxMove>0.0)||
         (Components[i].FractionOfCFGibbsFractionalToIntegerMove>0.0)||
         (Components[i].FractionOfCFCRXMCLambdaChangeMove>0.0))
        MoleculesChange=TRUE;
    if((NumberOfReactions>0)&&(ProbabilityCFCRXMCLambdaChangeMove>0.0)) MoleculesChange=TRUE;
    if((NumberAlchemicalReactions>0)&&((ProbabilityAlchemicalTransformationMove>0.0)||(ProbabilityWidomOsmostatCalculationMove>0.0)))
      MoleculesChange=TRUE;

    if(MoleculesChange)
    {
      int sys,m,k,bad;

      for(sys=0;sys<NumberOfSystems;sys++)
      {
        bad=FALSE;
        #define CHECK_CONSTRAINT_DEFINITIONS(number,definitions,n) \
          for(m=0;m<number[sys];m++) \
            for(k=0;k<n;k++) \
              if((definitions[sys][m][k][0]==ADSORBATE)||(definitions[sys][m][k][0]==CATION)) bad=TRUE;
        CHECK_CONSTRAINT_DEFINITIONS(NumberOfDistanceConstraints,DistanceDefinitions,2)
        CHECK_CONSTRAINT_DEFINITIONS(NumberOfAngleConstraints,AngleDefinitions,3)
        CHECK_CONSTRAINT_DEFINITIONS(NumberOfDihedralConstraints,DihedralDefinitions,4)
        CHECK_CONSTRAINT_DEFINITIONS(NumberOfImproperDihedralConstraints,ImproperDihedralDefinitions,4)
        CHECK_CONSTRAINT_DEFINITIONS(NumberOfInversionBendConstraints,InversionBendDefinitions,4)
        CHECK_CONSTRAINT_DEFINITIONS(NumberOfOutOfPlaneDistanceConstraints,OutOfPlaneDistanceDefinitions,4)
        CHECK_CONSTRAINT_DEFINITIONS(NumberOfHarmonicDistanceConstraints,HarmonicDistanceDefinitions,2)
        CHECK_CONSTRAINT_DEFINITIONS(NumberOfHarmonicAngleConstraints,HarmonicAngleDefinitions,3)
        CHECK_CONSTRAINT_DEFINITIONS(NumberOfHarmonicDihedralConstraints,HarmonicDihedralDefinitions,4)
        #undef CHECK_CONSTRAINT_DEFINITIONS
        if(bad)
        {
          fprintf(stderr, "ERROR: system %d: distance/angle/dihedral constraints on adsorbate or cation atoms are not supported with\n",sys);
          fprintf(stderr, "       moves that insert or delete molecules (the constraint would lose its atoms).\n");
          exit(1);
        }
      }
    }
  }

  // parallel tempering, hyper parallel tempering and parallel mol-fraction exchange
  if((NumberOfSystems>1)&&((ProbabilityParallelTemperingMove>0.0)||(ProbabilityHyperParallelTemperingMove>0.0)||
                           (ProbabilityParallelMolFractionMove>0.0)))
  {
    int sys,DifferentTemperatures=FALSE;

    for(sys=1;sys<NumberOfSystems;sys++)
      if(fabs(therm_baro_stats.ExternalTemperature[sys]-therm_baro_stats.ExternalTemperature[0])>1e-10)
        DifferentTemperatures=TRUE;

    // the constraints point to atoms of their own system and are not exchanged with the configurations
    for(sys=0;sys<NumberOfSystems;sys++)
      if((NumberOfDistanceConstraints[sys]>0)||(NumberOfAngleConstraints[sys]>0)||(NumberOfDihedralConstraints[sys]>0)||
         (NumberOfImproperDihedralConstraints[sys]>0)||(NumberOfInversionBendConstraints[sys]>0)||
         (NumberOfHarmonicDistanceConstraints[sys]>0)||(NumberOfHarmonicAngleConstraints[sys]>0)||
         (NumberOfHarmonicDihedralConstraints[sys]>0)||(NumberOfOutOfPlaneDistanceConstraints[sys]>0))
      {
        fprintf(stderr, "ERROR: parallel tempering (and its hyper/mol-fraction variants) is not supported with distance, angle,\n");
        fprintf(stderr, "       dihedral, inversion-bend or out-of-plane-distance constraints (system %d).\n",sys);
        exit(1);
      }

    if(DifferentTemperatures)
    {
      // the Feynman-Hibbs potentials depend on the temperature: the exchange would need the energies at the other temperature
      for(i=0;i<NumberOfPseudoAtoms;i++)
        for(j=0;j<NumberOfPseudoAtoms;j++)
          if((PotentialType[i][j]>=FEYNMAN_HIBBS_LENNARD_JONES)&&(PotentialType[i][j]<=FEYNMAN_HIBBS_LENNARD_JONES2_SMOOTHED5))
          {
            fprintf(stderr, "ERROR: parallel tempering at different temperatures is not supported with Feynman-Hibbs potentials\n");
            fprintf(stderr, "       (%s-%s): the potential itself depends on the temperature.\n",PseudoAtoms[i].Name,PseudoAtoms[j].Name);
            exit(1);
          }

      // with a fluctuating number of molecules the acceptance rule needs the ratio of the intra-molecular partition functions
      // at the two temperatures, which is not computed (it is 1 only for single atoms and single rigid units)
      for(i=0;i<NumberOfComponents;i++)
        if(ComponentIsInsertedAndDeleted(i)&&(Components[i].NumberOfAtoms>1)&&
           (!((Components[i].NumberOfGroups==1)&&(Components[i].Groups[0].Rigid))))
        {
          fprintf(stderr, "ERROR: parallel tempering at different temperatures is not supported for flexible molecules whose number\n");
          fprintf(stderr, "       fluctuates (component '%s'): the intra-molecular partition function ratio is not included.\n",
                  Components[i].Name);
          exit(1);
        }
    }
  }

  // the minimizer (and the numerical derivatives and vibrational spectra) is only implemented in 3D: the bonded, Ewald and
  // strain routines of the Hessian have no 2D version
  // the Ewald summation is only implemented in 3D: in 2D the Fourier part uses the 3D kernel 4 pi/(V k^2) and the 3D lattice of
  // wave vectors (the 2D Ewald sum of a slab needs the kernel 2 pi erfc(k/(2 alpha))/(A k) and a k_z=0 term)
  if((ChargeMethod==EWALD)&&(Dimension!=3))
  {
    fprintf(stderr, "ERROR: the Ewald summation is only implemented for 'Dimension 3'. Use a (truncated/shifted/smoothed) Coulomb\n");
    fprintf(stderr, "       method for 'Dimension %d'.\n",Dimension);
    exit(1);
  }

  if(((SimulationType==MINIMIZATION)||(SimulationType==GLOBAL_MINIMIZATION)||(SimulationType==NUMERICAL)||(SimulationType==SPECTRA))&&(Dimension!=3))
  {
    fprintf(stderr, "ERROR: minimization, numerical derivatives and vibrational spectra are only implemented for 'Dimension 3'.\n");
    exit(1);
  }

  // mixed rigid and flexible frameworks with the Ewald summation in molecular dynamics: the Fourier stress (pressure) contains
  // the Fourier part of the rigid frameworks themselves (alpha-dependent pressure)
  if((SimulationType==MOLECULAR_DYNAMICS)&&(ChargeMethod==EWALD)&&(!OmitEwaldFourier))
  {
    int f1,HasRigid,HasFlexible;

    for(j=0;j<NumberOfSystems;j++)
    {
      HasRigid=HasFlexible=FALSE;
      for(f1=0;f1<Framework[j].NumberOfFrameworks;f1++)
      {
        if(Framework[j].FrameworkModels[f1]==FLEXIBLE) HasFlexible=TRUE;
        else HasRigid=TRUE;
      }
      if(HasRigid&&HasFlexible)
      {
        fprintf(stderr,"ERROR: system %d: molecular dynamics with mixed rigid and flexible frameworks is not supported with the Ewald\n"
                       "       summation (the Fourier stress contains the self-interaction of the rigid frameworks).\n",j);
        exit(1);
      }
    }
  }

  // intra-framework bond-dipole interactions are computed with the minimum image only (no replica cells)
  {
    int f1;

    for(j=0;j<NumberOfSystems;j++)
      if(UseReplicas[j]&&(ChargeMethod!=NONE))
        for(f1=0;f1<Framework[j].NumberOfFrameworks;f1++)
          if((Framework[j].FrameworkModels[f1]==FLEXIBLE)&&(Framework[j].NumberOfBondDipoles[f1]>0))
          {
            fprintf(stderr, "ERROR: system %d: the intra-framework bond-dipole interactions of a flexible framework are not computed\n",j);
            fprintf(stderr, "       with replica cells: use enough unit cells so that the box is larger than twice the cutoff.\n");
            exit(1);
          }

    // the inter-framework bond-dipole interactions (computed when the framework is flexible) are minimum-image only as well
    for(j=0;j<NumberOfSystems;j++)
      if(UseReplicas[j]&&(ChargeMethod!=NONE)&&(Framework[j].FrameworkModel==FLEXIBLE)&&(Framework[j].NumberOfFrameworks>1))
        for(f1=0;f1<Framework[j].NumberOfFrameworks;f1++)
          if(Framework[j].NumberOfBondDipoles[f1]>0)
          {
            fprintf(stderr, "ERROR: system %d: the inter-framework bond-dipole interactions (several frameworks, flexible) are not computed\n",j);
            fprintf(stderr, "       with replica cells: use enough unit cells so that the box is larger than twice the cutoff.\n");
            exit(1);
          }
  }

  // polarization: the real-space electric-field routines use the minimum image only (no replica cells)
  if(ComputePolarization)
  {
    for(j=0;j<NumberOfSystems;j++)
      if(UseReplicas[j])
      {
        fprintf(stderr, "ERROR: system %d: polarization ('ComputePolarization') is not supported with replica cells (the real-space\n",j);
        fprintf(stderr, "       electric fields use the minimum image only): use enough unit cells so that the box is larger than\n");
        fprintf(stderr, "       twice the cutoff.\n");
        exit(1);
      }
  }

  // inversion-bend constraints (FIXED_INVERSION_BEND): the energy and force routines have no case for them
  {
    int f1,k;

    for(i=0;i<NumberOfComponents;i++)
      for(k=0;k<Components[i].NumberOfInversionBends;k++)
        if(Components[i].InversionBendType[k]==FIXED_INVERSION_BEND)
        {
          fprintf(stderr, "ERROR: component '%s': FIXED_INVERSION_BEND (inversion-bend constraint) is not supported.\n",Components[i].Name);
          exit(1);
        }
    for(j=0;j<NumberOfSystems;j++)
      for(f1=0;f1<Framework[j].NumberOfFrameworks;f1++)
        for(k=0;k<Framework[j].NumberOfInversionBends[f1];k++)
          if(Framework[j].InversionBendType[f1][k]==FIXED_INVERSION_BEND)
          {
            fprintf(stderr, "ERROR: system %d: framework inversion bend of type FIXED_INVERSION_BEND (inversion-bend constraint) is not\n",j);
            fprintf(stderr, "       supported.\n");
            exit(1);
          }
  }

  // elastic constants (Born term) with Ewald: the Fourier stress and Born term of rigid bond dipoles, and the intra-rigid
  // Fourier part of mixed rigid and flexible frameworks, are not handled
  if(ComputeBornTerm&&(ChargeMethod==EWALD)&&(!OmitEwaldFourier))
  {
    int f1,HasRigid,HasFlexible;

    for(j=0;j<NumberOfSystems;j++)
    {
      HasRigid=HasFlexible=FALSE;
      for(f1=0;f1<Framework[j].NumberOfFrameworks;f1++)
      {
        if(Framework[j].FrameworkModels[f1]==FLEXIBLE) HasFlexible=TRUE;
        else
        {
          HasRigid=TRUE;
          if(Framework[j].NumberOfBondDipoles[f1]>0)
          {
            fprintf(stderr,"ERROR: elastic constants are not supported for a rigid framework with bond dipoles and the Ewald summation\n"
                           "       (the Born term and stress of the rigid bond dipoles are missing in the Fourier part).\n");
            exit(1);
          }
        }
      }
      if(HasRigid&&HasFlexible)
      {
        fprintf(stderr,"ERROR: elastic constants are not supported for mixed rigid and flexible frameworks with the Ewald summation\n"
                       "       (system %d: the stress and Born term contain the Fourier part of the rigid frameworks themselves).\n",j);
        exit(1);
      }
    }
  }

  // several frameworks of which at least one is rigid, framework-shift moves and Ewald: the stored Fourier energy of the rigid
  // frameworks is computed once and is not updated when the cell changes
  if((ProbabilityFrameworkShiftMove>0.0)&&(ChargeMethod==EWALD))
  {
    int f1,HasRigid;

    for(j=0;j<NumberOfSystems;j++)
    {
      HasRigid=FALSE;
      for(f1=0;f1<Framework[j].NumberOfFrameworks;f1++)
        if(Framework[j].FrameworkModels[f1]!=FLEXIBLE) HasRigid=TRUE;
      if((Framework[j].NumberOfFrameworks>1)&&HasRigid&&CellCanChange(j))
      {
        fprintf(stderr,"ERROR: system %d: framework-shift moves with rigid frameworks and the Ewald summation can not be combined with\n"
                       "       a changing cell (volume or box-shape moves, NPT-type ensembles).\n",j);
        exit(1);
      }
    }
  }

  // RATTLE constraints (molecular dynamics) on atoms fixed in only some directions, or on atoms of a rigid framework
  // (every use of the MD integrator: MD, barrier recrossing, and the hybrid MC/MD and alchemical (NCMC) moves of MC)
  // (minimization runs the hybrid moves in its Monte Carlo initialization cycles, without the alchemical and osmostat moves)
  if((SimulationType==MOLECULAR_DYNAMICS)||(SimulationType==BARRIER_RECROSSING)||
     ((SimulationType==MONTE_CARLO)&&((ProbabilityHybridNVEMove>0.0)||(ProbabilityHybridNPHMove>0.0)||(ProbabilityHybridNPHPRMove>0.0)||
                                       (ProbabilityAlchemicalTransformationMove>0.0)||(ProbabilityWidomOsmostatCalculationMove>0.0)))||
     ((SimulationType==MINIMIZATION)&&(NumberOfInitializationCycles>0)&&
      ((ProbabilityHybridNVEMove>0.0)||(ProbabilityHybridNPHMove>0.0)||(ProbabilityHybridNPHPRMove>0.0))))
  {
    int m,k,bad;

    for(j=0;j<NumberOfSystems;j++)
    {
      bad=FALSE;
      for(m=0;m<NumberOfDistanceConstraints[j];m++)
        for(k=0;k<2;k++) if(ConstraintAtomNotSupported(j,DistanceConstraints[j][m][k])) bad=TRUE;
      for(m=0;m<NumberOfAngleConstraints[j];m++)
        for(k=0;k<3;k++) if(ConstraintAtomNotSupported(j,AngleConstraints[j][m][k])) bad=TRUE;
      for(m=0;m<NumberOfDihedralConstraints[j];m++)
        for(k=0;k<4;k++) if(ConstraintAtomNotSupported(j,DihedralConstraints[j][m][k])) bad=TRUE;
      for(m=0;m<NumberOfImproperDihedralConstraints[j];m++)
        for(k=0;k<4;k++) if(ConstraintAtomNotSupported(j,ImproperDihedralConstraints[j][m][k])) bad=TRUE;
      for(m=0;m<NumberOfInversionBendConstraints[j];m++)
        for(k=0;k<4;k++) if(ConstraintAtomNotSupported(j,InversionBendConstraints[j][m][k])) bad=TRUE;
      if(bad)
      {
        fprintf(stderr, "ERROR: system %d: a distance/angle/dihedral constraint (RATTLE) involves an atom that is fixed in only one or two\n",j);
        fprintf(stderr, "       directions, or an atom of a rigid framework; this is not supported in molecular dynamics (including the\n");
        fprintf(stderr, "       hybrid MC/MD and alchemical moves and barrier recrossing).\n");
        exit(1);
      }
    }
  }

  // molecular dynamics (and barrier recrossing) with a barostat and a rigid framework: the cell changes but the rigid framework
  // does not follow it (unphysical; the energy of the resulting configuration is meaningless)
  if((SimulationType==MOLECULAR_DYNAMICS)||(SimulationType==BARRIER_RECROSSING))
  {
    int f1,e,ens,HasRigid;

    for(j=0;j<NumberOfSystems;j++)
    {
      HasRigid=FALSE;
      for(f1=0;f1<Framework[j].NumberOfFrameworks;f1++)
        if(Framework[j].FrameworkModels[f1]!=FLEXIBLE) HasRigid=TRUE;
      if(!HasRigid) continue;
      for(e=0;e<2;e++)
      {
        // barrier recrossing only integrates in the 'RunEnsemble'
        if((e==0)&&(SimulationType==BARRIER_RECROSSING)) continue;
        ens=(e==0)?InitEnsemble[j]:RunEnsemble[j];
        if((ens==NPT)||(ens==NPH)||(ens==NPTPR)||(ens==NPHPR)||(ens==MuPT)||(ens==MuPTPR))
        {
          fprintf(stderr,"ERROR: system %d: molecular dynamics with a barostat (NPT, NPH, NPTPR, NPHPR, MuPT, MuPTPR) requires a\n"
                         "       flexible framework: a rigid framework does not follow the changes of the cell.\n",j);
          exit(1);
        }
      }
    }
  }

  // the same for the hybrid NPH moves of Monte Carlo (MD with a barostat), and for the cell variables of a minimization or a
  // numerical-derivative check (the volume and box-shape moves skip a system with a rigid framework)
  // (molecular dynamics runs the hybrid moves in its Monte Carlo initialization cycles)
  if((((SimulationType==MONTE_CARLO)||((SimulationType==MOLECULAR_DYNAMICS)&&(NumberOfInitializationCycles>0)))&&
      ((ProbabilityHybridNPHMove>0.0)||(ProbabilityHybridNPHPRMove>0.0)))||
     (((SimulationType==MINIMIZATION)||(SimulationType==GLOBAL_MINIMIZATION)||(SimulationType==NUMERICAL))))
  {
    int f1,HasRigid;

    for(j=0;j<NumberOfSystems;j++)
    {
      HasRigid=FALSE;
      for(f1=0;f1<Framework[j].NumberOfFrameworks;f1++)
        if(Framework[j].FrameworkModels[f1]!=FLEXIBLE) HasRigid=TRUE;
      if(HasRigid&&CellCanChange(j))
      {
        fprintf(stderr,"ERROR: system %d: hybrid NPH/NPHPR moves, and cell variables (NPT, NPH, NPTPR, NPHPR) in a minimization or\n"
                       "       numerical-derivative check, require a flexible framework: a rigid framework does not follow the\n"
                       "       changes of the cell.\n",j);
        exit(1);
      }
    }
  }

  // minimization with an external stress: only the REGULAR and REGULAR_UPPER_TRIANGLE cells of NPTPR/NPHPR use the stress
  // tensor; the other cell types (and NPT/NPH) would silently use the isotropic 'ExternalPressure' instead
  // (the same holds for the numerical-derivative checks; the global minimization is not implemented)
  if(((SimulationType==MINIMIZATION)||(SimulationType==GLOBAL_MINIMIZATION)||(SimulationType==NUMERICAL))&&therm_baro_stats.UseExternalStress)
  {
    for(j=0;j<NumberOfSystems;j++)
    {
      if((Ensemble[j]==NPT)||(Ensemble[j]==NPH)||
         (((Ensemble[j]==NPTPR)||(Ensemble[j]==NPHPR))&&
          (NPTPRCellType[j]!=REGULAR)&&(NPTPRCellType[j]!=REGULAR_UPPER_TRIANGLE)))
      {
        fprintf(stderr,"ERROR: system %d: 'ExternalStress' in a minimization (or numerical check) is only supported for the NPTPR/NPHPR ensembles with\n"
                       "       'NPTPRCellType' REGULAR or REGULAR_UPPER_TRIANGLE (otherwise the isotropic 'ExternalPressure' is used).\n",j);
        exit(1);
      }
    }
  }

  // the external stress tensor must be symmetric: the stress enthalpy of the cell variables (and its derivatives in the
  // minimization and the numerical checks) is only defined for a symmetric stress tensor
  if(therm_baro_stats.UseExternalStress)
  {
    for(j=0;j<NumberOfSystems;j++)
    {
      REAL_MATRIX3x3 st=therm_baro_stats.ExternalStress[j];
      REAL scale=MAX2(MAX2(MAX2(fabs(st.ax),fabs(st.by)),MAX2(fabs(st.cz),fabs(st.bx))),
                      MAX2(MAX2(fabs(st.ay),fabs(st.cx)),MAX2(MAX2(fabs(st.az),fabs(st.cy)),fabs(st.bz))));
      REAL tol=1e-8*scale;

      if((fabs(st.bx-st.ay)>tol)||((Dimension==3)&&((fabs(st.cx-st.az)>tol)||(fabs(st.cy-st.bz)>tol))))
      {
        fprintf(stderr,"ERROR: system %d: the 'ExternalStress' tensor must be symmetric.\n",j);
        exit(1);
      }
    }
  }

  // the Gibbs moves exchange volume or molecules between box 0 and box 1: they need (at least) two systems
  if(NumberOfSystems<2)
  {
    int gibbs=(ProbabilityGibbsVolumeChangeMove>0.0);
    for(i=0;i<NumberOfComponents;i++)
      if((Components[i].FractionOfGibbsChangeMove>0.0)||(Components[i].FractionOfGibbsIdentityChangeMove>0.0)||
         (Components[i].FractionOfCFGibbsChangeMove>0.0)||(Components[i].FractionOfCBCFGibbsChangeMove>0.0)||
         (Components[i].FractionOfCFGibbsSwapFractionalMoleculeToOtherBoxMove>0.0)||
         (Components[i].FractionOfCFGibbsLambdaChangeMove>0.0)||(Components[i].FractionOfCFGibbsFractionalToIntegerMove>0.0))
        gibbs=TRUE;
    if(gibbs)
    {
      fprintf(stderr,"ERROR: Gibbs moves (Gibbs volume-change, Gibbs swap/identity-change, and the CFCMC/CB-CFCMC Gibbs moves)\n"
                     "       exchange volume or molecules between two systems, but only one system is defined.\n");
      exit(1);
    }
  }

  // the Gibbs volume move scales only the adsorbates and cations, not the atoms of a framework
  if(ProbabilityGibbsVolumeChangeMove>0.0)
  {
    for(j=0;j<NumberOfSystems;j++)
    {
      if(Framework[j].FrameworkModel!=NONE)
      {
        fprintf(stderr,"ERROR: system %d: the Gibbs volume move can not be used with a framework (the framework atoms are not\n"
                       "       scaled with the box).\n",j);
        exit(1);
      }
    }
  }

  // check moves that are only implemented for adsorbates
  for(i=0;i<NumberOfComponents;i++)
  {
    if((Components[i].ExtraFrameworkMolecule)&&
       ((Components[i].FractionOfExchangeFractionalParticleMove>0.0)||
        (Components[i].FractionOfCFGibbsSwapFractionalMoleculeToOtherBoxMove>0.0)||
        (Components[i].FractionOfCFGibbsLambdaChangeMove>0.0)||
        (Components[i].FractionOfCFGibbsFractionalToIntegerMove>0.0)))
    {
      fprintf(stderr, "ERROR: component '%s' is a cation-component (ExtraFrameworkMolecule yes), but the moves\n",Components[i].Name);
      fprintf(stderr, "       'ExchangeFractionalParticle', 'CFGibbsSwapFractionalMoleculeToOtherBox', 'CFGibbsLambdaChange' and\n");
      fprintf(stderr, "       'CFGibbsFractionalToInteger' are only implemented for adsorbates.\n");
      exit(1);
    }
  }

  // Added by Ambroise de Izarra
  //-------------------------------------------------------------------
  // Check the alchemical reactions
  int k;
 
  // Read over the chemical reactions
  for(i=0;i<NumberAlchemicalReactions;i++)
  {
	// Read over the index of salt.
	for(j=0;j<2;j++)
	{
		
		// We check if the input index for the chemical transformation is present in the components.
		if((SaltIndex[i][j]<0)||SaltIndex[i][j]>(NumberOfComponents-1))
		{
		        printf("ERROR: alchemical index %d is not present in the component.\n",SaltIndex[i][j]);
				exit(0);	
		}
		
		// We check if the ions are monoatomic.
		if(Components[SaltIndex[i][j]].NumberOfAtoms>1)
		{
		        printf("ERROR: a salt ion is not monoatomic.\n");
				exit(0);					
		}	
	} 
  }

  // the transient molecules of the alchemical move (and of the Widom-osmostat move) are built as a rigid copy of the
  // solvent (the solvent is placed as one rigid unit, without bonded energies): the solvent has to be a single rigid group
  if((NumberAlchemicalReactions>0)&&((ProbabilityAlchemicalTransformationMove>0.0)||(ProbabilityWidomOsmostatCalculationMove>0.0)))
  {
    if((SolventIndex<0)||(SolventIndex>(NumberOfComponents-1)))
    {
      fprintf(stderr,"ERROR: alchemical solvent index %d is not present in the components.\n",SolventIndex);
      exit(1);
    }
    if((Components[SolventIndex].NumberOfGroups!=1)||(!Components[SolventIndex].Groups[0].Rigid))
    {
      fprintf(stderr,"ERROR: the alchemical transformation and Widom-osmostat moves require the solvent component '%s' to\n"
                     "       consist of a single rigid group.\n",Components[SolventIndex].Name);
      exit(1);
    }

    // the solvent and salt molecules are selected, deleted and inserted in the list of adsorbates
    if(Components[SolventIndex].ExtraFrameworkMolecule)
    {
      fprintf(stderr,"ERROR: the alchemical transformation and Widom-osmostat moves require the solvent component '%s' to be\n"
                     "       an adsorbate ('ExtraFrameworkMolecule no').\n",Components[SolventIndex].Name);
      exit(1);
    }
    for(i=0;i<NumberAlchemicalReactions;i++)
    {
      for(j=0;j<2;j++)
      {
        if(Components[SaltIndex[i][j]].ExtraFrameworkMolecule)
        {
          fprintf(stderr,"ERROR: the alchemical transformation and Widom-osmostat moves require the salt component '%s' to be\n"
                         "       an adsorbate ('ExtraFrameworkMolecule no').\n",Components[SaltIndex[i][j]].Name);
          exit(1);
        }
      }
    }
  }

  //-------------------------------------------------------------------
}


// add a warning for the current system (every warning is listed once)
void AddWarning(int warning)
{
  int k;

  for(k=0;k<NumberOfWarnings[CurrentSystem];k++)
    if(Warnings[CurrentSystem][k]==warning) return;

  if(NumberOfWarnings[CurrentSystem]<MAX_NUMBER_OF_WARNINGS)
    Warnings[CurrentSystem][NumberOfWarnings[CurrentSystem]++]=warning;
}

void CreateWarnings(void)
{
  int i,j,k,l,m,f1;
  int Type;
  int StartingBead;
  REAL NetSystemCharge,NetCharge;
  int already_present;

  // set running warning
  for(k=0;k<NumberOfSystems;k++)
  {
    // check for the Lowenstein rule for frameworks
    if(!Lowenstein[k])
    {
      if(NumberOfWarnings[k]<MAX_NUMBER_OF_WARNINGS)
        Warnings[k][NumberOfWarnings[k]++]=LOWENSTEIN_RULE_NOT_OBEYED;
    }

    // check for appropriate use of unit cells
    if((double)CutOffVDW*2 > NumberOfReplicaCells[k].x*(double)BoxProperties[k].cx || 
       (double)CutOffVDW*2 > NumberOfReplicaCells[k].y*(double)BoxProperties[k].cy || 
       (double)CutOffVDW*2 > NumberOfReplicaCells[k].z*(double)BoxProperties[k].cz)
    {
      if(NumberOfWarnings[k]<MAX_NUMBER_OF_WARNINGS)
      {
        Warnings[k][NumberOfWarnings[k]]=UNIT_CELL;
        NumberOfWarnings[k]++;
      }
    }

    // check for net-charge of the system
    NetSystemCharge=0.0;
    for(f1=0;f1<Framework[k].NumberOfFrameworks;f1++)
    {
      for(i=0;i<Framework[k].NumberOfAtoms[f1];i++)
      {
        Type=Framework[k].Atoms[f1][i].Type;
        NetSystemCharge+=Framework[k].Atoms[f1][i].Charge;
      }
    }

    for(i=0;i<NumberOfAdsorbateMolecules[k];i++)
      for(j=0;j<Adsorbates[k][i].NumberOfAtoms;j++)
        NetSystemCharge+=Adsorbates[k][i].Atoms[j].Charge;

    for(i=0;i<NumberOfCationMolecules[k];i++)
      for(j=0;j<Cations[k][i].NumberOfAtoms;j++)
        NetSystemCharge+=Cations[k][i].Atoms[j].Charge;

    if(fabs(NetSystemCharge)>1e-4)
    {
      if(NumberOfWarnings[k]<MAX_NUMBER_OF_WARNINGS)
      {
        Warnings[k][NumberOfWarnings[k]]=NET_SYSTEM_CHARGE;
        sprintf(WarningValues[k][NumberOfWarnings[k]][0],"%lg",NetSystemCharge);
        NumberOfWarningValues[k][NumberOfWarnings[k]]=1;   // the value is printed by 'PrintWarningStatus'
        NumberOfWarnings[k]++;
      }
    }




    for(i=0;i<NumberOfComponents;i++)
    {
      StartingBead=Components[i].StartingBead;
      Type=Components[i].Type[StartingBead];
      if(PotentialType[Type][Type]==MM3_HYDROGEN_VDW)
      {
        fprintf(stderr, "Fatal error: Can not use starting bead (%d) for component (%s) using the MM3-hydrogen potential.\n",StartingBead,Components[i].Name);
        fprintf(stderr, "             This potential shifts the interaction site along the carbon-hydrogen bond. When starting the CBMC from hydrogen\n");
        fprintf(stderr, "             this interaction site is not yet known. Growing hydrogen from the carbon present no problem.\n");
        exit(0);
      }

      NetCharge=0.0;
      for(j=0;j<Components[i].NumberOfAtoms;j++)
        NetCharge+=Components[i].Charge[j];

      if((fabs(NetCharge)>1e-4)&&((Components[i].FractionOfReinsertionMove>0.0)||
         (Components[i].FractionOfReinsertionInPlaceMove>0.0)||(Components[i].FractionOfReinsertionInPlaneMove>0.0)))
      {
        if(NumberOfWarnings[k]<MAX_NUMBER_OF_WARNINGS)
        {
          Warnings[k][NumberOfWarnings[k]]=REINSERTION_MOVE_IONS;
          NumberOfWarnings[k]++;
        }
      }
    }

    for(i=0;i<NumberOfPseudoAtoms;i++)
      for(j=0;j<NumberOfPseudoAtoms;j++)
      {
        if(((NumberOfPseudoAtomsType[k][i]>0||PseudoAtoms[i].Swapable)&&(NumberOfPseudoAtomsType[k][j]>0||PseudoAtoms[j].Swapable))
           &&(PotentialType[i][j]==UNDEFINED_POTENTIAL)&&(PseudoAtoms[i].HasVDWInteraction)&&(PseudoAtoms[j].HasVDWInteraction))
        {
          already_present=FALSE;
          for(l=0;l<NumberOfWarnings[k];l++)
          {
            if(Warnings[k][l]==MISSING_INTERACTION)
            {
              already_present=TRUE;
              break;
            }
          }

          if(!already_present)
          {
            if(NumberOfWarnings[k]<MAX_NUMBER_OF_WARNINGS)
            {
              strcpy(WarningValues[k][NumberOfWarnings[k]][0],PseudoAtoms[i].Name);
              strcpy(WarningValues[k][NumberOfWarnings[k]][1],PseudoAtoms[j].Name);
              NumberOfWarningValues[k][NumberOfWarnings[k]]=2;
              Warnings[k][NumberOfWarnings[k]]=MISSING_INTERACTION;
              NumberOfWarnings[k]++;
            }
          }
          else // found at index 'l'
          {
            already_present=FALSE;
            for(m=0;m<NumberOfWarningValues[k][l];m+=2)
              // the pair (i,j) is listed as (name_m,name_m+1), in either order
              if(((strcasecmp(WarningValues[k][l][m],PseudoAtoms[i].Name)==0)&&
                  (strcasecmp(WarningValues[k][l][m+1],PseudoAtoms[j].Name)==0))||
                 ((strcasecmp(WarningValues[k][l][m],PseudoAtoms[j].Name)==0)&&
                  (strcasecmp(WarningValues[k][l][m+1],PseudoAtoms[i].Name)==0))) already_present=TRUE;
            if(!already_present)
            {
              if(NumberOfWarningValues[k][l]+2<=MAX_NUMBER_OF_WARNING_ARGUMENTS)
              {
                strcpy(WarningValues[k][l][NumberOfWarningValues[k][l]],PseudoAtoms[i].Name);
                strcpy(WarningValues[k][l][NumberOfWarningValues[k][l]+1],PseudoAtoms[j].Name);
                NumberOfWarningValues[k][l]+=2;
              }
            }
          }
        }
      }
  }
}

void PrintWarningStatus(void)
{
  int i,j;
  FILE *FilePtr;

  FilePtr=OutputFilePtr[CurrentSystem];
  for(i=0;i<NumberOfWarnings[CurrentSystem];i++)
  {
    switch(Warnings[CurrentSystem][i])
    {
      case NET_SYSTEM_CHARGE:
        fprintf(FilePtr,"WARNING: THE SYSTEM HAS A NET CHARGE ");
        for(j=0;j<NumberOfWarningValues[CurrentSystem][i];j++)
          fprintf(FilePtr,"%s ",WarningValues[CurrentSystem][i][j]);
        fprintf(FilePtr,"\n");
        break;
      case LOWENSTEIN_RULE_NOT_OBEYED:
        fprintf(FilePtr,"WARNING: THE LOWENSTEIN RULE IS NOT OBEYED\n");
        break;
      case GIBBS_BOX_TOO_SMALL:
        fprintf(FilePtr,"WARNING: THE BOX BECAME SMALLER THAN TWICE THE CUTOFF DURING THE GIBBS SIMULATION (THE ENERGIES ARE WRONG, USE A LARGER SYSTEM)\n");
        break;
      case UNIT_CELL:
        fprintf(FilePtr,"WARNING: INAPPROPRIATE NUMBER OF UNIT CELLS USED\n");
        break;
      case OMITTED_HOST_ADSORBATE_VDW_INTERACTIONS:
        fprintf(FilePtr,"WARNING: OMITTED VDW INTERACTIONS HOST-ADSORBATE\n");
        break;
      case OMITTED_HOST_CATION_VDW_INTERACTIONS:
        fprintf(FilePtr,"WARNING: OMITTED VDW INTERACTIONS HOST-CATION\n");
        break;
      case OMITTED_ADSORBATE_ADSORBATE_VDW_INTERACTIONS:
        fprintf(FilePtr,"WARNING: OMITTED VDW INTERACTIONS ADSORBATE-ADSORBATE\n");
        break;
      case OMITTED_ADSORBATE_CATION_VDW_INTERACTIONS:
        fprintf(FilePtr,"WARNING: OMITTED VDW INTERACTIONS ADSORBATE-CATION\n");
        break;
      case OMITTED_CATION_CATION_VDW_INTERACTIONS:
        fprintf(FilePtr,"WARNING: OMITTED VDW INTERACTIONS CATION-CATION\n");
        break;
      case REINSERTION_MOVE_IONS:
        fprintf(FilePtr,"WARNING: REINSERTION MOVE USED ON CHARGED IONS (IF POSSIBLE, CHANGE TO RANDOM TRANSLATION MOVE TO AVOID NUMERICAL PROBLEMS)\n");
        break;
      case GRID_ERROR_ENERGY:
        fprintf(FilePtr,"WARNING: GRID ENERGY INTERPOLATION PROBABLY NOT ACCURATE ENOUGH\n");
        break;
      case GRID_ERROR_FORCE:
        fprintf(FilePtr,"WARNING: GRID FORCE INTERPOLATION PROBABLY NOT ACCURATE ENOUGH\n");
        break;
      case MISSING_INTERACTION:
        fprintf(FilePtr,"WARNING: THERE ARE ATOM-PAIRS WITH NO VDW INTERACTION ");
        for(j=0;j<NumberOfWarningValues[CurrentSystem][i];j+=2)
          fprintf(FilePtr,"%s-%s ",WarningValues[CurrentSystem][i][j],WarningValues[CurrentSystem][i][j+1]);
        fprintf(FilePtr," (maximum %d interactions shown)\n",MAX_NUMBER_OF_WARNING_ARGUMENTS/2);
        break;
      case ENERGY_DRIFT:
        fprintf(FilePtr,"WARNING: ENERGY DRIFT (INTERNAL CONSISTENCY ERROR IN THE CODE), THE SIMULATION RESULTS ARE WRONG!!\n");
        break;
      case REPLICA_UNIT_CELLS_CHANGED:
        if(NumberOfWarningValues[CurrentSystem][i]==6)
          fprintf(FilePtr,"WARNING: REPLICAUNITCELLS %s %s %s CHANGED TO %s %s %s (THE NUMBER OF COPIES OF THE SIMULATION BOX IS AT LEAST 1)\n",
            WarningValues[CurrentSystem][i][0],WarningValues[CurrentSystem][i][1],WarningValues[CurrentSystem][i][2],
            WarningValues[CurrentSystem][i][3],WarningValues[CurrentSystem][i][4],WarningValues[CurrentSystem][i][5]);
        break;
    }
  }
}

static int versionNumber=1;

void WriteRestartWarnings(FILE *FilePtr)
{
  REAL Check;

  fwrite(&versionNumber,sizeof(int),1,FilePtr);

  fwrite(NumberOfWarnings,sizeof(int),NumberOfSystems,FilePtr);
  fwrite(Warnings,sizeof(int[MAX_NUMBER_OF_WARNINGS]),NumberOfSystems,FilePtr);
  fwrite(NumberOfWarningValues,sizeof(int[MAX_NUMBER_OF_WARNINGS]),NumberOfSystems,FilePtr);
  fwrite(WarningValues,sizeof(char[MAX_NUMBER_OF_WARNINGS][MAX_NUMBER_OF_WARNING_ARGUMENTS][32]),NumberOfSystems,FilePtr);

  Check=123456789.0;
  fwrite(&Check,1,sizeof(REAL),FilePtr);
}

void AllocateWarningsMemory(void)
{
  // allocate memory for warnings
  NumberOfWarnings=(int*)calloc(NumberOfSystems,sizeof(int));
  Warnings=(int(*)[MAX_NUMBER_OF_WARNINGS])calloc(NumberOfSystems,sizeof(int[MAX_NUMBER_OF_WARNINGS]));
  NumberOfWarningValues=(int(*)[MAX_NUMBER_OF_WARNINGS])calloc(NumberOfSystems,sizeof(int[MAX_NUMBER_OF_WARNINGS]));
  WarningValues=(char(*)[MAX_NUMBER_OF_WARNINGS][MAX_NUMBER_OF_WARNING_ARGUMENTS][32])calloc(NumberOfSystems,sizeof(char[MAX_NUMBER_OF_WARNINGS][MAX_NUMBER_OF_WARNING_ARGUMENTS][32]));
}

void ReadRestartWarnings(FILE *FilePtr)
{
  REAL Check;
  int readversionNumber=0;

  AllocateWarningsMemory();

  fread(&readversionNumber,sizeof(int),1,FilePtr);
  if(readversionNumber > versionNumber)
  {
    fprintf(stderr,"Upgrade to last version of RASPA to read binary restart-file");
    exit(-1);
  }

  fread(NumberOfWarnings,sizeof(int),NumberOfSystems,FilePtr);
  fread(Warnings,sizeof(int[MAX_NUMBER_OF_WARNINGS]),NumberOfSystems,FilePtr);
  fread(NumberOfWarningValues,sizeof(int[MAX_NUMBER_OF_WARNINGS]),NumberOfSystems,FilePtr);
  fread(WarningValues,sizeof(char[MAX_NUMBER_OF_WARNINGS][MAX_NUMBER_OF_WARNING_ARGUMENTS][32]),NumberOfSystems,FilePtr);

  fread(&Check,1,sizeof(REAL),FilePtr);
  if(fabs(Check-123456789.0)>1e-10)
  {
    fprintf(stderr, "Error in binary restart-file (ReadRestartWarnings)\n");
    ContinueAfterCrash=FALSE;
  }
}
