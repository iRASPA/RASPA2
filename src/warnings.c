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
#include "input.h"

int *NumberOfWarnings;
int (*Warnings)[MAX_NUMBER_OF_WARNINGS];
int (*NumberOfWarningValues)[MAX_NUMBER_OF_WARNINGS];
char (*WarningValues)[MAX_NUMBER_OF_WARNINGS][MAX_NUMBER_OF_WARNING_ARGUMENTS][32];


static int ConstraintAtomInRigidGroup(int sys,ATOM *atom);

// an atom of a RATTLE constraint that RATTLE can not handle: fixed in only one or two directions, an atom of a rigid
// framework (the integrator never moves those, while RATTLE would), or an atom of a rigid group of an adsorbate or cation
// (RATTLE moves the atom as a free point mass, but the integrator rebuilds the atom positions and velocities of a rigid
// group from its center of mass and orientation, 'CreateCartesianPositions'/'CreateCartesianVelocities')
static int ConstraintAtomNotSupported(int sys,ATOM *atom)
{
  int f1,n;

  n=atom->Fixed.x+atom->Fixed.y+atom->Fixed.z;
  if((n>0)&&(n<3)) return TRUE;
  if(ConstraintAtomInRigidGroup(sys,atom)) return TRUE;
  for(f1=0;f1<Framework[sys].NumberOfFrameworks;f1++)
    if((Framework[sys].FrameworkModels[f1]!=FLEXIBLE)&&(Framework[sys].Atoms[f1]!=NULL)&&
       (atom>=Framework[sys].Atoms[f1])&&(atom<Framework[sys].Atoms[f1]+Framework[sys].NumberOfAtoms[f1])) return TRUE;
  return FALSE;
}

// whether the Monte Carlo moves are run: in Monte Carlo, and in the Monte Carlo initialization cycles of molecular dynamics
// and minimization ('molecular_dynamics.c', 'minimization_simulation.c')
static int MonteCarloMovesAreRun(void)
{
  if(SimulationType==MONTE_CARLO) return TRUE;
  if(((SimulationType==MOLECULAR_DYNAMICS)||(SimulationType==MINIMIZATION))&&(NumberOfInitializationCycles>0)) return TRUE;
  return FALSE;
}

// whether the Monte Carlo moves change the cell of system 'sys' (volume, box-shape, Gibbs-volume and hybrid NPH moves)
static int MonteCarloMovesChangeCell(int sys)
{
  if(!MonteCarloMovesAreRun()) return FALSE;
  if((ProbabilityGibbsVolumeChangeMove>0.0)||(ProbabilityHybridNPHMove>0.0)||(ProbabilityHybridNPHPRMove>0.0)) return TRUE;
  // the volume and box-shape moves skip a system with a rigid framework (same test as in 'VolumeMove' and 'BoxShapeChangeMove')
  if(((ProbabilityVolumeChangeMove>0.0)||(ProbabilityBoxShapeChangeMove>0.0))&&
     (!((Framework[sys].FrameworkModel!=NONE)&&(Framework[sys].FrameworkModel!=FLEXIBLE)))) return TRUE;
  return FALSE;
}

// whether system 'sys' has RATTLE constraints (fixed bonds/bends/dihedrals of the molecules present, or global distance/angle/
// dihedral/improper-dihedral/inversion-bend constraints)
static int HasRattleConstraints(int sys)
{
  int i;

  for(i=0;i<NumberOfComponents;i++)
    if((Components[i].NumberOfMolecules[sys]>0)&&
       ((Components[i].NumberOfConstraintBonds>0)||(Components[i].NumberOfConstraintBends>0)||
        (Components[i].NumberOfConstraintInversionBends>0)||(Components[i].NumberOfConstraintTorsions>0)||
        (Components[i].NumberOfConstraintImproperTorsions>0))) return TRUE;
  return ((NumberOfDistanceConstraints[sys]>0)||(NumberOfAngleConstraints[sys]>0)||(NumberOfDihedralConstraints[sys]>0)||
          (NumberOfImproperDihedralConstraints[sys]>0)||(NumberOfInversionBendConstraints[sys]>0));
}

// whether a molecule of component 'i' with fixed bonds/bends/dihedrals (RATTLE constraints) can be present in system 'sys':
// molecules present at the start, or molecules that can be inserted (swap, identity change, Gibbs transfer)
static int ComponentWithRattleConstraintsInSystem(int i,int sys)
{
  if(!((Components[i].NumberOfConstraintBonds>0)||(Components[i].NumberOfConstraintBends>0)||
       (Components[i].NumberOfConstraintInversionBends>0)||(Components[i].NumberOfConstraintTorsions>0)||
       (Components[i].NumberOfConstraintImproperTorsions>0))) return FALSE;
  if(Components[i].NumberOfMolecules[sys]>0) return TRUE;
  if(ComponentIsInsertedAndDeleted(i)) return TRUE;
  if((Components[i].FractionOfGibbsChangeMove>0.0)||(Components[i].FractionOfGibbsIdentityChangeMove>0.0)||
     (Components[i].FractionOfCFGibbsChangeMove>0.0)||(Components[i].FractionOfCBCFGibbsChangeMove>0.0)||
     (Components[i].FractionOfCFGibbsSwapFractionalMoleculeToOtherBoxMove>0.0)) return TRUE;
  return FALSE;
}

// whether a constraint atom belongs to a rigid group of an adsorbate or cation molecule (the generalized coordinates of such an
// atom in the minimizer/Hessian are the center of mass and orientation of the group, its atomic Hessian index is -1)
static int ConstraintAtomInRigidGroup(int sys,ATOM *atom)
{
  int m,Type;

  for(m=0;m<NumberOfAdsorbateMolecules[sys];m++)
    if((atom>=Adsorbates[sys][m].Atoms)&&(atom<Adsorbates[sys][m].Atoms+Adsorbates[sys][m].NumberOfAtoms))
    {
      Type=Adsorbates[sys][m].Type;
      return Components[Type].Groups[Components[Type].group[atom-Adsorbates[sys][m].Atoms]].Rigid;
    }
  for(m=0;m<NumberOfCationMolecules[sys];m++)
    if((atom>=Cations[sys][m].Atoms)&&(atom<Cations[sys][m].Atoms+Cations[sys][m].NumberOfAtoms))
    {
      Type=Cations[sys][m].Type;
      return Components[Type].Groups[Components[Type].group[atom-Cations[sys][m].Atoms]].Rigid;
    }
  return FALSE;
}

// the distance/angle/dihedral/inversion-bend/out-of-plane constraints (RATTLE, 'hard') and the harmonic constraints are not
// part of the Monte Carlo moves: the moves neither keep a hard constraint nor include the harmonic constraint energy in
// the acceptance rule (only the volume, box-shape and hybrid MC/MD moves compute the total energy, and only the hybrid
// moves keep the hard constraints). Check one constraint (its 'n' atoms given by 'def') of system 'sys'.
static void CheckConstraintWithMonteCarloMoves(int sys,int (*def)[3],int n,int hard,const char *name,int nr)
{
  int k,c,mol,intra;
  COMPONENT *comp;

  // all atoms in one adsorbate or cation molecule: rigid-body moves of that molecule do not change the constraint
  intra=(def[0][0]!=FRAMEWORK);
  for(k=1;k<n;k++)
    if((def[k][0]!=def[0][0])||(def[k][1]!=def[0][1])) intra=FALSE;

  for(k=0;k<n;k++)
  {
    if(def[k][0]==FRAMEWORK)
    {
      if((ProbabilityFrameworkChangeMove>0.0)||(ProbabilityFrameworkShiftMove>0.0))
      {
        fprintf(stderr,"ERROR: system %d: %s constraint %d involves framework atoms, and the framework-change or framework-shift\n"
                       "       move does not take constraints into account.\n",sys,name,nr);
        exit(1);
      }
    }
    else
    {
      mol=def[k][1];
      if(def[k][0]==ADSORBATE)
      {
        if((mol<0)||(mol>=NumberOfAdsorbateMolecules[sys])) continue;
        c=Adsorbates[sys][mol].Type;
      }
      else
      {
        if((mol<0)||(mol>=NumberOfCationMolecules[sys])) continue;
        c=Cations[sys][mol].Type;
      }
      comp=&Components[c];
      // moves that change the internal geometry, or insert, delete or exchange the molecule
      if((comp->FractionOfPartialReinsertionMove>0.0)||(comp->FractionOfReinsertionMove>0.0)||
         (comp->FractionOfReinsertionInPlaceMove>0.0)||(comp->FractionOfReinsertionInPlaneMove>0.0)||
         (comp->FractionOfIdentityChangeMove>0.0)||(comp->FractionOfSwapMove>0.0)||
         (comp->FractionOfCFSwapLambdaMove>0.0)||(comp->FractionOfCBCFSwapLambdaMove>0.0)||
         (comp->FractionOfGibbsChangeMove>0.0)||(comp->FractionOfGibbsIdentityChangeMove>0.0)||
         (comp->FractionOfCFGibbsChangeMove>0.0)||(comp->FractionOfCBCFGibbsChangeMove>0.0)||
         (comp->FractionOfExchangeFractionalParticleMove>0.0)||(comp->FractionOfCFGibbsSwapFractionalMoleculeToOtherBoxMove>0.0)||
         (comp->FractionOfCFGibbsLambdaChangeMove>0.0)||(comp->FractionOfCFGibbsFractionalToIntegerMove>0.0)||
         (comp->FractionOfChiralInversionMove>0.0)||(comp->FractionOfCFCRXMCLambdaChangeMove>0.0)||
         ((!intra)&&((comp->FractionOfTranslationMove>0.0)||(comp->FractionOfRandomTranslationMove>0.0)||
                     (comp->FractionOfRotationMove>0.0)||(comp->FractionOfRandomRotationMove>0.0))))
      {
        fprintf(stderr,"ERROR: system %d: %s constraint %d involves a molecule of component '%s', and the Monte Carlo moves of\n"
                       "       this component do not take constraints into account (only translation and rotation of a molecule that\n"
                       "       contains all atoms of the constraint, and the hybrid MC/MD, volume and box-shape moves are allowed).\n",
                       sys,name,nr,comp->Name);
        exit(1);
      }
    }
  }

  // the volume, box-shape and Gibbs-volume moves scale the positions of the molecules (and of a flexible framework): a hard
  // constraint between different molecules, or with framework atoms, is not kept
  if(hard&&(!intra)&&MonteCarloMovesAreRun()&&
     ((ProbabilityGibbsVolumeChangeMove>0.0)||
      (((ProbabilityVolumeChangeMove>0.0)||(ProbabilityBoxShapeChangeMove>0.0))&&
       (!((Framework[sys].FrameworkModel!=NONE)&&(Framework[sys].FrameworkModel!=FLEXIBLE))))))
  {
    fprintf(stderr,"ERROR: system %d: %s constraint %d (RATTLE) between different molecules or with framework atoms can not be\n"
                   "       combined with the volume, box-shape or Gibbs-volume moves (the scaling of the positions does not keep it).\n",
                   sys,name,nr);
    exit(1);
  }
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

// whether the molecules of components 'a' and 'b' can change type in place (chiral-inversion move, 'ChiralInversionMove'): the
// move keeps the atoms (pseudo-atom types, charges) and the group array of every molecule and only switches 'Type', so the
// two components need the same atoms, groups and intra-molecular interaction lists and parameters (enantiomers differ only
// in the body-fixed positions and the chirality definitions, which are not compared)
static int ComponentsHaveSameTopology(int a,int b)
{
  COMPONENT *A=&Components[a],*B=&Components[b];
  int i,n;

  #define SAME_INT(x) if(A->x!=B->x) return FALSE;
  #define SAME_ARRAY(x,count) if(((count)>0)&&(memcmp(A->x,B->x,(size_t)(count)*sizeof(A->x[0]))!=0)) return FALSE;
  #define SAME_LIST(count,list,type,args) \
    SAME_INT(count) SAME_ARRAY(list,A->count) SAME_ARRAY(type,A->count) SAME_ARRAY(args,A->count)

  SAME_INT(NumberOfAtoms)
  SAME_INT(ExtraFrameworkMolecule)
  n=A->NumberOfAtoms;
  SAME_ARRAY(Type,n)
  SAME_ARRAY(Charge,n)
  SAME_ARRAY(Connectivity,n)
  for(i=0;i<n;i++)
    if(memcmp(A->ConnectivityMatrix[i],B->ConnectivityMatrix[i],(size_t)n*sizeof(int))!=0) return FALSE;

  SAME_INT(NumberOfGroups)
  for(i=0;i<A->NumberOfGroups;i++)
  {
    if((A->Groups[i].Rigid!=B->Groups[i].Rigid)||(A->Groups[i].Type!=B->Groups[i].Type)||
       (A->Groups[i].NumberOfGroupAtoms!=B->Groups[i].NumberOfGroupAtoms)) return FALSE;
    if((A->Groups[i].NumberOfGroupAtoms>0)&&
       (memcmp(A->Groups[i].Atoms,B->Groups[i].Atoms,(size_t)A->Groups[i].NumberOfGroupAtoms*sizeof(int))!=0)) return FALSE;
  }

  SAME_LIST(NumberOfBonds,Bonds,BondType,BondArguments)
  SAME_LIST(NumberOfUreyBradleys,UreyBradleys,UreyBradleyType,UreyBradleyArguments)
  SAME_LIST(NumberOfBends,Bends,BendType,BendArguments)
  SAME_LIST(NumberOfInversionBends,InversionBends,InversionBendType,InversionBendArguments)
  SAME_LIST(NumberOfTorsions,Torsions,TorsionType,TorsionArguments)
  SAME_LIST(NumberOfImproperTorsions,ImproperTorsions,ImproperTorsionType,ImproperTorsionArguments)
  SAME_LIST(NumberOfOutOfPlanes,OutOfPlanes,OutOfPlaneType,OutOfPlaneArguments)
  SAME_LIST(NumberOfBondBonds,BondBonds,BondBondType,BondBondArguments)
  SAME_LIST(NumberOfBondBends,BondBends,BondBendType,BondBendArguments)
  SAME_LIST(NumberOfBendBends,BendBends,BendBendType,BendBendArguments)
  SAME_LIST(NumberOfBondTorsions,BondTorsions,BondTorsionType,BondTorsionArguments)
  SAME_LIST(NumberOfBendTorsions,BendTorsions,BendTorsionType,BendTorsionArguments)

  SAME_INT(NumberOfBondDipoles)
  SAME_ARRAY(BondDipoles,A->NumberOfBondDipoles)
  SAME_ARRAY(BondDipoleMagnitude,A->NumberOfBondDipoles)

  SAME_INT(NumberOfIntraVDW)
  SAME_ARRAY(IntraVDW,A->NumberOfIntraVDW)
  SAME_ARRAY(IntraVDWScaling,A->NumberOfIntraVDW)
  SAME_INT(NumberOfIntraChargeCharge)
  SAME_ARRAY(IntraChargeCharge,A->NumberOfIntraChargeCharge)
  SAME_ARRAY(IntraChargeChargeScaling,A->NumberOfIntraChargeCharge)
  SAME_INT(NumberOfIntraChargeBondDipole)
  SAME_ARRAY(IntraChargeBondDipole,A->NumberOfIntraChargeBondDipole)
  SAME_INT(NumberOfIntraBondDipoleBondDipole)
  SAME_ARRAY(IntraBondDipoleBondDipole,A->NumberOfIntraBondDipoleBondDipole)
  SAME_INT(NumberOfExcludedIntraChargeCharge)
  SAME_ARRAY(ExcludedIntraChargeCharge,A->NumberOfExcludedIntraChargeCharge)
  SAME_INT(NumberOfExcludedIntraChargeBondDipole)
  SAME_ARRAY(ExcludedIntraChargeBondDipole,A->NumberOfExcludedIntraChargeBondDipole)
  SAME_INT(NumberOfExcludedIntraBondDipoleBondDipole)
  SAME_ARRAY(ExcludedIntraBondDipoleBondDipole,A->NumberOfExcludedIntraBondDipoleBondDipole)

  #undef SAME_LIST
  #undef SAME_ARRAY
  #undef SAME_INT
  return TRUE;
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

  // the Fourier part of the Hessian (CalculateEwaldFourierDerivatives) contains all charges
  if(((SimulationType==MINIMIZATION)||(SimulationType==GLOBAL_MINIMIZATION)||(SimulationType==NUMERICAL)||(SimulationType==SPECTRA))&&
     (ChargeMethod==EWALD)&&(!OmitEwaldFourier)&&
     (OmitAdsorbateAdsorbateCoulombInteractions||OmitAdsorbateCationCoulombInteractions||OmitCationCationCoulombInteractions))
  {
    fprintf(stderr, "ERROR: omitted adsorbate/cation Coulomb interactions (Omit...CoulombInteractions, OmitInterMolecularInteractions)\n");
    fprintf(stderr, "       are not supported with the Ewald summation in minimization, numerical derivatives and spectra: the Fourier\n");
    fprintf(stderr, "       part of the Hessian contains all charges.\n");
    exit(1);
  }

  // the molecular pressure uses only guest-guest real-space forces; with a framework the tail correction (and with Ewald
  // the Fourier part) also contains host-guest terms, so the result is not defined
  for(i=0;i<NumberOfSystems;i++)
  {
    if(ComputeMolecularPressure&&ComputeMolecularPressure[i]&&(Framework[i].FrameworkModel!=NONE))
    {
      fprintf(stderr, "ERROR: system %d: 'ComputeMolecularPressure' is not supported with a framework (only the guest-guest\n",i);
      fprintf(stderr, "       real-space forces are computed, while the tail correction and the Ewald Fourier part contain host-guest terms).\n");
      exit(1);
    }
  }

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

      // the configurations are exchanged without testing the blocked pockets of the destination system
      for(j=0;j<NumberOfComponents;j++)
      {
        int different_pockets=(Components[j].BlockPockets[i]!=Components[j].BlockPockets[0]);
        if(Components[j].BlockPockets[i]&&Components[j].BlockPockets[0])
          different_pockets=different_pockets||
            (Components[j].NumberOfBlockCenters[i]!=Components[j].NumberOfBlockCenters[0])||
            (strcmp(Components[j].BlockPocketsFilename[i],Components[j].BlockPocketsFilename[0])!=0);
        if(different_pockets)
        {
          fprintf(stderr, "ERROR: parallel tempering, hyper parallel tempering and parallel mol-fraction moves require identical blocked\n");
          fprintf(stderr, "       pockets ('BlockPockets', 'BlockPocketsFilename') in all systems, but component '%s' differs between\n",
                  Components[j].Name);
          fprintf(stderr, "       system 0 and %d.\n",i);
          exit(1);
        }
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
      // the alchemical transformation and Widom-osmostat moves delete and insert solvent and salt molecules
      if((NumberAlchemicalReactions>0)&&((ProbabilityAlchemicalTransformationMove>0.0)||(ProbabilityWidomOsmostatCalculationMove>0.0)))
        molecules_change=TRUE;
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

  // the projected-angles sampler ('ComputeProjectedAngles') needs three atoms per component that define the orientation of the
  // molecule, but no input sets them: every molecule is skipped and the output contains only zeros
  for(j=0;j<NumberOfSystems;j++)
    if(ComputeProjectedAngles[j])
    {
      fprintf(stderr, "ERROR: system %d: the projected-angles sampler ('ComputeProjectedAngles yes') is not available in this version\n",j);
      fprintf(stderr, "       (the orientation atoms of the components can not be defined, and the histograms would only contain zeros).\n");
      exit(1);
    }

  // the bend-angle, dihedral-angle and angle-between-planes histograms have no default number of bins and range (both 0):
  // the bin index is computed as angle*size/range, and the histograms are allocated with this size
  for(j=0;j<NumberOfSystems;j++)
  {
    if(ComputeBendAngleHistograms[j]&&((NumberOfElementsBendAngleHistogram<1)||(MaxRangeBendAngleHistogram<=0.0)))
    {
      fprintf(stderr, "ERROR: system %d: 'ComputeBendAngleHistograms yes' needs 'NumberOfElementsBendAngleHistogram' >= 1 (now %d) and\n",
              j,NumberOfElementsBendAngleHistogram);
      fprintf(stderr, "       'MaxRangeBendAngleHistogram' > 0 (now %g degrees); there are no default values.\n",(double)MaxRangeBendAngleHistogram);
      exit(1);
    }
    if(ComputeDihedralAngleHistograms[j]&&((NumberOfElementsDihedralAngleHistogram<1)||(MaxRangeDihedralAngleHistogram<=0.0)))
    {
      fprintf(stderr, "ERROR: system %d: 'ComputeDihedralAngleHistograms yes' needs 'NumberOfElementsDihedralAngleHistogram' >= 1 (now %d) and\n",
              j,NumberOfElementsDihedralAngleHistogram);
      fprintf(stderr, "       'MaxRangeDihedralAngleHistogram' > 0 (now %g degrees); there are no default values.\n",(double)MaxRangeDihedralAngleHistogram);
      exit(1);
    }
    if(ComputeAngleBetweenPlanesHistograms[j]&&((NumberOfElementsAngleBetweenPlanesHistogram<1)||(MaxRangeAngleBetweenPlanesHistogram<=0.0)))
    {
      fprintf(stderr, "ERROR: system %d: 'ComputeAngleBetweenPlanesHistograms yes' needs 'NumberOfElementsAngleBetweenPlanesHistogram' >= 1 (now %d)\n",
              j,NumberOfElementsAngleBetweenPlanesHistogram);
      fprintf(stderr, "       and 'MaxRangeAngleBetweenPlanesHistogram' > 0 (now %g degrees); there are no default values.\n",
              (double)MaxRangeAngleBetweenPlanesHistogram);
      exit(1);
    }
  }

  // the CFC-RXMC lambda move bins the reaction lambdas in 'CFCRXMCLambdaHistogramSize' bins (index=(int)(size*lambda), and
  // the biasing factors and the Wang-Landau histogram are allocated with this size): a size < 1 gives a zero-sized (or failed)
  // allocation and the index -1 or 0 into it. A restart file can only change it to a value >= 1 ('ReadRestartFile')
  if((NumberOfReactions>0)&&(RXMCLambdaHistogramSize<1))
  {
    fprintf(stderr, "ERROR: 'CFCRXMCLambdaHistogramSize' must be at least 1 (now %d) when reactions are defined\n",RXMCLambdaHistogramSize);
    exit(1);
  }

  // the CFCMC moves bin lambda in 'CFLambdaHistogramSize' bins (index=(int)(size*lambda), and the biasing factors are
  // allocated with this size): a size < 1 gives a zero-sized array and the index -1 or 0 into it. The value of the input is
  // used here; a restart file can only change it to a value >= 1 ('ReadRestartFile')
  for(i=0;i<NumberOfComponents;i++)
  {
    int cf=(Components[i].FractionOfCFSwapLambdaMove>0.0)||(Components[i].FractionOfCBCFSwapLambdaMove>0.0)||
           (Components[i].FractionOfCFWidomLambdaMove>0.0)||(Components[i].FractionOfCFGibbsChangeMove>0.0)||
           (Components[i].FractionOfCBCFGibbsChangeMove>0.0)||(Components[i].FractionOfExchangeFractionalParticleMove>0.0)||
           (Components[i].FractionOfCFGibbsSwapFractionalMoleculeToOtherBoxMove>0.0)||
           (Components[i].FractionOfCFGibbsLambdaChangeMove>0.0)||(Components[i].FractionOfCFGibbsFractionalToIntegerMove>0.0)||
           (Components[i].FractionOfCFCRXMCLambdaChangeMove>0.0);
    for(j=0;j<NumberOfSystems;j++)
      if(Components[i].CFMoleculePresent[j]||Components[i].RXMCMoleculesPresent[j]) cf=TRUE;
    if(cf&&(Components[i].CFLambdaHistogramSize<1))
    {
      fprintf(stderr, "ERROR: 'CFLambdaHistogramSize' of component %d must be at least 1\n",i);
      exit(1);
    }
  }

  // the framework 1-4 scaling ('FrameworkIntra14VDWScalingValue', 'FrameworkIntra14ChargeChargeScalingValue') is not used by any
  // energy, force or Hessian routine: the framework 1-4 pairs are either fully included or fully excluded
  for(j=0;j<NumberOfSystems;j++)
  {
    if((Framework[j].FrameworkModel!=NONE)&&
       ((Framework[j].Intra14VDWScalingValue!=1.0)||(Framework[j].Intra14ChargeChargeScalingValue!=1.0)))
    {
      fprintf(stderr, "ERROR: system %d: 'FrameworkIntra14VDWScalingValue' (%g) and 'FrameworkIntra14ChargeChargeScalingValue' (%g): the\n",
              j,(double)Framework[j].Intra14VDWScalingValue,(double)Framework[j].Intra14ChargeChargeScalingValue);
      fprintf(stderr, "       scaling of the framework 1-4 interactions is not implemented (only 1.0 is supported). To exclude the 1-4 pairs\n");
      fprintf(stderr, "       completely use 'Remove14NeighboursFromVDWInteraction' / 'Remove14NeighboursFromChargeChargeInteraction' (or\n");
      fprintf(stderr, "       'RemoveTorsionNeighboursFromLongRangeInteraction').\n");
      exit(1);
    }
  }

  // the molecular-orientation autocorrelation function with 'MolecularOrientationType MolecularVector' rotates the vector
  // 'MolecularOrientationVector' with the orientation (quaternion) of group 'MolecularOrientationGroup' of every adsorbate
  // and cation ('GetOrientationalVectorAdsorbates/Cations'): the group has to exist and be rigid (only rigid groups have an
  // orientation) in every component, and the vector must not be zero
  for(j=0;j<NumberOfSystems;j++)
  {
    if(ComputeMolecularOrientationOrderN[j]&&(MolecularOrientationType==MOLECULAR_VECTOR))
    {
      if((SQR(MolecularOrientationVector.x)+SQR(MolecularOrientationVector.y)+SQR(MolecularOrientationVector.z))<=0.0)
      {
        fprintf(stderr, "ERROR: 'MolecularOrientationType MolecularVector' needs a nonzero 'MolecularOrientationVector'.\n");
        exit(1);
      }
      for(i=0;i<NumberOfComponents;i++)
      {
        if((MolecularOrientationGroup<0)||(MolecularOrientationGroup>=Components[i].NumberOfGroups)||
           (!Components[i].Groups[MolecularOrientationGroup].Rigid))
        {
          fprintf(stderr, "ERROR: 'MolecularOrientationType MolecularVector' (MOACF, system %d) uses the orientation of group %d\n",
                  j,MolecularOrientationGroup);
          fprintf(stderr, "       ('MolecularOrientationGroup') of every molecule, but component '%s' has no rigid group %d (it has %d\n",
                  Components[i].Name,MolecularOrientationGroup,Components[i].NumberOfGroups);
          fprintf(stderr, "       group(s)); only rigid groups have an orientation.\n");
          exit(1);
        }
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

  // the lambda-change move of the reaction ensemble ('CFCRXMCLambdaChangeMove') computes only the VDW and charge-charge (and
  // charge Ewald Fourier) energy differences of the reacting molecules: their charge-bond-dipole interactions with the bond
  // dipoles of the framework and of the other molecules are left out
  if(MonteCarloMovesAreRun()&&(NumberOfReactions>0)&&(ProbabilityCFCRXMCLambdaChangeMove>0.0)&&(ChargeMethod!=NONE))
  {
    int f1,l,charged=FALSE,dipoles=FALSE;

    for(i=0;i<NumberOfComponents;i++)
    {
      for(l=0;l<NumberOfReactions;l++)
        if(((ReactantsStoichiometry[l][i]>0)||(ProductsStoichiometry[l][i]>0))&&Components[i].HasCharges) charged=TRUE;
      if(Components[i].NumberOfBondDipoles>0) dipoles=TRUE;
    }
    for(j=0;j<NumberOfSystems;j++)
      for(f1=0;f1<Framework[j].NumberOfFrameworks;f1++)
        if(Framework[j].NumberOfBondDipoles[f1]>0) dipoles=TRUE;
    if(charged&&dipoles)
    {
      fprintf(stderr, "ERROR: the reaction-ensemble lambda move ('ProbabilityCFCRXMCLambdaChangeMove') does not compute the interactions of\n");
      fprintf(stderr, "       the charges of the reacting molecules with bond dipoles (of the framework or of other components): bond\n");
      fprintf(stderr, "       dipoles are not supported together with charged reacting components.\n");
      exit(1);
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

  // fractional molecules (CFCMC, CB/CFCMC, CF-Gibbs, CF-Widom, CFC-RXMC): only the Lennard-Jones potentials (plain, smoothed3,
  // smoothed5) and the zero potential have a continuous-fractional (lambda-scaled) version ('ChangeVDWtoCFVDW', potentials.c).
  // Any other VDW potential of a pseudo-atom type of such a component would act at full strength at every lambda.
  // (the charges are scaled with lambda separately, for every charge method)
  {
    int f1,sys,k,*used;

    used=(int*)calloc(NumberOfPseudoAtoms,sizeof(int));
    for(i=0;i<NumberOfComponents;i++)
      for(k=0;k<Components[i].NumberOfAtoms;k++)
        used[Components[i].Type[k]]=TRUE;
    for(sys=0;sys<NumberOfSystems;sys++)
      for(f1=0;f1<Framework[sys].NumberOfFrameworks;f1++)
        for(k=0;k<Framework[sys].NumberOfAtoms[f1];k++)
          used[Framework[sys].Atoms[f1][k].Type]=TRUE;
    for(i=0;i<NumberOfPseudoAtoms;i++)
      for(j=0;j<NumberOfPseudoAtoms;j++)
      {
        // the WCA potential is defined as the Lennard-Jones potential shifted up by epsilon and truncated at its minimum
        // 2^(1/6) sigma ('PotentialValue'); unshifted ('truncated' in force_field_mixing_rules.def/force_field.def) it jumps
        // by epsilon at the minimum, which the energy-based (impulsive) pressure correction does not describe
        if((PotentialType[i][j]==WCA)&&(!ShiftPotential[i][j])&&used[i]&&used[j])
        {
          fprintf(stderr,"ERROR: the WCA potential of the pair %s-%s is truncated (not shifted): the WCA potential is defined as\n"
                         "       the shifted Lennard-Jones potential; use 'shifted' for this pair in 'force_field_mixing_rules.def' or\n"
                         "       'force_field.def'.\n",PseudoAtoms[i].Name,PseudoAtoms[j].Name);
          exit(1);
        }
        if((PseudoAtoms[i].CF||PseudoAtoms[j].CF)&&used[i]&&used[j])
        {
          switch(PotentialType[i][j])
          {
            case UNDEFINED_POTENTIAL:
            case ZERO_POTENTIAL:
            case ZERO_POTENTIAL_CONTINUOUS_FRACTIONAL:
            case LENNARD_JONES_CONTINUOUS_FRACTIONAL:
            case LENNARD_JONES_CONTINUOUS_FRACTIONAL_SMOOTHED3:
            case LENNARD_JONES_CONTINUOUS_FRACTIONAL_SMOOTHED5:
              break;
            default:
              fprintf(stderr,"ERROR: the VDW potential of the pair %s-%s is not supported for fractional molecules (CFCMC, CB/CFCMC,\n"
                             "       CFCMC-Gibbs, CFCMC-Widom, CFC-RXMC): only 'LENNARD_JONES', 'LENNARD_JONES_SMOOTHED3', 'LENNARD_JONES_SMOOTHED5'\n"
                             "       and 'NONE' have a version that is scaled with lambda; this potential would act at full strength.\n",
                             PseudoAtoms[i].Name,PseudoAtoms[j].Name);
              exit(1);
          }
        }
      }
    free(used);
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
  // (the moves are only run in Monte Carlo and in the Monte Carlo initialization cycles of molecular dynamics and minimization;
  // molecular dynamics in the MuVT, MuPT and MuPTPR ensembles inserts and deletes molecules with the swap move as well)
  {
    int MoleculesChange=FALSE;

    if(MonteCarloMovesAreRun())
    {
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
    }
    // the reaction move is run wherever the Monte Carlo moves are run; the alchemical and osmostat moves only in Monte Carlo
    if(MonteCarloMovesAreRun()&&(NumberOfReactions>0)&&(ProbabilityCFCRXMCLambdaChangeMove>0.0)) MoleculesChange=TRUE;
    if(SimulationType==MONTE_CARLO)
    {
      if((NumberAlchemicalReactions>0)&&((ProbabilityAlchemicalTransformationMove>0.0)||(ProbabilityWidomOsmostatCalculationMove>0.0)))
        MoleculesChange=TRUE;
    }
    if(SimulationType==MOLECULAR_DYNAMICS)
    {
      int sys;

      for(sys=0;sys<NumberOfSystems;sys++)
        if((InitEnsemble[sys]==MuVT)||(InitEnsemble[sys]==MuPT)||(InitEnsemble[sys]==MuPTPR)||
           (RunEnsemble[sys]==MuVT)||(RunEnsemble[sys]==MuPT)||(RunEnsemble[sys]==MuPTPR))
          for(i=0;i<NumberOfComponents;i++)
            if(Components[i].FractionOfSwapMove>0.0) MoleculesChange=TRUE;
    }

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
        // the two-point dihedral measurements (printed after the minimization) keep pointers to the atoms as well
        CHECK_CONSTRAINT_DEFINITIONS(NumberOfTwoPointDihedralDefinitions,TwoPointDihedralDefinitions,6)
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

  // the constraints and the Monte Carlo moves (also in the Monte Carlo initialization cycles of molecular dynamics and minimization):
  // a move that changes a constrained molecule (or framework) has to include the constraint, which no Monte Carlo move does
  // except the hybrid MC/MD moves (RATTLE and the harmonic constraint forces) and the volume and box-shape moves (total energy)
  if(MonteCarloMovesAreRun())
  {
    int sys,m;

    for(sys=0;sys<NumberOfSystems;sys++)
    {
      #define CHECK_CONSTRAINT_MC_MOVES(number,definitions,n,hard,name) \
        for(m=0;m<number[sys];m++) \
          CheckConstraintWithMonteCarloMoves(sys,definitions[sys][m],n,hard,name,m);
      CHECK_CONSTRAINT_MC_MOVES(NumberOfDistanceConstraints,DistanceDefinitions,2,TRUE,"distance")
      CHECK_CONSTRAINT_MC_MOVES(NumberOfAngleConstraints,AngleDefinitions,3,TRUE,"angle")
      CHECK_CONSTRAINT_MC_MOVES(NumberOfDihedralConstraints,DihedralDefinitions,4,TRUE,"dihedral")
      CHECK_CONSTRAINT_MC_MOVES(NumberOfImproperDihedralConstraints,ImproperDihedralDefinitions,4,TRUE,"improper-dihedral")
      CHECK_CONSTRAINT_MC_MOVES(NumberOfInversionBendConstraints,InversionBendDefinitions,4,TRUE,"inversion-bend")
      CHECK_CONSTRAINT_MC_MOVES(NumberOfOutOfPlaneDistanceConstraints,OutOfPlaneDistanceDefinitions,4,TRUE,"out-of-plane-distance")
      CHECK_CONSTRAINT_MC_MOVES(NumberOfHarmonicDistanceConstraints,HarmonicDistanceDefinitions,2,FALSE,"harmonic distance")
      CHECK_CONSTRAINT_MC_MOVES(NumberOfHarmonicAngleConstraints,HarmonicAngleDefinitions,3,FALSE,"harmonic angle")
      CHECK_CONSTRAINT_MC_MOVES(NumberOfHarmonicDihedralConstraints,HarmonicDihedralDefinitions,4,FALSE,"harmonic dihedral")
      #undef CHECK_CONSTRAINT_MC_MOVES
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

  // the chiral-inversion move ('ChiralInversionMove') changes the type of the molecules of components A and B
  // ('ParallelMolFractionComponentA/B') and swaps their fractional molecules: it is rejected whenever only one of the two components
  // has a fractional molecule in the system. That is always the case for the Gibbs CFCMC moves with a single fractional molecule
  // (CFGibbsSwapFractionalMoleculeToOtherBox, CFGibbsLambdaChange, CFGibbsFractionalToInteger; each fractional molecule is in one box
  // only), and when only one of the two components has CFCMC moves. The move also inverts the positions with the space group of the
  // framework ('ChiralInversionCartesian'), which does not exist without a framework.
  if(MonteCarloMovesAreRun()&&(ProbabilityChiralInversionMove>0.0))
  {
    if(SimulationSubType==GIBBS_CFCMC_SINGLE_FRACTIONAL_PARTICLE)
    {
      fprintf(stderr, "ERROR: the chiral-inversion move ('ChiralInversionProbability') is not supported with the Gibbs CFCMC moves with a\n");
      fprintf(stderr, "       single fractional molecule ('CFGibbsSwapFractionalMoleculeToOtherBoxMoveProbability', 'CFGibbsLambdaChangeMoveProbability',\n");
      fprintf(stderr, "       'CFGibbsFractionalToIntegerMoveProbability'): the fractional molecules of the two components are in different boxes.\n");
      exit(1);
    }
    // the move exchanges the types of the molecules of components A and B in place: two different, existing components of the
    // same kind (adsorbate or cation, they are stored in different lists) with the same number of atoms
    if((ParallelMolFractionComponentA<0)||(ParallelMolFractionComponentA>=NumberOfComponents)||
       (ParallelMolFractionComponentB<0)||(ParallelMolFractionComponentB>=NumberOfComponents)||
       (ParallelMolFractionComponentA==ParallelMolFractionComponentB))
    {
      fprintf(stderr, "ERROR: the chiral-inversion move ('ChiralInversionProbability') needs two different components 'ParallelMolFractionComponentA'\n");
      fprintf(stderr, "       and 'ParallelMolFractionComponentB' (now %d and %d; the defaults are 0 and 1) with 0 <= A,B < %d.\n",
              ParallelMolFractionComponentA,ParallelMolFractionComponentB,NumberOfComponents);
      exit(1);
    }
    if((Components[ParallelMolFractionComponentA].ExtraFrameworkMolecule!=Components[ParallelMolFractionComponentB].ExtraFrameworkMolecule)||
       (Components[ParallelMolFractionComponentA].NumberOfAtoms!=Components[ParallelMolFractionComponentB].NumberOfAtoms))
    {
      fprintf(stderr, "ERROR: the chiral-inversion move ('ChiralInversionProbability') needs components '%s' and '%s' ('ParallelMolFractionComponentA/B')\n",
              Components[ParallelMolFractionComponentA].Name,Components[ParallelMolFractionComponentB].Name);
      fprintf(stderr, "       to be both adsorbates or both cations, with the same number of atoms (the two are enantiomers).\n");
      exit(1);
    }
    // the accepted move switches only the 'Type' of the molecules: atoms (pseudo-atom types, charges), groups (the per-molecule
    // group array is allocated for the old component) and the intra-molecular interactions must be the same for A and B
    if(!ComponentsHaveSameTopology(ParallelMolFractionComponentA,ParallelMolFractionComponentB))
    {
      fprintf(stderr, "ERROR: the chiral-inversion move ('ChiralInversionProbability') changes the type of the molecules of components '%s'\n",
              Components[ParallelMolFractionComponentA].Name);
      fprintf(stderr, "       and '%s' ('ParallelMolFractionComponentA/B') in place: the two components need identical pseudo atoms, charges,\n",
              Components[ParallelMolFractionComponentB].Name);
      fprintf(stderr, "       groups (rigid/flexible, group atoms), and intra-molecular interactions (lists and parameters); only the\n");
      fprintf(stderr, "       positions and the chirality definitions may differ (the two are enantiomers).\n");
      exit(1);
    }
    for(j=0;j<NumberOfSystems;j++)
      if((Components[ParallelMolFractionComponentA].CFMoleculePresent[j]?1:0)!=(Components[ParallelMolFractionComponentB].CFMoleculePresent[j]?1:0))
      {
        fprintf(stderr, "ERROR: the chiral-inversion move ('ChiralInversionProbability') needs CFCMC moves on both or on neither of the two\n");
        fprintf(stderr, "       components '%s' and '%s' ('ParallelMolFractionComponentA/B', system %d): otherwise the move is always rejected.\n",
                Components[ParallelMolFractionComponentA].Name,Components[ParallelMolFractionComponentB].Name,j);
        exit(1);
      }
    for(j=0;j<NumberOfSystems;j++)
      if(Framework[j].FrameworkModel==NONE)
      {
        fprintf(stderr, "ERROR: the chiral-inversion move ('ChiralInversionProbability') needs a framework with an inversion centre (space\n");
        fprintf(stderr, "       group); system %d has no framework.\n",j);
        exit(1);
      }
  }

  // the parallel mol-fraction move ('ParallelMolFractionMove') exchanges the configurations of two neighbouring systems, with an
  // acceptance rule that uses the mol-fractions and numbers of molecules of components A and B ('ParallelMolFractionComponentA/B')
  if(MonteCarloMovesAreRun()&&(ProbabilityParallelMolFractionMove>0.0))
  {
    if(NumberOfSystems<2)
    {
      fprintf(stderr, "ERROR: the parallel mol-fraction move ('ParallelMolFractionProbability') needs at least two systems.\n");
      exit(1);
    }
    if((ParallelMolFractionComponentA<0)||(ParallelMolFractionComponentA>=NumberOfComponents)||
       (ParallelMolFractionComponentB<0)||(ParallelMolFractionComponentB>=NumberOfComponents)||
       (ParallelMolFractionComponentA==ParallelMolFractionComponentB))
    {
      fprintf(stderr, "ERROR: the parallel mol-fraction move ('ParallelMolFractionProbability') needs two different components\n");
      fprintf(stderr, "       'ParallelMolFractionComponentA' and 'ParallelMolFractionComponentB' (now %d and %d; the defaults are 0 and 1)\n",
              ParallelMolFractionComponentA,ParallelMolFractionComponentB);
      fprintf(stderr, "       with 0 <= A,B < %d.\n",NumberOfComponents);
      exit(1);
    }
  }

  // biased sampling ('BiasingMethod umbrella/ruizmontero'): the bias weight of the starting bead is part of the acceptance rules of
  // the translation, random-translation, (partial) reinsertion, reinsertion-in-place, in-plane reinsertion, swap, identity-change
  // and Gibbs particle-transfer moves; the rotation moves keep the starting bead in place, and parallel tempering (and its
  // hyper/mol-fraction variants) exchanges whole configurations (the product of the bias weights is unchanged). The CFCMC, CB/CFCMC
  // and reaction moves, the Gibbs identity change, the chiral inversion, the hybrid MC/MD and the alchemical moves do not include
  // the bias weight, nor do the volume, box-shape and Gibbs-volume moves (the scaling of the centers of mass moves the starting
  // bead of a molecule with more than one atom in fractional coordinates).
  if(MonteCarloMovesAreRun())
  {
    int k,l,sys,CellMoves=FALSE;
    const char *move;

    for(sys=0;sys<NumberOfSystems;sys++)
      if(MonteCarloMovesChangeCell(sys)) CellMoves=TRUE;

    for(i=0;i<NumberOfComponents;i++)
    {
      if(Components[i].Biased==NO_BIASING) continue;

      move=NULL;
      if(Components[i].FractionOfCFSwapLambdaMove>0.0) move="CFCMC swap";
      else if(Components[i].FractionOfCBCFSwapLambdaMove>0.0) move="CB/CFCMC swap";
      else if(Components[i].FractionOfCFWidomLambdaMove>0.0) move="CFCMC Widom";
      else if(Components[i].FractionOfCFGibbsChangeMove>0.0) move="CFCMC Gibbs particle transfer";
      else if(Components[i].FractionOfCBCFGibbsChangeMove>0.0) move="CB/CFCMC Gibbs particle transfer";
      else if(Components[i].FractionOfCFGibbsSwapFractionalMoleculeToOtherBoxMove>0.0) move="CFCMC Gibbs swap fractional molecule";
      else if(Components[i].FractionOfCFGibbsLambdaChangeMove>0.0) move="CFCMC Gibbs lambda change";
      else if(Components[i].FractionOfCFGibbsFractionalToIntegerMove>0.0) move="CFCMC Gibbs fractional-to-integer";
      else if(Components[i].FractionOfExchangeFractionalParticleMove>0.0) move="exchange fractional particle";
      else if(Components[i].FractionOfCFCRXMCLambdaChangeMove>0.0) move="reaction (CFC-RXMC)";
      else if(Components[i].FractionOfGibbsIdentityChangeMove>0.0) move="Gibbs identity change";
      else if(CellMoves&&(Components[i].NumberOfAtoms>1)) move="volume, box-shape or Gibbs-volume";
      else if((ProbabilityHybridNVEMove>0.0)||(ProbabilityHybridNPHMove>0.0)||(ProbabilityHybridNPHPRMove>0.0)) move="hybrid MC/MD";
      else if(ProbabilityChiralInversionMove>0.0) move="chiral inversion";
      else if((SimulationType==MONTE_CARLO)&&(NumberAlchemicalReactions>0)&&
              ((ProbabilityAlchemicalTransformationMove>0.0)||(ProbabilityWidomOsmostatCalculationMove>0.0)))
        move="alchemical transformation or Widom-osmostat";
      else if((NumberOfReactions>0)&&(ProbabilityCFCRXMCLambdaChangeMove>0.0))
      {
        for(k=0;k<NumberOfReactions;k++)
          if((ReactantsStoichiometry[k][i]>0)||(ProductsStoichiometry[k][i]>0)) move="reaction (CFC-RXMC)";
      }
      // Gibbs identity changes of other components into this one
      if(move==NULL)
      {
        for(k=0;k<NumberOfComponents;k++)
          if(Components[k].FractionOfGibbsIdentityChangeMove>0.0)
            for(l=0;l<Components[k].NumberOfGibbsIdentityChanges;l++)
              if(Components[k].GibbsIdentityChanges[l]==i) move="Gibbs identity change (from another component)";
      }
      if(move!=NULL)
      {
        fprintf(stderr, "ERROR: component '%s' uses biased sampling ('BiasingMethod'), and the %s move does not include the bias\n",
                Components[i].Name,move);
        fprintf(stderr, "       weight in its acceptance rule. Biased sampling is supported with the translation, random-translation,\n");
        fprintf(stderr, "       rotation, random-rotation, (partial) reinsertion, reinsertion-in-place, in-plane reinsertion, swap, identity-\n");
        fprintf(stderr, "       change, Gibbs particle-transfer, Widom and parallel-tempering moves (and volume moves for single atoms).\n");
        exit(1);
      }
    }
  }

  // fixed adsorbate and cation molecules, atoms and groups ('FixedAdsorbate...'/'FixedCation...', 'Active...',
  // 'AdsorbateFixedInitialization'/'CationFixedInitialization', or the restart file): the Monte Carlo moves do not look at the fixed
  // flags and move, regrow, delete or convert such molecules. With Ewald the structure factors of the fixed sites are moreover stored
  // once at the start ('PrecomputeFixedEwaldContributions') and left out of the full Fourier sum, so they no longer match the
  // positions (energy drift, and a ghost charge after a deletion). Refused for the components whose molecules the Monte Carlo moves
  // change; the hybrid MC/MD moves integrate with the fixed flags, and components without such moves are allowed.
  if(MonteCarloMovesAreRun())
  {
    int sys,m,k,l,type,moved;

    for(sys=0;sys<NumberOfSystems;sys++)
    {
      for(m=0;m<NumberOfAdsorbateMolecules[sys]+NumberOfCationMolecules[sys];m++)
      {
        int cation=(m>=NumberOfAdsorbateMolecules[sys]);
        int mol=cation?m-NumberOfAdsorbateMolecules[sys]:m;
        ATOM *atoms=cation?Cations[sys][mol].Atoms:Adsorbates[sys][mol].Atoms;
        GROUP *groups=cation?Cations[sys][mol].Groups:Adsorbates[sys][mol].Groups;
        int nr_atoms=cation?Cations[sys][mol].NumberOfAtoms:Adsorbates[sys][mol].NumberOfAtoms;
        int fixed=FALSE;

        type=cation?Cations[sys][mol].Type:Adsorbates[sys][mol].Type;
        for(k=0;k<nr_atoms;k++)
          if(atoms[k].Fixed.x||atoms[k].Fixed.y||atoms[k].Fixed.z) fixed=TRUE;
        for(k=0;k<Components[type].NumberOfGroups;k++)
          if(Components[type].Groups[k].Rigid&&
             (groups[k].FixedCenterOfMass.x||groups[k].FixedCenterOfMass.y||groups[k].FixedCenterOfMass.z||
              groups[k].FixedOrientation.x||groups[k].FixedOrientation.y||groups[k].FixedOrientation.z)) fixed=TRUE;
        if(!fixed) continue;

        moved=((Components[type].FractionOfTranslationMove>0.0)||(Components[type].FractionOfRandomTranslationMove>0.0)||
               (Components[type].FractionOfRotationMove>0.0)||(Components[type].FractionOfRandomRotationMove>0.0)||
               (Components[type].FractionOfPartialReinsertionMove>0.0)||(Components[type].FractionOfReinsertionMove>0.0)||
               (Components[type].FractionOfReinsertionInPlaceMove>0.0)||(Components[type].FractionOfReinsertionInPlaneMove>0.0)||
               (Components[type].FractionOfIdentityChangeMove>0.0)||(Components[type].FractionOfSwapMove>0.0)||
               (Components[type].FractionOfCFSwapLambdaMove>0.0)||(Components[type].FractionOfCBCFSwapLambdaMove>0.0)||
               (Components[type].FractionOfGibbsChangeMove>0.0)||(Components[type].FractionOfGibbsIdentityChangeMove>0.0)||
               (Components[type].FractionOfCFGibbsChangeMove>0.0)||(Components[type].FractionOfCBCFGibbsChangeMove>0.0)||
               (Components[type].FractionOfExchangeFractionalParticleMove>0.0)||
               (Components[type].FractionOfCFGibbsSwapFractionalMoleculeToOtherBoxMove>0.0)||
               (Components[type].FractionOfCFGibbsLambdaChangeMove>0.0)||(Components[type].FractionOfCFGibbsFractionalToIntegerMove>0.0)||
               (Components[type].FractionOfCFCRXMCLambdaChangeMove>0.0)||
               // the chiral inversion inverts the positions of all adsorbates and cations (not only those of A and B)
               (ProbabilityChiralInversionMove>0.0)||
               // the volume, box-shape and Gibbs-volume moves scale the positions of all adsorbates and cations
               (ProbabilityGibbsVolumeChangeMove>0.0)||
               (((ProbabilityVolumeChangeMove>0.0)||(ProbabilityBoxShapeChangeMove>0.0))&&
                (!((Framework[sys].FrameworkModel!=NONE)&&(Framework[sys].FrameworkModel!=FLEXIBLE))))||
               ((SimulationType==MONTE_CARLO)&&(NumberAlchemicalReactions>0)&&
                ((ProbabilityAlchemicalTransformationMove>0.0)||(ProbabilityWidomOsmostatCalculationMove>0.0))));
        if((NumberOfReactions>0)&&(ProbabilityCFCRXMCLambdaChangeMove>0.0))
          for(l=0;l<NumberOfReactions;l++)
            if((ReactantsStoichiometry[l][type]>0)||(ProductsStoichiometry[l][type]>0)) moved=TRUE;
        // the (Gibbs) identity-change moves of another component convert molecules in both directions: the molecules of this
        // component are converted when it is in the identity-change list of a component with that move
        for(l=0;l<NumberOfComponents;l++)
        {
          if(Components[l].FractionOfIdentityChangeMove>0.0)
            for(k=0;k<Components[l].NumberOfIdentityChanges;k++)
              if(Components[l].IdentityChanges[k]==type) moved=TRUE;
          if(Components[l].FractionOfGibbsIdentityChangeMove>0.0)
            for(k=0;k<Components[l].NumberOfGibbsIdentityChanges;k++)
              if(Components[l].GibbsIdentityChanges[k]==type) moved=TRUE;
        }
        if(moved)
        {
          fprintf(stderr, "ERROR: system %d: %s molecule %d of component '%s' has fixed atoms or groups ('Fixed%s...'/'Active%s...',\n",
                  sys,cation?"cation":"adsorbate",mol,Components[type].Name,cation?"Cation":"Adsorbate",cation?"Cation":"Adsorbate");
          fprintf(stderr, "       '%sFixedInitialization', or the restart file), but Monte Carlo moves act on this component and do not honour\n",
                  cation?"Cation":"Adsorbate");
          fprintf(stderr, "       the fixed flags (with Ewald the structure factors of the fixed sites are moreover pre-computed). Switch off the\n");
          fprintf(stderr, "       moves that act on this component (its own moves, identity changes of other components into it, reactions,\n");
          fprintf(stderr, "       chiral inversion, volume/box-shape/Gibbs-volume moves), or remove the fixed keywords.\n");
          exit(1);
        }
      }
    }
  }

  // the integrators (molecular dynamics, barrier recrossing, the hybrid MC/MD moves, and the NVE relaxation of the alchemical
  // and Widom-osmostat moves) divide by the mass of every free atom of a flexible framework or a flexible group, and by the mass
  // of every rigid group (Maxwell-Boltzmann velocities sqrt(kT/m), and dt/m in the velocity updates); core-shell shells are
  // integrated with their own mass as well. A free (not fully fixed) site with a mass <= 0 gives an infinite velocity.
  if((SimulationType==MOLECULAR_DYNAMICS)||(SimulationType==BARRIER_RECROSSING)||
     (MonteCarloMovesAreRun()&&((ProbabilityHybridNVEMove>0.0)||(ProbabilityHybridNPHMove>0.0)||(ProbabilityHybridNPHPRMove>0.0)))||
     ((SimulationType==MONTE_CARLO)&&(NumberAlchemicalReactions>0)&&
      ((ProbabilityAlchemicalTransformationMove>0.0)||(ProbabilityWidomOsmostatCalculationMove>0.0))))
  {
    int sys,f1,m,k,l,type;

    for(sys=0;sys<NumberOfSystems;sys++)
    {
      for(f1=0;f1<Framework[sys].NumberOfFrameworks;f1++)
        if(Framework[sys].FrameworkModels[f1]==FLEXIBLE)
          for(k=0;k<Framework[sys].NumberOfAtoms[f1];k++)
          {
            ATOM *at=&Framework[sys].Atoms[f1][k];
            if((!(at->Fixed.x&&at->Fixed.y&&at->Fixed.z))&&(PseudoAtoms[at->Type].Mass<=0.0))
            {
              fprintf(stderr, "ERROR: system %d: atom %d of the flexible framework %d has pseudo atom '%s' with mass %g, but it is\n",
                      sys,k,f1,PseudoAtoms[at->Type].Name,(double)PseudoAtoms[at->Type].Mass);
              fprintf(stderr, "       integrated in the equations of motion (molecular dynamics, barrier recrossing or hybrid MC/MD moves):\n");
              fprintf(stderr, "       give the pseudo atom a positive mass, or fix the atom.\n");
              exit(1);
            }
          }

      // the molecules present
      for(m=0;m<NumberOfAdsorbateMolecules[sys]+NumberOfCationMolecules[sys];m++)
      {
        int cation=(m>=NumberOfAdsorbateMolecules[sys]);
        int mol=cation?m-NumberOfAdsorbateMolecules[sys]:m;
        ATOM *atoms=cation?Cations[sys][mol].Atoms:Adsorbates[sys][mol].Atoms;
        GROUP *groups=cation?Cations[sys][mol].Groups:Adsorbates[sys][mol].Groups;

        type=cation?Cations[sys][mol].Type:Adsorbates[sys][mol].Type;
        for(l=0;l<Components[type].NumberOfGroups;l++)
        {
          if(Components[type].Groups[l].Rigid)
          {
            if((Components[type].Groups[l].Mass<=0.0)&&
               (!(groups[l].FixedCenterOfMass.x&&groups[l].FixedCenterOfMass.y&&groups[l].FixedCenterOfMass.z)))
            {
              fprintf(stderr, "ERROR: component '%s': rigid group %d has mass %g, but it is integrated in the equations of motion\n",
                      Components[type].Name,l,(double)Components[type].Groups[l].Mass);
              fprintf(stderr, "       (molecular dynamics, barrier recrossing or hybrid MC/MD moves): give its pseudo atoms a positive mass.\n");
              exit(1);
            }
          }
          else
            for(k=0;k<Components[type].Groups[l].NumberOfGroupAtoms;k++)
            {
              ATOM *at=&atoms[Components[type].Groups[l].Atoms[k]];
              if((!(at->Fixed.x&&at->Fixed.y&&at->Fixed.z))&&(PseudoAtoms[at->Type].Mass<=0.0))
              {
                fprintf(stderr, "ERROR: component '%s': atom %d (flexible) has pseudo atom '%s' with mass %g, but it is integrated in the\n",
                        Components[type].Name,Components[type].Groups[l].Atoms[k],PseudoAtoms[at->Type].Name,(double)PseudoAtoms[at->Type].Mass);
                fprintf(stderr, "       equations of motion (molecular dynamics, barrier recrossing or hybrid MC/MD moves): give the pseudo atom\n");
                fprintf(stderr, "       a positive mass, put it in a rigid group, or fix the atom.\n");
                exit(1);
              }
            }
        }
      }
    }

    // the molecules that are created or inserted later (free, unless fixed in the component definition): created at start-up,
    // inserted by swap/CFCMC moves, converted into by (Gibbs) identity changes, created by reactions (RXMC), or inserted as
    // salt ions or solvent by the alchemical and Widom-osmostat moves (the indices are validated further below)
    for(i=0;i<NumberOfComponents;i++)
    {
      int present=Components[i].Swapable;
      for(sys=0;sys<NumberOfSystems;sys++)
        if((Components[i].CreateNumberOfMolecules[sys]>0)||Components[i].CFMoleculePresent[sys]||
           Components[i].RXMCMoleculesPresent[sys]) present=TRUE;
      for(l=0;l<NumberOfComponents;l++)
      {
        if(Components[l].FractionOfIdentityChangeMove>0.0)
          for(k=0;k<Components[l].NumberOfIdentityChanges;k++)
            if(Components[l].IdentityChanges[k]==i) present=TRUE;
        if(Components[l].FractionOfGibbsIdentityChangeMove>0.0)
          for(k=0;k<Components[l].NumberOfGibbsIdentityChanges;k++)
            if(Components[l].GibbsIdentityChanges[k]==i) present=TRUE;
      }
      if(MonteCarloMovesAreRun()&&(ProbabilityCFCRXMCLambdaChangeMove>0.0))
        for(l=0;l<NumberOfReactions;l++)
          if((ReactantsStoichiometry[l][i]>0)||(ProductsStoichiometry[l][i]>0)) present=TRUE;
      if((SimulationType==MONTE_CARLO)&&(NumberAlchemicalReactions>0)&&
         ((ProbabilityAlchemicalTransformationMove>0.0)||(ProbabilityWidomOsmostatCalculationMove>0.0)))
      {
        if(SolventIndex==i) present=TRUE;
        for(l=0;l<NumberAlchemicalReactions;l++)
          if((SaltIndex[l][0]==i)||(SaltIndex[l][1]==i)) present=TRUE;
      }
      if(!present) continue;
      for(l=0;l<Components[i].NumberOfGroups;l++)
      {
        if(Components[i].Groups[l].Rigid)
        {
          if(Components[i].Groups[l].Mass<=0.0)
          {
            fprintf(stderr, "ERROR: component '%s': rigid group %d has mass %g, but it is integrated in the equations of motion\n",
                    Components[i].Name,l,(double)Components[i].Groups[l].Mass);
            fprintf(stderr, "       (molecular dynamics, barrier recrossing or hybrid MC/MD moves): give its pseudo atoms a positive mass.\n");
            exit(1);
          }
        }
        else
          for(k=0;k<Components[i].Groups[l].NumberOfGroupAtoms;k++)
          {
            int a=Components[i].Groups[l].Atoms[k];
            if((!Components[i].Fixed[a])&&(PseudoAtoms[Components[i].Type[a]].Mass<=0.0))
            {
              fprintf(stderr, "ERROR: component '%s': atom %d (flexible) has pseudo atom '%s' with mass %g, but it is integrated in the\n",
                      Components[i].Name,a,PseudoAtoms[Components[i].Type[a]].Name,(double)PseudoAtoms[Components[i].Type[a]].Mass);
              fprintf(stderr, "       equations of motion (molecular dynamics, barrier recrossing or hybrid MC/MD moves): give the pseudo atom\n");
              fprintf(stderr, "       a positive mass, put it in a rigid group, or fix the atom.\n");
              exit(1);
            }
          }
      }
    }
  }

  // the in-plane bend 'MM3_IN_PLANE_BEND' is not implemented in the Hessian routines (minimization, numerical derivatives, spectra,
  // phonon dispersion) and the Born-term routines (elastic constants): they abort with 'TO BE DONE'/'not implemented'
  if((SimulationType==MINIMIZATION)||(SimulationType==GLOBAL_MINIMIZATION)||(SimulationType==NUMERICAL)||
     (SimulationType==SPECTRA)||(SimulationType==PHONON_DISPERSION)||ComputeBornTerm)
  {
    int f1,sys,k;

    for(sys=0;sys<NumberOfSystems;sys++)
      for(f1=0;f1<Framework[sys].NumberOfFrameworks;f1++)
        if(Framework[sys].FrameworkModels[f1]==FLEXIBLE)
          for(k=0;k<Framework[sys].NumberOfBends[f1];k++)
            if(Framework[sys].BendType[f1][k]==MM3_IN_PLANE_BEND)
            {
              fprintf(stderr, "ERROR: framework %d of system %d has an 'MM3_IN_PLANE_BEND' bend, which is not implemented in the second\n",f1,sys);
              fprintf(stderr, "       derivatives (minimization, numerical derivatives, spectra, phonon dispersion) and the Born term (elastic constants).\n");
              exit(1);
            }
    for(i=0;i<NumberOfComponents;i++)
      for(k=0;k<Components[i].NumberOfBends;k++)
        if(Components[i].BendType[k]==MM3_IN_PLANE_BEND)
        {
          fprintf(stderr, "ERROR: component '%s' has an 'MM3_IN_PLANE_BEND' bend, which is not implemented in the second derivatives\n",
                  Components[i].Name);
          fprintf(stderr, "       (minimization, numerical derivatives, spectra, phonon dispersion) and the Born term (elastic constants).\n");
          exit(1);
        }
  }

  // the in-plane reinsertion ('ReinsertionInPlaneAdsorbateMove/CationMove') only implements the Cartesian translation directions
  // (XYZ, XY, XZ, YZ, X, Y, Z): for the other directions the displacement is zero
  if(MonteCarloMovesAreRun())
  {
    for(i=0;i<NumberOfComponents;i++)
    {
      int dir=Components[i].TranslationDirection;
      if((Components[i].FractionOfReinsertionInPlaneMove>0.0)&&
         (dir!=XYZ_DIR)&&(dir!=XY_DIR)&&(dir!=XZ_DIR)&&(dir!=YZ_DIR)&&(dir!=X_DIR)&&(dir!=Y_DIR)&&(dir!=Z_DIR))
      {
        fprintf(stderr, "ERROR: component '%s': the in-plane reinsertion move ('ReinsertionInPlaneProbability') only supports the Cartesian\n",
                Components[i].Name);
        fprintf(stderr, "       'TranslationDirection' values XYZ, XY, XZ, YZ, X, Y and Z (for the others the molecule is not displaced).\n");
        exit(1);
      }
    }
  }

  // out-of-plane distance constraints ('OutOfPlaneConstraint') are read and printed, but no energy, force, RATTLE or minimization
  // routine evaluates them: the constraint would silently be ignored
  for(j=0;j<NumberOfSystems;j++)
  {
    if(NumberOfOutOfPlaneDistanceConstraints[j]>0)
    {
      fprintf(stderr, "ERROR: system %d: the keyword 'OutOfPlaneConstraint' (out-of-plane distance constraint) is not supported: the\n",j);
      fprintf(stderr, "       constraint is not implemented in the energy, force, RATTLE or minimization routines.\n");
      exit(1);
    }
  }

  // vibrational spectra: the shells are eliminated from the Hessian and the constraints are projected out with the core
  // coordinates only ('ProjectConstraintsFromHessianMatrixMassWeighted'): the shell part of a constraint would be dropped
  if(SimulationType==SPECTRA)
  {
    int sys,m,k,bad;

    for(sys=0;sys<NumberOfSystems;sys++)
    {
      bad=FALSE;
      #define CHECK_SHELL_CONSTRAINT(number,constraints,n) \
        for(m=0;m<number[sys];m++) \
          for(k=0;k<n;k++) \
            if(PseudoAtoms[constraints[sys][m][k]->Type].CoreShell==SHELL) bad=TRUE;
      CHECK_SHELL_CONSTRAINT(NumberOfDistanceConstraints,DistanceConstraints,2)
      CHECK_SHELL_CONSTRAINT(NumberOfAngleConstraints,AngleConstraints,3)
      CHECK_SHELL_CONSTRAINT(NumberOfDihedralConstraints,DihedralConstraints,4)
      CHECK_SHELL_CONSTRAINT(NumberOfImproperDihedralConstraints,ImproperDihedralConstraints,4)
      CHECK_SHELL_CONSTRAINT(NumberOfInversionBendConstraints,InversionBendConstraints,4)
      CHECK_SHELL_CONSTRAINT(NumberOfHarmonicDistanceConstraints,HarmonicDistanceConstraints,2)
      CHECK_SHELL_CONSTRAINT(NumberOfHarmonicAngleConstraints,HarmonicAngleConstraints,3)
      CHECK_SHELL_CONSTRAINT(NumberOfHarmonicDihedralConstraints,HarmonicDihedralConstraints,4)
      #undef CHECK_SHELL_CONSTRAINT
      if(bad)
      {
        fprintf(stderr, "ERROR: system %d: constraints on shell atoms are not supported in the vibrational analysis (the shells are\n",sys);
        fprintf(stderr, "       eliminated from the Hessian).\n");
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

  // in 2D only the positions of single atoms are kept in the plane: the integrator (molecular dynamics, barrier recrossing, and the
  // hybrid MC/MD and alchemical moves) draws and integrates the velocities in 3D (and counts 3D degrees of freedom), the volume
  // move along c changes the non-periodic direction, and the CBMC growth and the (random) rotation moves generate the orientations of molecules in 3D
  if(Dimension!=3)
  {
    if((SimulationType==MOLECULAR_DYNAMICS)||(SimulationType==BARRIER_RECROSSING)||
       (MonteCarloMovesAreRun()&&((ProbabilityHybridNVEMove>0.0)||(ProbabilityHybridNPHMove>0.0)||(ProbabilityHybridNPHPRMove>0.0)))||
       ((SimulationType==MONTE_CARLO)&&(NumberAlchemicalReactions>0)&&
        ((ProbabilityAlchemicalTransformationMove>0.0)||(ProbabilityWidomOsmostatCalculationMove>0.0))))
    {
      fprintf(stderr, "ERROR: molecular dynamics, barrier recrossing, and the hybrid MC/MD and alchemical moves are only implemented\n");
      fprintf(stderr, "       for 'Dimension 3'.\n");
      exit(1);
    }
    // the volume move along c changes the non-periodic third direction
    if(MonteCarloMovesAreRun()&&(ProbabilityVolumeChangeMove>0.0)&&
       ((VolumeChangeDirection==3)||(VolumeChangeDirection==5)||(VolumeChangeDirection==6)))
    {
      fprintf(stderr, "ERROR: for 'Dimension %d' the volume move can not change the c-direction ('VolumeChangeDirection' c, bc or ac).\n",
              Dimension);
      exit(1);
    }
    for(i=0;i<NumberOfComponents;i++)
      if(Components[i].NumberOfAtoms>1)
      {
        fprintf(stderr, "ERROR: component '%s' has more than one atom: for 'Dimension %d' only single-atom components are supported\n",
                Components[i].Name,Dimension);
        fprintf(stderr, "       (the molecules are grown and rotated in 3D).\n");
        exit(1);
      }
  }

  // energy grids ('UseTabularGrid') are computed once for a static framework: a flexible framework (or one moved by the framework-
  // shift move) would use the static grid for the guests and the explicit interactions for the framework moves
  for(j=0;j<NumberOfSystems;j++)
  {
    if(Framework[j].FrameworkModel==GRID)
    {
      int f1,HasFlexible=FALSE;

      for(f1=0;f1<Framework[j].NumberOfFrameworks;f1++)
        if(Framework[j].FrameworkModels[f1]==FLEXIBLE) HasFlexible=TRUE;
      if(HasFlexible||(ProbabilityFrameworkChangeMove>0.0)||((ProbabilityFrameworkShiftMove>0.0)&&(Framework[j].NumberOfFrameworks>1)))
      {
        fprintf(stderr, "ERROR: system %d: energy grids ('UseTabularGrid') can not be combined with a flexible framework or with the\n",j);
        fprintf(stderr, "       framework-change or framework-shift move (the grid is computed for a static framework).\n");
        exit(1);
      }
    }
  }

  // barrier recrossing in the NPT and NPH ensembles: the isobaric integrator has no RATTLE steps (molecular dynamics refuses this
  // in 'molecular_dynamics.c'), and the barostat applies the isotropic external pressure only
  if(SimulationType==BARRIER_RECROSSING)
  {
    for(j=0;j<NumberOfSystems;j++)
    {
      if((RunEnsemble[j]==NPT)||(RunEnsemble[j]==NPH))
      {
        if(HasRattleConstraints(j))
        {
          fprintf(stderr, "ERROR: system %d: fixed bonds/bends/dihedrals or distance/angle/dihedral constraints (RATTLE) are not\n",j);
          fprintf(stderr, "       available in barrier recrossing for the isobaric ensembles; use NVE or NVT.\n");
          exit(1);
        }
        if(therm_baro_stats.UseExternalStress)
        {
          fprintf(stderr, "ERROR: system %d: 'ExternalStress' is not available in barrier recrossing: the barostat only applies the\n",j);
          fprintf(stderr, "       external pressure ('ExternalPressure').\n");
          exit(1);
        }
      }
    }
  }

  // the cell-changing Monte Carlo moves (volume, box-shape, Gibbs-volume, hybrid NPH/NPHPR) use the isotropic external pressure
  if(therm_baro_stats.UseExternalStress)
  {
    for(j=0;j<NumberOfSystems;j++)
    {
      if(MonteCarloMovesChangeCell(j))
      {
        fprintf(stderr, "ERROR: system %d: 'ExternalStress' is not available for the volume, box-shape, Gibbs-volume and hybrid NPH\n",j);
        fprintf(stderr, "       moves: these use the external pressure ('ExternalPressure'); the external stress is used in the\n");
        fprintf(stderr, "       minimization only.\n");
        exit(1);
      }
    }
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
        fprintf(stderr, "       directions, an atom of a rigid framework, or an atom of a rigid group of an adsorbate or cation; this is not\n");
        fprintf(stderr, "       supported in molecular dynamics (including the hybrid MC/MD and alchemical moves and barrier recrossing).\n");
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

  // the Gibbs moves use a single temperature for both boxes (e.g. 'GibbsVolumeMove' weighs the energy change of both boxes
  // with Beta of box A, and the particle-transfer moves use the Beta of one box): box 0 and box 1 must have the same temperature
  if(NumberOfSystems>=2)
  {
    int gibbs=(ProbabilityGibbsVolumeChangeMove>0.0);
    for(i=0;i<NumberOfComponents;i++)
      if((Components[i].FractionOfGibbsChangeMove>0.0)||(Components[i].FractionOfGibbsIdentityChangeMove>0.0)||
         (Components[i].FractionOfCFGibbsChangeMove>0.0)||(Components[i].FractionOfCBCFGibbsChangeMove>0.0)||
         (Components[i].FractionOfCFGibbsSwapFractionalMoleculeToOtherBoxMove>0.0)||
         (Components[i].FractionOfCFGibbsLambdaChangeMove>0.0)||(Components[i].FractionOfCFGibbsFractionalToIntegerMove>0.0))
        gibbs=TRUE;
    if(gibbs&&(fabs(therm_baro_stats.ExternalTemperature[0]-therm_baro_stats.ExternalTemperature[1])>1e-10))
    {
      fprintf(stderr,"ERROR: Gibbs moves (Gibbs volume-change, Gibbs swap/identity-change, and the CFCMC/CB-CFCMC Gibbs moves) are not\n"
                     "       supported for different 'ExternalTemperature' of box 0 (%g K) and box 1 (%g K): the acceptance rules\n"
                     "       use a single temperature for both boxes.\n",
                     (double)therm_baro_stats.ExternalTemperature[0],(double)therm_baro_stats.ExternalTemperature[1]);
      exit(1);
    }
  }

  // the hybrid NPH and NPHPR moves integrate with the isobaric integrators ('Integration', cases NPH and NPHPR), which have no
  // RATTLE steps: fixed bonds/bends/dihedrals and distance/angle/dihedral constraints would be ignored (the hybrid NVE move
  // integrates with RATTLE)
  if(MonteCarloMovesAreRun()&&((ProbabilityHybridNPHMove>0.0)||(ProbabilityHybridNPHPRMove>0.0)))
  {
    for(j=0;j<NumberOfSystems;j++)
    {
      for(i=0;i<NumberOfComponents;i++)
        if(ComponentWithRattleConstraintsInSystem(i,j))
        {
          fprintf(stderr,"ERROR: the hybrid NPH/NPHPR moves ('HybridNPHMoveProbability', 'HybridNPHPRMoveProbability') are not supported\n"
                         "       for component '%s' with fixed bonds/bends/dihedrals (RATTLE constraints, system %d): the isobaric\n"
                         "       integrators have no RATTLE steps. Use the hybrid NVE move ('HybridNVEMoveProbability') instead.\n",
                         Components[i].Name,j);
          exit(1);
        }
      if((NumberOfDistanceConstraints[j]>0)||(NumberOfAngleConstraints[j]>0)||(NumberOfDihedralConstraints[j]>0)||
         (NumberOfImproperDihedralConstraints[j]>0)||(NumberOfInversionBendConstraints[j]>0))
      {
        fprintf(stderr,"ERROR: the hybrid NPH/NPHPR moves ('HybridNPHMoveProbability', 'HybridNPHPRMoveProbability') are not supported\n"
                       "       with distance/angle/dihedral constraints (RATTLE constraints, system %d): the isobaric integrators\n"
                       "       have no RATTLE steps. Use the hybrid NVE move ('HybridNVEMoveProbability') instead.\n",j);
        exit(1);
      }
    }
  }

  // the Widom-osmostat move stores the alchemical work of all systems in one global list ('AlchemicalWorkStore'), and the
  // osmostat average of each system is computed from that list
  if((NumberOfSystems>1)&&(NumberAlchemicalReactions>0)&&(ProbabilityWidomOsmostatCalculationMove>0.0)&&
     (SimulationType==MONTE_CARLO))
  {
    fprintf(stderr,"ERROR: the Widom-osmostat move ('ProbabilityWidomOsmostatCalculationMove') is not supported with more than one\n"
                   "       system: the alchemical work of all systems is collected in a single list.\n");
    exit(1);
  }

  // rigid groups with an orientation fixed about only one or two axes ('FixedAdsorbateGroupOrientationX/Y/Z'; for cations
  // there are no such keywords, but the flags can come from a binary restart file): the integrator (molecular dynamics, barrier recrossing, and the hybrid MC/MD and
  // alchemical moves) only knows fully fixed or fully free orientations, and treats such a group as free
  // (the minimizer handles the axes separately; the Monte Carlo moves do not use the fixed flags of the rigid groups)
  if((SimulationType==MOLECULAR_DYNAMICS)||(SimulationType==BARRIER_RECROSSING)||
     (MonteCarloMovesAreRun()&&((ProbabilityHybridNVEMove>0.0)||(ProbabilityHybridNPHMove>0.0)||(ProbabilityHybridNPHPRMove>0.0)))||
     ((SimulationType==MONTE_CARLO)&&(NumberAlchemicalReactions>0)&&
      ((ProbabilityAlchemicalTransformationMove>0.0)||(ProbabilityWidomOsmostatCalculationMove>0.0))))
  {
    int m,l,n,type;
    INT_VECTOR3 fixed;

    for(j=0;j<NumberOfSystems;j++)
    {
      for(m=0;m<NumberOfAdsorbateMolecules[j];m++)
      {
        type=Adsorbates[j][m].Type;
        for(l=0;l<Components[type].NumberOfGroups;l++)
        {
          if(!Components[type].Groups[l].Rigid) continue;
          fixed=Adsorbates[j][m].Groups[l].FixedOrientation;
          n=(fixed.x?1:0)+(fixed.y?1:0)+(fixed.z?1:0);
          if((n>0)&&(n<3))
          {
            fprintf(stderr,"ERROR: system %d: adsorbate molecule %d, group %d has its orientation fixed about only one or two axes\n"
                           "       ('FixedAdsorbateGroupOrientationX/Y/Z'): this is not supported in molecular dynamics (including the\n"
                           "       hybrid MC/MD and alchemical moves and barrier recrossing), which treats the orientation as free.\n"
                           "       Fix all three axes ('FixedAdsorbateGroupOrientation') or none.\n",j,m,l);
            exit(1);
          }
        }
      }
      for(m=0;m<NumberOfCationMolecules[j];m++)
      {
        type=Cations[j][m].Type;
        for(l=0;l<Components[type].NumberOfGroups;l++)
        {
          if(!Components[type].Groups[l].Rigid) continue;
          fixed=Cations[j][m].Groups[l].FixedOrientation;
          n=(fixed.x?1:0)+(fixed.y?1:0)+(fixed.z?1:0);
          if((n>0)&&(n<3))
          {
            fprintf(stderr,"ERROR: system %d: cation molecule %d, group %d has its orientation fixed about only one or two axes\n"
                           "       (e.g. from a binary restart file): this is not supported in molecular dynamics (including the\n"
                           "       hybrid MC/MD and alchemical moves and barrier recrossing), which treats the orientation as free.\n"
                           "       Fix all three axes ('FixedCationGroupOrientation') or none.\n",j,m,l);
            exit(1);
          }
        }
      }
    }
  }

  // 'RestrictMovesToBox/Prism/Cylinder/Sphere': the insertion moves place the first bead only inside the allowed region (CBMC
  // 'HandleFirstBead', 'CFGibbsSwapFractionalMoleculeToOtherBoxMove'), while their acceptance rules (and the Widom averages)
  // use the volume of the whole box: the effective fugacity is too high by the ratio of the box volume to the allowed volume
  {
    int r,MuEnsemble=FALSE,InReaction;

    if(SimulationType==MOLECULAR_DYNAMICS)
      for(j=0;j<NumberOfSystems;j++)
        if((InitEnsemble[j]==MuVT)||(InitEnsemble[j]==MuPT)||(InitEnsemble[j]==MuPTPR)||
           (RunEnsemble[j]==MuVT)||(RunEnsemble[j]==MuPT)||(RunEnsemble[j]==MuPTPR)) MuEnsemble=TRUE;
    for(i=0;i<NumberOfComponents;i++)
    {
      if(!Components[i].RestrictMoves) continue;
      InReaction=FALSE;
      for(r=0;r<NumberOfReactions;r++)
        if((ReactantsStoichiometry[r][i]>0)||(ProductsStoichiometry[r][i]>0)) InReaction=TRUE;
      if((MonteCarloMovesAreRun()&&
          ((Components[i].FractionOfSwapMove>0.0)||(Components[i].FractionOfCFSwapLambdaMove>0.0)||
           (Components[i].FractionOfCBCFSwapLambdaMove>0.0)||(Components[i].FractionOfWidomMove>0.0)||
           (Components[i].FractionOfGibbsWidomMove>0.0)||(Components[i].FractionOfGibbsChangeMove>0.0)||
           (Components[i].FractionOfCFWidomLambdaMove>0.0)||
           (Components[i].FractionOfCFGibbsChangeMove>0.0)||(Components[i].FractionOfCBCFGibbsChangeMove>0.0)||
           (Components[i].FractionOfCFGibbsSwapFractionalMoleculeToOtherBoxMove>0.0)))||
         (MuEnsemble&&(Components[i].FractionOfSwapMove>0.0))||
         (MonteCarloMovesAreRun()&&InReaction&&(ProbabilityCFCRXMCLambdaChangeMove>0.0)))
      {
        fprintf(stderr,"ERROR: component '%s': restricted moves ('RestrictMovesToBox', 'RestrictMovesToPrism', 'RestrictMovesToCylinder',\n"
                       "       'RestrictMovesToSphere') are not supported with the insertion moves (swap, CFCMC/CB-CFCMC swap, Widom,\n"
                       "       CFCMC-Widom, Gibbs-Widom, Gibbs particle transfer, CFCMC/CB-CFCMC Gibbs transfer, reaction moves): the molecules are\n"
                       "       inserted in the allowed region only, while the acceptance rules use the volume of the whole box.\n",
                       Components[i].Name);
        exit(1);
      }
    }

    // the alchemical transformation and Widom-osmostat moves build transient components from the solvent and the salt without
    // the restriction ('alchemical_transformation.c': RestrictMoves=FALSE for the transient component), and insert and delete
    // the solvent and salt molecules with the volume of the whole box
    if((SimulationType==MONTE_CARLO)&&(NumberAlchemicalReactions>0)&&
       ((ProbabilityAlchemicalTransformationMove>0.0)||(ProbabilityWidomOsmostatCalculationMove>0.0)))
    {
      int n,c;

      for(n=-1;n<2*NumberAlchemicalReactions;n++)
      {
        c=(n<0)?SolventIndex:SaltIndex[n/2][n%2];
        if((c>=0)&&(c<NumberOfComponents)&&Components[c].RestrictMoves)
        {
          fprintf(stderr,"ERROR: component '%s': restricted moves ('RestrictMovesToBox', 'RestrictMovesToPrism', 'RestrictMovesToCylinder',\n"
                         "       'RestrictMovesToSphere') are not supported for the solvent or salt of the alchemical transformation and\n"
                         "       Widom-osmostat moves: the transient molecules are not restricted and the moves use the whole box.\n",
                         Components[c].Name);
          exit(1);
        }
      }

      // the Widom-osmostat move integrates all molecules with NVE molecular dynamics (no hard walls) and uses the work
      // without a test of the restricted regions: no component may have a restriction
      if(ProbabilityWidomOsmostatCalculationMove>0.0)
      {
        for(c=0;c<NumberOfComponents;c++)
          if(Components[c].RestrictMoves)
          {
            fprintf(stderr,"ERROR: component '%s': restricted moves ('RestrictMovesToBox', 'RestrictMovesToPrism', 'RestrictMovesToCylinder',\n"
                           "       'RestrictMovesToSphere') are not supported with the Widom-osmostat move: its molecular-dynamics part\n"
                           "       moves all molecules without the restriction.\n",Components[c].Name);
            exit(1);
          }
      }
    }
  }

  // the tail corrections are the 3D integrals 2 pi N_i N_j/V int r^2 u(r) dr ('CalculateTailCorrection'): in 2D the integral
  // has to be 2 pi N_i N_j/A int r u(r) dr, which is not implemented
  if(Dimension!=3)
  {
    int f1,sys,k,FlexibleFramework=FALSE,*used;

    // 1: atom type of a component, 2: atom type of a framework
    used=(int*)calloc(NumberOfPseudoAtoms,sizeof(int));
    for(i=0;i<NumberOfComponents;i++)
      for(k=0;k<Components[i].NumberOfAtoms;k++)
        used[Components[i].Type[k]]|=1;
    for(sys=0;sys<NumberOfSystems;sys++)
      for(f1=0;f1<Framework[sys].NumberOfFrameworks;f1++)
      {
        if(Framework[sys].FrameworkModels[f1]==FLEXIBLE) FlexibleFramework=TRUE;
        for(k=0;k<Framework[sys].NumberOfAtoms[f1];k++)
          used[Framework[sys].Atoms[f1][k].Type]|=2;
      }
    for(i=0;i<NumberOfPseudoAtoms;i++)
      for(j=0;j<NumberOfPseudoAtoms;j++)
        if(TailCorrection[i][j]&&used[i]&&used[j]&&((used[i]&1)||(used[j]&1)||FlexibleFramework))
        {
          fprintf(stderr,"ERROR: tail corrections ('tail' in 'force_field_mixing_rules.def' or 'force_field.def', pair %s-%s) are not\n"
                         "       supported for 'Dimension %d': the tail correction is the 3D integral; switch the tail correction off.\n",
                         PseudoAtoms[i].Name,PseudoAtoms[j].Name,Dimension);
          exit(1);
        }
    free(used);

    // the translation directions with a component along z or along c ('GetDisplacementVector', and the in-plane reinsertion)
    // move the molecules out of the plane; the default (XYZ, ABC) uses 'Dimension' directions
    for(i=0;i<NumberOfComponents;i++)
    {
      int dir=Components[i].TranslationDirection;
      if(MonteCarloMovesAreRun()&&
         ((Components[i].FractionOfTranslationMove>0.0)||(Components[i].FractionOfReinsertionInPlaneMove>0.0))&&
         (dir!=XYZ_DIR)&&(dir!=XY_DIR)&&(dir!=X_DIR)&&(dir!=Y_DIR)&&(dir!=ABC_DIR)&&(dir!=AB_DIR)&&(dir!=A_DIR)&&(dir!=B_DIR))
      {
        fprintf(stderr,"ERROR: component '%s': 'TranslationDirection' with a z- or c-component (XZ, YZ, Z, AC, BC, C, ORTHOGONAL_TO_...)\n"
                       "       is not supported for 'Dimension %d': the molecules would move out of the plane (use XY, X, Y, AB, A or B).\n",
                       Components[i].Name,Dimension);
        exit(1);
      }
    }
  }

  // the constraint terms of the minimizer and the Hessian (minimization, numerical derivatives, spectra, phonon dispersion, and the
  // elastic constants of a minimization) use the atomic Hessian indices only: for an atom of a rigid group (index -1) the
  // gradient on the center of mass and orientation of the group is dropped
  if((SimulationType==MINIMIZATION)||(SimulationType==GLOBAL_MINIMIZATION)||(SimulationType==NUMERICAL)||
     (SimulationType==SPECTRA)||(SimulationType==PHONON_DISPERSION))
  {
    int sys,m,k,bad;

    for(sys=0;sys<NumberOfSystems;sys++)
    {
      bad=FALSE;
      #define CHECK_RIGID_CONSTRAINT(number,constraints,n) \
        for(m=0;m<number[sys];m++) \
          for(k=0;k<n;k++) \
            if(ConstraintAtomInRigidGroup(sys,constraints[sys][m][k])) bad=TRUE;
      CHECK_RIGID_CONSTRAINT(NumberOfDistanceConstraints,DistanceConstraints,2)
      CHECK_RIGID_CONSTRAINT(NumberOfAngleConstraints,AngleConstraints,3)
      CHECK_RIGID_CONSTRAINT(NumberOfDihedralConstraints,DihedralConstraints,4)
      CHECK_RIGID_CONSTRAINT(NumberOfImproperDihedralConstraints,ImproperDihedralConstraints,4)
      CHECK_RIGID_CONSTRAINT(NumberOfInversionBendConstraints,InversionBendConstraints,4)
      CHECK_RIGID_CONSTRAINT(NumberOfHarmonicDistanceConstraints,HarmonicDistanceConstraints,2)
      CHECK_RIGID_CONSTRAINT(NumberOfHarmonicAngleConstraints,HarmonicAngleConstraints,3)
      CHECK_RIGID_CONSTRAINT(NumberOfHarmonicDihedralConstraints,HarmonicDihedralConstraints,4)
      #undef CHECK_RIGID_CONSTRAINT
      if(bad)
      {
        fprintf(stderr,"ERROR: system %d: distance/angle/dihedral/improper-dihedral/inversion-bend constraints (hard or harmonic, e.g.\n"
                       "       'DistanceConstraint', 'HarmonicDistanceConstraint') on atoms of a rigid group of an adsorbate or cation are not\n"
                       "       supported in minimization, numerical derivatives, spectra and phonon dispersion: the constraint derivatives\n"
                       "       are not mapped onto the center of mass and orientation of the rigid group.\n",sys);
        exit(1);
      }
    }
  }

  // the CBMC growth ('GenerateTrialOrientationsMCScheme') keeps the fixed bond lengths (FIXED_BOND), but samples fixed bend angles,
  // torsions, improper torsions and inversion bends (FIXED_BEND, FIXED_DIHEDRAL, ...) as if they were free: molecules that are
  // created or (re)grown by CBMC do not satisfy these constraints (and RATTLE in the hybrid MC/MD moves and MD then fails)
  {
    int r,k,l,sys,grown;

    for(i=0;i<NumberOfComponents;i++)
    {
      if(!((Components[i].NumberOfConstraintBends>0)||(Components[i].NumberOfConstraintTorsions>0)||
           (Components[i].NumberOfConstraintImproperTorsions>0)||(Components[i].NumberOfConstraintInversionBends>0))) continue;

      // molecules created at the start (also the fractional molecules of CFCMC and CFC-RXMC)
      grown=FALSE;
      for(sys=0;sys<NumberOfSystems;sys++)
        if((Components[i].CreateNumberOfMolecules&&(Components[i].CreateNumberOfMolecules[sys]>0))||
           Components[i].CFMoleculePresent[sys]||Components[i].RXMCMoleculesPresent[sys]) grown=TRUE;

      // the moves that grow the molecule with CBMC (insertion, regrowth, identity change, Widom), when the Monte Carlo moves
      // are run (Monte Carlo, and the Monte Carlo initialization cycles of molecular dynamics and minimization)
      if(MonteCarloMovesAreRun())
      {
        if(ComponentIsInsertedAndDeleted(i)||
           (Components[i].FractionOfReinsertionMove>0.0)||(Components[i].FractionOfReinsertionInPlaceMove>0.0)||
           (Components[i].FractionOfReinsertionInPlaneMove>0.0)||(Components[i].FractionOfPartialReinsertionMove>0.0)||
           (Components[i].FractionOfWidomMove>0.0)||(Components[i].FractionOfGibbsWidomMove>0.0)||
           (Components[i].FractionOfGibbsChangeMove>0.0)||(Components[i].FractionOfCFGibbsChangeMove>0.0)||
           (Components[i].FractionOfCBCFGibbsChangeMove>0.0)||(Components[i].FractionOfGibbsIdentityChangeMove>0.0))
          grown=TRUE;
        for(k=0;k<NumberOfComponents;k++)
          if(Components[k].FractionOfGibbsIdentityChangeMove>0.0)
            for(l=0;l<Components[k].NumberOfGibbsIdentityChanges;l++)
              if(Components[k].GibbsIdentityChanges[l]==i) grown=TRUE;
      }
      // molecular dynamics in the MuVT, MuPT and MuPTPR ensembles runs the swap move during the integration as well
      if((SimulationType==MOLECULAR_DYNAMICS)&&(Components[i].FractionOfSwapMove>0.0))
        for(sys=0;sys<NumberOfSystems;sys++)
          if((InitEnsemble[sys]==MuVT)||(InitEnsemble[sys]==MuPT)||(InitEnsemble[sys]==MuPTPR)||
             (RunEnsemble[sys]==MuVT)||(RunEnsemble[sys]==MuPT)||(RunEnsemble[sys]==MuPTPR)) grown=TRUE;
      if(MonteCarloMovesAreRun()&&(ProbabilityCFCRXMCLambdaChangeMove>0.0))
        for(r=0;r<NumberOfReactions;r++)
          if((ReactantsStoichiometry[r][i]>0)||(ProductsStoichiometry[r][i]>0)) grown=TRUE;

      if(grown)
      {
        fprintf(stderr,"ERROR: component '%s' has fixed bends/torsions/improper torsions/inversion bends (FIXED_BEND, FIXED_DIHEDRAL,\n"
                       "       FIXED_IMPROPER_DIHEDRAL, FIXED_INVERSION_BEND): this is not supported for molecules that are created or grown\n"
                       "       by CBMC ('CreateNumberOfMolecules', fractional molecules, swap/CFCMC/CB-CFCMC, reinsertion, partial reinsertion,\n"
                       "       identity change, Widom, Gibbs transfer/identity change, reaction moves): the CBMC growth does not keep\n"
                       "       these constraints (fixed bonds are kept). Read the molecules from a restart file and use translation,\n"
                       "       rotation, hybrid MC/MD or molecular dynamics only.\n",Components[i].Name);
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

  // the alchemical and Widom-osmostat moves switch lambda in 'LambdaStepsAlchemicalTransformationMove' steps (Lambda[i]=i/n,
  // 'InitializeLambda'): n has to be positive (n=0 gives 0/0, a negative n a negative allocation size)
  if((SimulationType==MONTE_CARLO)&&(NumberAlchemicalReactions>0)&&
     ((ProbabilityAlchemicalTransformationMove>0.0)||(ProbabilityWidomOsmostatCalculationMove>0.0))&&(AlchReacLambda<=0))
  {
    fprintf(stderr,"ERROR: the alchemical and Widom-osmostat moves need a positive number of lambda steps\n"
                   "       ('LambdaStepsAlchemicalTransformationMove', now %d).\n",AlchReacLambda);
    exit(1);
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

    // the transient molecules take the polarizabilities, bond dipoles and anisotropic displacements of the solvent at every
    // stage of the transformation: only the charges, masses and VDW parameters are interpolated between solvent and ions
    if(ComputePolarization)
    {
      fprintf(stderr,"ERROR: the alchemical transformation and Widom-osmostat moves can not be combined with polarization\n"
                     "       ('ComputePolarization'): the polarizabilities are not interpolated between the solvent and the ions.\n");
      exit(1);
    }
    if(Components[SolventIndex].NumberOfBondDipoles>0)
    {
      fprintf(stderr,"ERROR: the alchemical transformation and Widom-osmostat moves do not support bond dipoles in the solvent\n"
                     "       component '%s': the bond dipoles are not interpolated between the solvent and the ions.\n",
                     Components[SolventIndex].Name);
      exit(1);
    }
    for(j=0;j<Components[SolventIndex].NumberOfAtoms;j++)
      if(PseudoAtoms[Components[SolventIndex].Type[j]].AnisotropicCorrection)
      {
        fprintf(stderr,"ERROR: the alchemical transformation and Widom-osmostat moves do not support anisotropic pseudo atoms in the\n"
                       "       solvent component '%s': the anisotropic displacement is not interpolated between the solvent and the ions.\n",
                       Components[SolventIndex].Name);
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

    // the solvent and salt molecules are picked at random among all molecules of the component and deleted at full strength:
    // a fractional molecule (CFCMC, CB/CFCMC, CFC-RXMC) of these components could be picked
    {
      int sys,c,n;

      for(sys=0;sys<NumberOfSystems;sys++)
      {
        for(n=-1;n<2*NumberAlchemicalReactions;n++)
        {
          c=(n<0)?SolventIndex:SaltIndex[n/2][n%2];
          if(Components[c].CFMoleculePresent[sys]||Components[c].RXMCMoleculesPresent[sys])
          {
            fprintf(stderr,"ERROR: the alchemical transformation and Widom-osmostat moves can not be combined with fractional molecules\n"
                           "       (CFCMC, CB/CFCMC, CFC-RXMC) of the solvent or salt component '%s' (system %d).\n",Components[c].Name,sys);
            exit(1);
          }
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
       ((Dimension==3)&&((double)CutOffVDW*2 > NumberOfReplicaCells[k].z*(double)BoxProperties[k].cz)))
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
          fprintf(FilePtr,"WARNING: REPLICAUNITCELLS %s %s %s CHANGED TO %s %s %s (THE NUMBER OF COPIES OF THE SIMULATION BOX IS AT LEAST 1, AND 1 ALONG C IN 2D)\n",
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
