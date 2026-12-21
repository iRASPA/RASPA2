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
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <float.h>
#include "cbmc.h"
#include "constants.h"
#include "simulation.h"
#include "utils.h"
#include "molecule.h"
#include "potentials.h"
#include "internal_energy.h"
#include "internal_force.h"
#include "inter_energy.h"
#include "inter_force.h"
#include "framework_energy.h"
#include "framework_force.h"
#include "framework.h"
#include "ewald.h"
#include "utils.h"
#include "mc_moves.h"

int BiasingMethod;

static REAL RosenbluthNew;             // the new Rosenbluth weight (grow)
static REAL RosenbluthOld;             // the old Rosenbluth weight (retrace)
static REAL *RosenbluthTorsion;
static REAL RosenBluthFactorFirstBead;

// Modified by Ambroise switch static to non-static
//-------------------------------------------------------------------
int CurrentBead;       // the current bead (new beads are grown from this one)
int CurrentGroup;      // the current group

int NumberOfPreviousBeads;  // the number of previous beads

int PreviousBead;           // the first previous bead
int PreviousGroup;          // the previous group

int NumberOfBeadsToBePlaced;              // the numer of beads to be placed
int *BeadsToBePlaced;

int NumberOfBeadsAlreadyPlaced;              // the number of beads already placed
int *BeadsAlreadyPlaced; // a list of atom-ids

int NumberOfBranches;                                      // the number of branches
int *NumberOfBranchAtoms;              // the number of atoms per branch
int **BranchAtoms; // a list of atom-ids per branch
//-------------------------------------------------------------------
VECTOR FirstBeadPosition;
VECTOR **NewPosition;
VECTOR *OldPosition;
VECTOR *StoredPosition;
VECTOR **NewVelocity;
VECTOR **NewForce;
VECTOR **TrialPositions;
REAL *CFVDWScaling;
REAL **CFVDWScalingRXMC;
REAL *CFChargeScaling;
REAL **CFChargeScalingRXMC;

int OVERLAP;
int OverlapInTotalEnergy;          // an overlap was found in a full energy calculation (no early return there)
static REAL *BoltzmannFactors;
static int *Overlap;

int NumberOfTrialPositions;
int NumberOfTrialPositionsForTheFirstBead;
int NumberOfTrialMovesPerOpenBead;
int NumberOfTrialPositionsTorsion;

int MaxNumberOfTrialPositions;
int NumberOfTrialPositionsReinsertion;
int NumberOfTrialPositionsPartialReinsertion;
int NumberOfTrialPositionsIdentityChange;
int NumberOfTrialPositionsGibbs;
int NumberOfTrialPositionsSwap;
int NumberOfTrialPositionsWidom;

int MaxNumberOfTrialPositionsForTheFirstBead;
int NumberOfTrialPositionsForTheFirstBeadReinsertion;
int NumberOfTrialPositionsForTheFirstBeadPartialReinsertion;
int NumberOfTrialPositionsForTheFirstBeadIdentityChange;
int NumberOfTrialPositionsForTheFirstBeadGibbs;
int NumberOfTrialPositionsForTheFirstBeadSwap;
int NumberOfTrialPositionsForTheFirstBeadWidom;

REAL TargetAccRatioSmallMCScheme;
REAL EnergyOverlapCriteria;
REAL MinimumRosenbluthFactor;

int MaxNumberOfBeads;
int MaxNumberOfBonds;
int MaxNumberOfBondDipoles;
int MaxNumberOfBends;
int MaxNumberOfBendBends;
int MaxNumberOfInversionBends;
int MaxNumberOfUreyBradleys;
int MaxNumberOfTorsions;
int MaxNumberOfImproperTorsions;
int MaxNumberOfOutOfPlanes;
int MaxNumberOfBondBonds;
int MaxNumberOfBondBends;
int MaxNumberOfBondTorsions;
int MaxNumberOfBendTorsions;
int MaxNumberOfIntraVDW;
int MaxNumberOfIntraChargeCharge;
int MaxNumberOfIntraChargeBondDipole;
int MaxNumberOfIntraBondDipoleBondDipole;

int MaxNumberOfPermanentDipoles;

static int NumberOfBonds;            // the number of bonds around the current-bead
static int *Bonds;                   // a list of bond-ids

static int NumberOfBondDipoles;      // the number of bond-dipoles
static int *BondDipoles;             // a list of bond-dipole-ids

static int NumberOfBends;            // the number of bonds around the current-bead
static int *Bends;                   // a list of bend-ids

static int NumberOfBendBends;        // the number of bonds around the current-bead
static int *BendBends;               // a list of bend-ids

static int NumberOfUreyBradleys;     // the number of Uray-Bradleys around the current-bead
static int *UreyBradleys;            // a list of Urey-Bradley-ids

static int NumberOfInversionBends;   // the number of inversion-bends around the current-bead
static int *InversionBends;          // a list of inversion-bend-ids

static int NumberOfTorsions;         // the number of torsions around the current-bead
static int *Torsions;                // a list of torsion-ids

static int NumberOfImproperTorsions; // the number of torsions around the current-bead
static int *ImproperTorsions;        // a list of torsion-ids

static int NumberOfBondBonds;        // the number of torsions around the current-bead
static int *BondBonds;               // a list of torsion-ids

static int NumberOfBondBends;        // the number of torsions around the current-bead
static int *BondBends;               // a list of torsion-ids

static int NumberOfBondTorsions;     // the number of torsions around the current-bead
static int *BondTorsions;            // a list of torsion-ids

static int NumberOfBendTorsions;     // the number of torsions around the current-bead
static int *BendTorsions;            // a list of torsion-ids

static int NumberOfIntraVDW;         // the number of intra-vdws around the current-bead
static int *VDW;                     // a list of VDW-ids

static int NumberOfIntraChargeCharge;  // the number of intra-ChargeCharge around the current-bead
static int *IntraChargeCharge;         // a list if intra-ChargeCharge ids

static int NumberOfIntraChargeBondDipole;  // the number of intra-Charge-Bondipoles around the current-bead
static int *IntraChargeBondDipole;         // a list if intra-Charge-BondDipoles ids

static int NumberOfIntraBondDipoleBondDipole;  // the number of intra-BondDipoles around the current-bead
static int *IntraBondDipoleBondDipole;         // a list if intra-BondDipoles ids

// grow energies
REAL *UBondNew;
REAL *UBendNew;
REAL *UBendBendNew;
REAL *UUreyBradleyNew;
REAL *UInversionBendNew;
REAL *UTorsionNew;
REAL *UImproperTorsionNew;
REAL *UBondBondNew;
REAL *UBondBendNew;
REAL *UBondTorsionNew;
REAL *UBendTorsionNew;
REAL *UIntraVDWNew;
REAL *UIntraChargeChargeNew;
REAL *UIntraChargeBondDipoleNew;
REAL *UIntraBondDipoleBondDipoleNew;

REAL *UAdsorbateVDWNew;
REAL *UCationVDWNew;
REAL *UHostVDWNew;
REAL *UAdsorbateChargeChargeNew;
REAL *UCationChargeChargeNew;
REAL *UHostChargeChargeNew;
REAL *UAdsorbateChargeBondDipoleNew;
REAL *UCationChargeBondDipoleNew;
REAL *UHostChargeBondDipoleNew;
REAL *UAdsorbateChargePermanentDipoleNew;
REAL *UCationChargePermanentDipoleNew;
REAL *UHostChargePermanentDipoleNew;
REAL *UAdsorbateBondDipoleBondDipoleNew;
REAL *UCationBondDipoleBondDipoleNew;
REAL *UHostBondDipoleBondDipoleNew;
REAL *UAdsorbateBondDipolePermanentDipoleNew;
REAL *UCationBondDipolePermanentDipoleNew;
REAL *UHostBondDipolePermanentDipoleNew;
REAL *UAdsorbatePermanentDipolePermanentDipoleNew;
REAL *UCationPermanentDipolePermanentDipoleNew;
REAL *UHostPermanentDipolePermanentDipoleNew;

// retrace energies
REAL *UBondOld;
REAL *UBendOld;
REAL *UBendBendOld;
REAL *UUreyBradleyOld;
REAL *UInversionBendOld;
REAL *UTorsionOld;
REAL *UImproperTorsionOld;
REAL *UBondBondOld;
REAL *UBondBendOld;
REAL *UBondTorsionOld;
REAL *UBendTorsionOld;
REAL *UIntraVDWOld;
REAL *UIntraChargeChargeOld;
REAL *UIntraChargeBondDipoleOld;
REAL *UIntraBondDipoleBondDipoleOld;

REAL *UAdsorbateVDWOld;
REAL *UCationVDWOld;
REAL *UHostVDWOld;
REAL *UAdsorbateChargeChargeOld;
REAL *UCationChargeChargeOld;
REAL *UHostChargeChargeOld;
REAL *UAdsorbateChargeBondDipoleOld;
REAL *UCationChargeBondDipoleOld;
REAL *UHostChargeBondDipoleOld;
REAL *UAdsorbateChargePermanentDipoleOld;
REAL *UCationChargePermanentDipoleOld;
REAL *UHostChargePermanentDipoleOld;
REAL *UAdsorbateBondDipoleBondDipoleOld;
REAL *UCationBondDipoleBondDipoleOld;
REAL *UHostBondDipoleBondDipoleOld;
REAL *UAdsorbateBondDipolePermanentDipoleOld;
REAL *UCationBondDipolePermanentDipoleOld;
REAL *UHostBondDipolePermanentDipoleOld;
REAL *UAdsorbatePermanentDipolePermanentDipoleOld;
REAL *UCationPermanentDipolePermanentDipoleOld;
REAL *UHostPermanentDipolePermanentDipoleOld;

// trial energies
REAL *UBondTrial;
REAL *UBendTrial;
REAL *UBendBendTrial;
REAL *UUreyBradleyTrial;
REAL *UInversionBendTrial;
REAL *UTorsionTrial;
REAL *UImproperTorsionTrial;
REAL *UBondBondTrial;
REAL *UBondBendTrial;
REAL *UBondTorsionTrial;
REAL *UBendTorsionTrial;
REAL *UIntraVDWTrial;
REAL *UIntraChargeChargeTrial;
REAL *UIntraChargeBondDipoleTrial;
REAL *UIntraBondDipoleBondDipoleTrial;

REAL *UHostVDWTrial;
REAL *UAdsorbateVDWTrial;
REAL *UCationVDWTrial;
REAL *UHostChargeChargeTrial;
REAL *UAdsorbateChargeChargeTrial;
REAL *UCationChargeChargeTrial;
REAL *UHostChargeBondDipoleTrial;
REAL *UAdsorbateChargeBondDipoleTrial;
REAL *UCationChargeBondDipoleTrial;
REAL *UHostChargePermanentDipoleTrial;
REAL *UAdsorbateChargePermanentDipoleTrial;
REAL *UCationChargePermanentDipoleTrial;
REAL *UHostBondDipoleBondDipoleTrial;
REAL *UAdsorbateBondDipoleBondDipoleTrial;
REAL *UCationBondDipoleBondDipoleTrial;
REAL *UHostBondDipolePermanentDipoleTrial;
REAL *UAdsorbateBondDipolePermanentDipoleTrial;
REAL *UCationBondDipolePermanentDipoleTrial;
REAL *UHostPermanentDipolePermanentDipoleTrial;
REAL *UAdsorbatePermanentDipolePermanentDipoleTrial;
REAL *UCationPermanentDipolePermanentDipoleTrial;

static REAL EnergyHostVDWFirstBead;
static REAL EnergyAdsorbateVDWFirstBead;
static REAL EnergyCationVDWFirstBead;
static REAL EnergyHostChargeChargeFirstBead;
static REAL EnergyAdsorbateChargeChargeFirstBead;
static REAL EnergyCationChargeChargeFirstBead;
static REAL EnergyHostChargeBondDipoleFirstBead;
static REAL EnergyAdsorbateChargeBondDipoleFirstBead;
static REAL EnergyCationChargeBondDipoleFirstBead;
static REAL EnergyHostBondDipoleBondDipoleFirstBead;
static REAL EnergyAdsorbateBondDipoleBondDipoleFirstBead;
static REAL EnergyCationBondDipoleBondDipoleFirstBead;

static REAL *ShiftedBoltzmannFactors;
static VECTOR *Trial;
static VECTOR *TrialAnisotropicPositionRetrace;

static REAL *EnergiesHostVDW;
static REAL *EnergiesAdsorbateVDW;
static REAL *EnergiesCationVDW;
static REAL *EnergiesHostChargeCharge;
static REAL *EnergiesAdsorbateChargeCharge;
static REAL *EnergiesCationChargeCharge;
static REAL *EnergiesHostChargeBondDipole;
static REAL *EnergiesAdsorbateChargeBondDipole;
static REAL *EnergiesCationChargeBondDipole;
static REAL *EnergiesHostChargePermanentDipole;
static REAL *EnergiesAdsorbateChargePermanentDipole;
static REAL *EnergiesCationChargePermanentDipole;
static REAL *EnergiesHostBondDipoleBondDipole;
static REAL *EnergiesAdsorbateBondDipoleBondDipole;
static REAL *EnergiesCationBondDipoleBondDipole;
static REAL *EnergiesHostBondDipolePermanentDipole;
static REAL *EnergiesAdsorbateBondDipolePermanentDipole;
static REAL *EnergiesCationBondDipolePermanentDipole;
static REAL *EnergiesHostPermanentDipolePermanentDipole;
static REAL *EnergiesAdsorbatePermanentDipolePermanentDipole;
static REAL *EnergiesCationPermanentDipolePermanentDipole;

static VECTOR* store;
static REAL* angle;
static VECTOR* perpen;
static VECTOR* cord;
static REAL* bond_length;

static REAL *enbend;
static REAL *eobend;
static REAL *enbendbend;
static REAL *eobendbend;
static REAL *enbond;
static REAL *eobond;
static REAL *enureybradley;
static REAL *eoureybradley;
static REAL *eninversionbend;
static REAL *eoinversionbend;
static REAL *enimpropertorsion;
static REAL *eoimpropertorsion;

static int *BoolToBePlaced;
static int *BoolAlreadyPlacedOrToBePlaced;
static int *beadn;
static int *PossibleCurrentBeads;
int **MoleculeTodoConnectivity;
static int **MoleculeConnectivity;

// Added by Ambroise de Izarra
//-----------------------------------------------------------------------------
// Switch from static to non static because used for alchemical transformation
static int HandleFirstBead(int Switch);

// Switch from static to non static because used for alchemical transformation
int GenerateTrialOrientationsSimpleSphere(int Old);
int GenerateTrialOrientationsMCScheme(int Old);

// Switch from static to non static because used for alchemical transformation
int Rosen(void);
int RosenOld(void);
//-----------------------------------------------------------------------------

static REAL ComputeSumRosenbluthWeight(REAL *BoltzmannFactors,int *Overlap,int NumberOfTrialPositions);
static REAL ComputeNormalizedRosenbluthWeight(REAL *BoltzmannFactors,int *Overlap,int NumberOfTrialPositions);
static int SelectTrialPosition(REAL *BoltzmannFactors,int *Overlap,int NumberOfTrialPositions);


/*********************************************************************************************************
 * Name       | CalculateAnisotropicTrialPositions                                                       *
 * ----------------------------------------------------------------------------------------------------- *
 * Function   | Calculate the anisotropic positions for the trial positions.                             *
 * Parameters | -                                                                                        *
 * Used in    | 'GrowMolecule' and 'RetraceMolecule'.                                                    *
 *********************************************************************************************************/

void CalculateAnisotropicTrialPositions(int TypeMolA,VECTOR *TrialPosition,VECTOR *TrialAnisotropicPosition)
{
  int k,A,B;
  int typeA;
  VECTOR vec,posA,posL,posR;
  VECTOR drAL,drAR;
  REAL ral,rar;
  REAL length,d;

  for(k=0;k<Components[TypeMolA].NumberOfAtoms;k++)
  {
    typeA=Components[TypeMolA].Type[k];
    posA=TrialPosition[k];

    if(PseudoAtoms[typeA].AnisotropicCorrection)
    {
      d=PseudoAtoms[typeA].AnisotropicDisplacement;
      switch(Components[TypeMolA].Connectivity[k])
      {
        case 0:
          break;
        case 1:
          A=Components[TypeMolA].ConnectivityList[k][0];
          posL=TrialPosition[A];
          vec.x=posA.x-posL.x;
          vec.y=posA.y-posL.y;
          vec.z=posA.z-posL.z;
          if(PseudoAtoms[typeA].AnisotropicType==ABSOLUTE)
          {
            length=sqrt(SQR(vec.x)+SQR(vec.y)+SQR(vec.z));
            vec.x/=length;
            vec.y/=length;
            vec.z/=length;
          }
          vec.x*=d;
          vec.y*=d;
          vec.z*=d;
          posA.x+=vec.x;
          posA.y+=vec.y;
          posA.z+=vec.z;
          break;
        case 2:
          switch(Components[TypeMolA].AnisotropicType)
          {
            case ANISOTROPIC_BISECTION:
              A=Components[TypeMolA].ConnectivityList[k][0];
              B=Components[TypeMolA].ConnectivityList[k][1];
              posL=TrialPosition[A];
              posR=TrialPosition[B];
              drAL.x=posA.x-posL.x;
              drAL.y=posA.y-posL.y;
              drAL.z=posA.z-posL.z;
              ral=sqrt(SQR(drAL.x)+SQR(drAL.y)+SQR(drAL.z));
              drAR.x=posA.x-posR.x;
              drAR.y=posA.y-posR.y;
              drAR.z=posA.z-posR.z;
              rar=sqrt(SQR(drAR.x)+SQR(drAR.y)+SQR(drAR.z));
              vec.x=(rar*drAL.x+ral*drAR.x)/(ral+rar);
              vec.y=(rar*drAL.y+ral*drAR.y)/(ral+rar);
              vec.z=(rar*drAL.z+ral*drAR.z)/(ral+rar);
              length=sqrt(SQR(vec.x)+SQR(vec.y)+SQR(vec.z));
              vec.x/=length;
              vec.y/=length;
              vec.z/=length;
              vec.x*=d;
              vec.y*=d;
              vec.z*=d;
              posA.x+=vec.x;
              posA.y+=vec.y;
              posA.z+=vec.z;
              break;
            default:
            case ANISOTROPIC_MID_POINT:
              A=Components[TypeMolA].ConnectivityList[k][0];
              B=Components[TypeMolA].ConnectivityList[k][1];
              posL=TrialPosition[A];
              posR=TrialPosition[B];
              vec.x=posA.x-0.5*(posL.x+posR.x);
              vec.y=posA.y-0.5*(posL.y+posR.y);
              vec.z=posA.z-0.5*(posL.z+posR.z);
              length=sqrt(SQR(vec.x)+SQR(vec.y)+SQR(vec.z));
              vec.x/=length;
              vec.y/=length;
              vec.z/=length;
              vec.x*=d;
              vec.y*=d;
              vec.z*=d;
              posA.x+=vec.x;
              posA.y+=vec.y;
              posA.z+=vec.z;
              break;
          }
          break;
        default:
          fprintf(stderr, "ERROR: undefined anisotropic atom with connecvity: %d, in routine 'CalculateAnisotropicTrialPositions' (cbmc.c)\n",
                 Components[TypeMolA].Connectivity[k]);
          exit(0);
          break;
      }
    }
    TrialAnisotropicPosition[k]=posA;
  }
}


/*********************************************************************************************************
 * Name       | CalculateAnisotropicTrialPositions                                                       *
 * ----------------------------------------------------------------------------------------------------- *
 * Function   | Calculate the sum of the Boltzmann factors                                               *
 * Parameters | -                                                                                        *
 * Used in    | 'GrowMolecule' and 'RetraceMolecule'.                                                    *
 *********************************************************************************************************/

REAL ComputeSumRosenbluthWeight(REAL *BoltzmannFactors,int *Overlap,int NumberOfTrialPositions)
{
  int i;
  REAL SumBoltzmannFactors;

  SumBoltzmannFactors=0.0;
  for(i=0;i<NumberOfTrialPositions;i++)
    if(!Overlap[i])
      SumBoltzmannFactors+=exp(BoltzmannFactors[i]);
  return SumBoltzmannFactors;

}

/*********************************************************************************************************
 * Name       | ComputeNormalizedRosenbluthWeight                                                        *
 * ----------------------------------------------------------------------------------------------------- *
 * Function   | Calculate the normalized Rosenbluth weight                                               *
 * Parameters | -                                                                                        *
 * Used in    | 'GenerateTrialOrientationsMCScheme', 'Rosen', 'RosenOld'                                 *
 *********************************************************************************************************/

REAL ComputeNormalizedRosenbluthWeight(REAL *BoltzmannFactors,int *Overlap,int NumberOfPositions)
{
  int i;
  REAL SumBoltzmannFactors;

  SumBoltzmannFactors=0.0;
  for(i=0;i<NumberOfPositions;i++)
    if(!Overlap[i])
      SumBoltzmannFactors+=exp(BoltzmannFactors[i]);
  return SumBoltzmannFactors/(REAL)NumberOfPositions;

}

/*********************************************************************************************************
 * Name       | SelectTrialPosition                                                                      *
 * ----------------------------------------------------------------------------------------------------- *
 * Function   | Selects a trial position with the proper weight                                          *
 * Parameters | -                                                                                        *
 * Used in    | 'HandleFirstBead', 'GenerateTrialOrientationsMCScheme', 'Rosen'                          *
 *********************************************************************************************************/

int SelectTrialPosition(REAL *BoltzmannFactors,int *Overlap,int NumberOfTrialPositions)
{
  int i;
  int selected;
  REAL SumShiftedBoltzmannFactors;
  REAL ws,cumw,largest_value;

  // energies are always bounded from below [-U_max, infinity>
  // find the lowest energy value, i.e. the largest value of (-Beta U)
  largest_value=-DBL_MAX;
  for(i=0;i<NumberOfTrialPositions;i++)
    if(!Overlap[i])
      if(BoltzmannFactors[i]>largest_value) largest_value=BoltzmannFactors[i];

  // standard trick: shift the Boltzmann factors down to avoid numerical problems
  // the largest value of 'ShiftedBoltzmannFactors' will be 1 (which corresponds to the lowest energy).
  SumShiftedBoltzmannFactors=0.0;
  for(i=0;i<NumberOfTrialPositions;i++)
  {
    if(!Overlap[i])
    {
      ShiftedBoltzmannFactors[i]=exp(BoltzmannFactors[i]-largest_value);
      SumShiftedBoltzmannFactors+=ShiftedBoltzmannFactors[i];
    }
    else
      ShiftedBoltzmannFactors[i]=0.0;
  }

  // select the Boltzmann factor
  selected=0;
  cumw=ShiftedBoltzmannFactors[0];
  ws=RandomNumber()*SumShiftedBoltzmannFactors;
  while(cumw<ws)
    cumw+=ShiftedBoltzmannFactors[++selected];

  return selected;
}

/****************************************************************************************************************
 * Name       | HandleFirstBead                                                                                 *
 * ------------------------------------------------------------------------------------------------------------ *
 * Function   | Implements the multiple-first-bead CBMC scheme of Esselink et al.                               *
 * Parameters | Switch can be CBMC_INSERTION, CBMC_PARTIAL_INSERTION, CBMC_DELETION or CBMC_RETRACE_REINSERTION *
 * Ref.       | K. Esselink, L.D.J.C. Loyens, and B. Smit, Phys. Rev. E., Vol. 51(2), 1560-1568, 1995           *
 * ------------------------------------------------------------------------------------------------------------ *
 *            | CBMC_INSERTION:                                                                                 *
 *            |    Generate 'NumberOfTrialPositionsForTheFirstBead' random positions,                           *
 *            |    one is chosen according to its Boltzmann weight;                                             *
 *            | CBMC_DELETION:                                                                                  *
 *            |    Generate 'NumberOfTrialPositionsForTheFirstBead-1' random positions;                         *
 *            |    the first position is (FirstBeadPosition);                                                   *
 *            | CBMC_PARTIAL_INSERTION:                                                                         *
 *            |    Calculating Boltzmann weight of the given first bead-position                                *
 *            | CBMC_RETRACE_REINSERTION:                                                                       *
 *            |    Use the 'NumberOfTrialPositionsForTheFirstBead' beads that were generated during growth,     *
 *            |    w_1(n) is the sum of the Boltzmann weights of the trial positions during growth. The w_1(o)  *
 *            |    is w_1(n) with the Boltzmann weight of the selected trial position replaced by               *
 *            |    exp(-Beta u_1(o))                                                                            *
 ****************************************************************************************************************/

int HandleFirstBead(int Switch)
{
  int i,type,start;
  int NumberOfFirstPositions;
  REAL EnergyHostVDW,EnergyAdsorbateVDW,EnergyCationVDW;
  REAL EnergyHostChargeCharge,EnergyAdsorbateChargeCharge,EnergyCationChargeCharge;
  REAL EnergyHostChargeBondDipole,EnergyAdsorbateChargeBondDipole,EnergyCationChargeBondDipole;
  POINT posA,s;
  static REAL StoredR;

  OVERLAP=TRUE;
  RosenBluthFactorFirstBead=0.0;

  // CBMC_INSERTION: new trial positions 'Trail[i]' for i=1,..,NumberOfTrialPositionsForTheFirstBead
  // CBMC_DELETION: new trial positions 'Trial[i]' for i=2,..,NumberOfTrialPositionsForTheFirstBead ('Trial[0]=FirstBeadPosition')
  // CBMC_PARTIAL_INSERTION: 'Trial[0]=FirstBeadPosition'
  // CBMC_RETRACE_REINSERTION: 'Trial[0]=FirstBeadPosition'

  if((Switch==CBMC_PARTIAL_INSERTION)||(Switch==CBMC_RETRACE_REINSERTION)) NumberOfFirstPositions=1;
  else NumberOfFirstPositions=NumberOfTrialPositionsForTheFirstBead;

  for(i=0;i<NumberOfFirstPositions;i++)
  {
    if((i!=0)||(Switch==CBMC_INSERTION))
    {
      FirstBeadPosition.x=FirstBeadPosition.y=FirstBeadPosition.z=0.0;

      // generate random fractional point between 0.0 and 1.0 and retry when it is not inside the specified range
      s.x=s.y=s.z=0.0;
      do
      {
        switch(Dimension)
        {
          case 3:
            s.z=RandomNumber();
          case 2:
            s.y=RandomNumber();
          case 1:
            s.x=RandomNumber();
            break;
        }

        // convert to a the Cartesian position in the simulation box
        FirstBeadPosition=ConvertFromABCtoXYZ(s);
      } while(!ValidCartesianPoint(CurrentComponent,FirstBeadPosition));
    }
    
    Trial[i]=FirstBeadPosition;

    posA=Trial[i];
    start=Components[CurrentComponent].StartingBead;
    type=Components[CurrentComponent].Type[start];

    EnergyHostVDW=EnergyAdsorbateVDW=EnergyCationVDW=0.0;
    EnergyHostChargeCharge=EnergyAdsorbateChargeCharge=EnergyCationChargeCharge=0.0;
    EnergyHostChargeBondDipole=EnergyAdsorbateChargeBondDipole=EnergyCationChargeBondDipole=0.0;

    // calculate energies
    EnergyHostVDW=CalculateFrameworkVDWEnergyAtPosition(posA,type,CFVDWScaling[start]);
    CalculateFrameworkChargeEnergyAtPosition(posA,type,&EnergyHostChargeCharge,&EnergyHostChargeBondDipole,CFChargeScaling[start]);

    // compute VDW energy with adsorbates if no omit of adsorbate-adsorbate (current molecule is an adsorbate)
    // or no omit of adsorbate-cation (current molecule is a cation)
    if(Components[CurrentComponent].ExtraFrameworkMolecule?(!OmitAdsorbateCationVDWInteractions):(!OmitAdsorbateAdsorbateVDWInteractions))
      EnergyAdsorbateVDW=CalculateInterVDWEnergyAdsorbateAtPosition(posA,type,CurrentAdsorbateMolecule,CFVDWScaling[start]);
     
    // compute Coulomb energy with adsorbates if no omit of adsorbate-adsorbate or the current molecule is a cation
    if(Components[CurrentComponent].ExtraFrameworkMolecule?(!OmitAdsorbateCationCoulombInteractions):(!OmitAdsorbateAdsorbateCoulombInteractions))
      CalculateInterChargeEnergyAdsorbateAtPosition(posA,type,&EnergyAdsorbateChargeCharge,&EnergyAdsorbateChargeBondDipole,CurrentAdsorbateMolecule,CFChargeScaling[start] * PseudoAtoms[type].Charge1);

    // compute VDW energy with cations if no omit of cation-cation or the current molecule is an adsorbate
    if(Components[CurrentComponent].ExtraFrameworkMolecule?(!OmitCationCationVDWInteractions):(!OmitAdsorbateCationVDWInteractions))
      EnergyCationVDW=CalculateInterVDWEnergyCationAtPosition(posA,type,CurrentCationMolecule,CFVDWScaling[start]);

    // compute Coulomb energy with cations if no omit of cation-cation or the current molecule is an adsorbate
    if(Components[CurrentComponent].ExtraFrameworkMolecule?(!OmitCationCationCoulombInteractions):(!OmitAdsorbateCationCoulombInteractions))
      CalculateInterChargeEnergyCationAtPosition(posA,type,&EnergyCationChargeCharge,&EnergyCationChargeBondDipole,CurrentCationMolecule,CFChargeScaling[start] * PseudoAtoms[type].Charge1);

    if((EnergyHostVDW>=EnergyOverlapCriteria)||(EnergyHostChargeCharge>=EnergyOverlapCriteria)||
       (EnergyAdsorbateVDW>=EnergyOverlapCriteria)||(EnergyAdsorbateChargeCharge>=EnergyOverlapCriteria)||
       (EnergyCationVDW>=EnergyOverlapCriteria)||(EnergyCationChargeCharge>=EnergyOverlapCriteria))
    {
      // set overlap of trial positionm 'i' to TRUE
      Overlap[i]=TRUE;

      // set OVERLAP such that it will be true when ALL trial position have overlap
      OVERLAP=OVERLAP&TRUE;
    }
    else
    {
      // set overlap of trial positionm 'i' to FALSE
      Overlap[i]=FALSE;

      // set OVERLAP such that it will be false when ONE trial position has no overlap
      OVERLAP=OVERLAP&FALSE;

      EnergiesHostVDW[i]=EnergyHostVDW;
      EnergiesAdsorbateVDW[i]=EnergyAdsorbateVDW;
      EnergiesCationVDW[i]=EnergyCationVDW;

      EnergiesHostChargeCharge[i]=EnergyHostChargeCharge;
      EnergiesAdsorbateChargeCharge[i]=EnergyAdsorbateChargeCharge;
      EnergiesCationChargeCharge[i]=EnergyCationChargeCharge;

      EnergiesHostChargeBondDipole[i]=EnergyHostChargeBondDipole;
      EnergiesAdsorbateChargeBondDipole[i]=EnergyAdsorbateChargeBondDipole;
      EnergiesCationChargeBondDipole[i]=EnergyCationChargeBondDipole;

      EnergiesHostBondDipoleBondDipole[i]=0.0;
      EnergiesAdsorbateBondDipoleBondDipole[i]=0.0;
      EnergiesCationBondDipoleBondDipole[i]=0.0;

      // set the Boltzmann factor for trial position 'i'
      if(BiasingMethod==LJ_BIASING)
        BoltzmannFactors[i]=-Beta[CurrentSystem]*(EnergyHostVDW+EnergyAdsorbateVDW+EnergyCationVDW);
      else
      {
        BoltzmannFactors[i]=-Beta[CurrentSystem]*(EnergyHostVDW+EnergyCationVDW+EnergyAdsorbateVDW+
                       EnergyHostChargeCharge+EnergyAdsorbateChargeCharge+EnergyCationChargeCharge+
                       EnergyHostChargeBondDipole+EnergyAdsorbateChargeBondDipole+EnergyCationChargeBondDipole);
      }
    }
  }

  // return when all trial-positions overlap
  if (OVERLAP) return 0;

  // when retracing (or when the position of the first bead is given) the first trial-position is the one that is used;
  // its energies are not available when it overlaps
  if((Switch!=CBMC_INSERTION)&&Overlap[0])
  {
    OVERLAP=TRUE;
    return 0;
  }

  // compute w_1=sum_m_i exp(-Beta u_1(m_i) i=1...f  Eq. 9 from Esselink et al.
  RosenBluthFactorFirstBead=ComputeSumRosenbluthWeight(BoltzmannFactors,Overlap,NumberOfFirstPositions);
  if(Switch==CBMC_INSERTION)
  {
    // select the trial position with the appropriate probability
    i=SelectTrialPosition(BoltzmannFactors,Overlap,NumberOfFirstPositions);

    // r=w_1(n)-exp(-beta U_1[h_n]) Eq.16 from Esselink et al.
    StoredR=RosenBluthFactorFirstBead-exp(BoltzmannFactors[i]);
  }
  else if(Switch==CBMC_RETRACE_REINSERTION)
  {
    // for retrace the first trial position is always "chosen"
    i=0;

    // w_1(o)=exp(-beta u_1(0)+r  Eq. 18 from Esselink et al.
    RosenBluthFactorFirstBead+=StoredR;
  }
  else
    i=0;

  // update positions and energies
  FirstBeadPosition=Trial[i];

  EnergyHostVDWFirstBead=EnergiesHostVDW[i];
  EnergyAdsorbateVDWFirstBead=EnergiesAdsorbateVDW[i];
  
  EnergyCationVDWFirstBead=EnergiesCationVDW[i];

  EnergyHostChargeChargeFirstBead=EnergiesHostChargeCharge[i];
  EnergyAdsorbateChargeChargeFirstBead=EnergiesAdsorbateChargeCharge[i];
  EnergyCationChargeChargeFirstBead=EnergiesCationChargeCharge[i];

  EnergyHostChargeBondDipoleFirstBead=EnergiesHostChargeBondDipole[i];
  EnergyAdsorbateChargeBondDipoleFirstBead=EnergiesAdsorbateChargeBondDipole[i];
  EnergyCationChargeBondDipoleFirstBead=EnergiesCationChargeBondDipole[i];

  EnergyHostBondDipoleBondDipoleFirstBead=0.0;
  EnergyAdsorbateBondDipoleBondDipoleFirstBead=0.0;
  EnergyCationBondDipoleBondDipoleFirstBead=0.0;

  // normalize the Rosenbluth factor
  if (Switch!=CBMC_PARTIAL_INSERTION) RosenBluthFactorFirstBead/=(REAL)NumberOfTrialPositionsForTheFirstBead;

  // check if the Rosenbluth factor is reasonable; only for a new configuration
  if ((Switch==CBMC_INSERTION)&&(RosenBluthFactorFirstBead<MinimumRosenbluthFactor)) OVERLAP=TRUE;

  return 0;
}

int GetBondNumber(int A, int B)
{
  int i;

  for(i=0;i<Components[CurrentComponent].NumberOfBonds;i++)
    if(((Components[CurrentComponent].Bonds[i].A==A)&&(Components[CurrentComponent].Bonds[i].B==B))||
       ((Components[CurrentComponent].Bonds[i].B==A)&&(Components[CurrentComponent].Bonds[i].A==B)))
       return i;

  return -1;
}

REAL GetReferenceBondLength(int A,int B)
{
  int i;
  REAL *parms;

  for(i=0;i<Components[CurrentComponent].NumberOfBonds;i++)
    if(((Components[CurrentComponent].Bonds[i].A==A)&&(Components[CurrentComponent].Bonds[i].B==B))||
       ((Components[CurrentComponent].Bonds[i].B==A)&&(Components[CurrentComponent].Bonds[i].A==B)))
         break;

   if(i>=Components[CurrentComponent].NumberOfBonds) return 1.5;

  parms=Components[CurrentComponent].BondArguments[i];
  switch(Components[CurrentComponent].BondType[i])
  {
    case HARMONIC_BOND:
      // 0.5*p0*SQR(r-p1);
      // ===============================================
      // p_0/k_B [K/A^2]   force constant
      // p_1     [A]       reference bond distance
      return parms[1];
    case CORE_SHELL_SPRING:
      // 0.5*p0*SQR(r);
      // ===============================================
      // p_0/k_B [K/A^2]   force constant
      // the equilibrium distance is zero: use the root-mean-square length of the sampled (Maxwell) distribution
      return sqrt(3.0/(Beta[CurrentSystem]*parms[0]));
    case MORSE_BOND:
      // p_0*[(1.0-{exp(-p_1*(r-p_2))})^2-1.0]
      // ===============================================
      // p_0/k_B [K]       force constant
      // p_1     [A^-1]    parameter
      // p_2     [A]       reference bond distance
      return parms[2];
    case LJ_12_6_BOND:
      // A/r_ij^12-B/r_ij^6
      // ===============================================
      // p_0/k_B [K A^12]
      // p_1/k_B [K A^6]
    case LENNARD_JONES_BOND:
      // 4*p_0*((p_1/r)^12-(p_1/r)^6)
      // ===============================================
      // p_0/k_B [K]
      // p_1     [A]
    case RESTRAINED_HARMONIC_BOND:
      // 0.5*p_0*(r-p_1)^2                   |r-p_1|<=p_2
      // 0.5*p_0*p_2^2+p_0*p_2*(|r-p_1|-p_2) |r-p_1|>p_2
      // ===============================================
      // p_0/k_B [K/A^2]
      // p_1     [A]
      // p_2     [A]
      return 1.5;
    case QUARTIC_BOND:
      // (1/2)*p_0*(r-p_1)^2+(1/3)*p_2*(r-p_1)^3+(1/4)*p_3*(r-p_1)^4
      // ===========================================================
      // p_0/k_B [K/A^2]
      // p_1     [A]
      // p_2/k_B [K/A^3]
      // p_3/k_B [K/A^4]
      return parms[1];
    case CFF_QUARTIC_BOND:
      // p_0*(r-p_1)^2+p_2*(r-p_1)^3+p_3*(r-p_1)^4
      // ===============================================
      // p_0/k_B [K/A^2]
      // p_1     [A]
      // p_2/k_B [K/A^3]
      // p_3/k_B [K/A^4]
      return parms[1];
    case BUCKINGHAM_BOND:
      // p_0*exp(-p_1 r)-p_2/r^6
      // ===============================================
      // p_0/k_B [K]
      // p_1     [A^-1]
      // p_2     [K A^6]
      return 1.5;
    case MM3_BOND:
      // p_0*(r-p_1)^2*(1.0-2.55*(r-p_1)+(7.0/12.0)*2.55^2*(r-p_1)^2)
      // =================================================================
      // p_0     [mdyne/A molecule]
      // p_1     [A]
      return parms[1];
    case RIGID_BOND:
    case FIXED_BOND:
      return parms[0];
    default:
      fprintf(stderr, "Unkown bond-length\n");
      return 1.5;
  }
}


/****************************************************************************************************************
 * Name       | Interactions                                                                                    *
 * ------------------------------------------------------------------------------------------------------------ *
 * Function   | Calculates all the interactions that need to be considered when placing the 'ToBePlaced'-beads  *
 * Parameters | -                                                                                               *
 ****************************************************************************************************************/

void Interactions(void)
{
  int i,j,k;
  int A,B,C,D;
  int index;

  // initialize 'BoolToBePlaced' and 'BoolAlreadyPlacedOrToBePlaced' arrays to FALSE
  for(i=0;i<Components[CurrentComponent].NumberOfAtoms;i++)
  {
    BoolToBePlaced[i]=FALSE;
    BoolAlreadyPlacedOrToBePlaced[i]=FALSE;
  }

  // set 'BoolAlreadyPlacedOrToBePlaced'-indices to TRUE if in 'BeadsAlreadyPlaced'-array
  for(i=0;i<NumberOfBeadsAlreadyPlaced;i++)
    BoolAlreadyPlacedOrToBePlaced[BeadsAlreadyPlaced[i]]=TRUE;

  // set 'BoolAlreadyPlacedOrToBePlaced'-indices to TRUE if in 'BeadsToBePlaced'-array
  // set 'BoolToBePlaced'-indices to TRUE if in 'BeadsToBePlaced'-array
  for(i=0;i<NumberOfBeadsToBePlaced;i++)
  {
    BoolToBePlaced[BeadsToBePlaced[i]]=TRUE;
    BoolAlreadyPlacedOrToBePlaced[BeadsToBePlaced[i]]=TRUE;
  }

  // find all bonds from CurrentBead to a bead-to-place
  // skipping the ones which belong to a rigid-structure
  NumberOfBonds=0;
  for(i=0;i<NumberOfBeadsToBePlaced;i++)
  {
    A=MIN2(BeadsToBePlaced[i],CurrentBead);
    B=MAX2(BeadsToBePlaced[i],CurrentBead);
    for(j=0;j<Components[CurrentComponent].NumberOfBonds;j++)
      if(((A==(Components[CurrentComponent].Bonds[j].A))&&
          (B==(Components[CurrentComponent].Bonds[j].B)))||
         ((A==(Components[CurrentComponent].Bonds[j].B))&&
          (B==(Components[CurrentComponent].Bonds[j].A))))
         {
           if(Components[CurrentComponent].BondType[j]!=RIGID_BOND)
             Bonds[NumberOfBonds++]=j;
         }
  }

  NumberOfBondDipoles=0;
  for(i=0;i<NumberOfBeadsToBePlaced;i++)
  {
    A=MIN2(BeadsToBePlaced[i],CurrentBead);
    B=MAX2(BeadsToBePlaced[i],CurrentBead);
    for(k=0;k<Components[CurrentComponent].NumberOfBondDipoles;k++)
      if(((A==(Components[CurrentComponent].BondDipoles[k].A))&&
          (B==(Components[CurrentComponent].BondDipoles[k].B)))||
         ((A==(Components[CurrentComponent].BondDipoles[k].B))&&
          (B==(Components[CurrentComponent].BondDipoles[k].A))))
             BondDipoles[NumberOfBondDipoles++]=k;
  }
  for(i=0;i<NumberOfBeadsToBePlaced;i++)
  {
    A=BeadsToBePlaced[i];
    for(j=i+1;j<NumberOfBeadsToBePlaced;j++)
    {
      B=BeadsToBePlaced[j];
      for(k=0;k<Components[CurrentComponent].NumberOfBondDipoles;k++)
        if(((A==(Components[CurrentComponent].BondDipoles[k].A))&&
            (B==(Components[CurrentComponent].BondDipoles[k].B)))||
           ((A==(Components[CurrentComponent].BondDipoles[k].B))&&
            (B==(Components[CurrentComponent].BondDipoles[k].A))))
               BondDipoles[NumberOfBondDipoles++]=k;
    }
  }

  // add bend if all 3 involved atoms are already-placed or going to be placed, and at least on of the 3 atoms has to be placed
  // (the MM3 in-plane bend also depends on the fourth atom 'D': all 4 atoms are needed, the same as for the inversion bends)
  NumberOfBends=0;
  for(j=0;j<Components[CurrentComponent].NumberOfBends;j++)
  {
    if(Components[CurrentComponent].BendType[j]==MM3_IN_PLANE_BEND)
    {
      if(BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].Bends[j].A]&&
         BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].Bends[j].B]&&
         BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].Bends[j].C]&&
         BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].Bends[j].D]&&
        (BoolToBePlaced[Components[CurrentComponent].Bends[j].A]||
         BoolToBePlaced[Components[CurrentComponent].Bends[j].B]||
         BoolToBePlaced[Components[CurrentComponent].Bends[j].C]||
         BoolToBePlaced[Components[CurrentComponent].Bends[j].D]))
        Bends[NumberOfBends++]=j;
    }
    else if(BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].Bends[j].A]&&
       BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].Bends[j].B]&&
       BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].Bends[j].C]&&
      (BoolToBePlaced[Components[CurrentComponent].Bends[j].A]||
       BoolToBePlaced[Components[CurrentComponent].Bends[j].B]||
       BoolToBePlaced[Components[CurrentComponent].Bends[j].C]))
      Bends[NumberOfBends++]=j;
  }

  NumberOfBendBends=0;
  for(j=0;j<Components[CurrentComponent].NumberOfBendBends;j++)
  {
    if(BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].BendBends[j].A]&&
       BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].BendBends[j].B]&&
       BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].BendBends[j].C]&&
       BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].BendBends[j].D]&&
      (BoolToBePlaced[Components[CurrentComponent].BendBends[j].A]||
       BoolToBePlaced[Components[CurrentComponent].BendBends[j].B]||
       BoolToBePlaced[Components[CurrentComponent].BendBends[j].C]||
       BoolToBePlaced[Components[CurrentComponent].BendBends[j].D]))
      BendBends[NumberOfBendBends++]=j;
  }

  NumberOfUreyBradleys=0;
  for(j=0;j<Components[CurrentComponent].NumberOfUreyBradleys;j++)
  {
    if(BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].UreyBradleys[j].A]&&
       BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].UreyBradleys[j].B]&&
       BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].UreyBradleys[j].C]&&
      (BoolToBePlaced[Components[CurrentComponent].UreyBradleys[j].A]||
       BoolToBePlaced[Components[CurrentComponent].UreyBradleys[j].B]||
       BoolToBePlaced[Components[CurrentComponent].UreyBradleys[j].C]))
      UreyBradleys[NumberOfUreyBradleys++]=j;
  }

  NumberOfInversionBends=0;
  for(j=0;j<Components[CurrentComponent].NumberOfInversionBends;j++)
  {
    if(BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].InversionBends[j].A]&&
       BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].InversionBends[j].B]&&
       BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].InversionBends[j].C]&&
       BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].InversionBends[j].D]&&
      (BoolToBePlaced[Components[CurrentComponent].InversionBends[j].A]||
       BoolToBePlaced[Components[CurrentComponent].InversionBends[j].B]||
       BoolToBePlaced[Components[CurrentComponent].InversionBends[j].C]||
       BoolToBePlaced[Components[CurrentComponent].InversionBends[j].D]))
      InversionBends[NumberOfInversionBends++]=j;
  }

  NumberOfTorsions=0;
  for(j=0;j<Components[CurrentComponent].NumberOfTorsions;j++)
  {
    if(BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].Torsions[j].A]&&
       BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].Torsions[j].B]&&
       BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].Torsions[j].C]&&
       BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].Torsions[j].D]&&
      (BoolToBePlaced[Components[CurrentComponent].Torsions[j].A]||
       BoolToBePlaced[Components[CurrentComponent].Torsions[j].B]||
       BoolToBePlaced[Components[CurrentComponent].Torsions[j].C]||
       BoolToBePlaced[Components[CurrentComponent].Torsions[j].D]))
      Torsions[NumberOfTorsions++]=j;
  }

  NumberOfImproperTorsions=0;
  for(j=0;j<Components[CurrentComponent].NumberOfImproperTorsions;j++)
  {
    if(BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].ImproperTorsions[j].A]&&
       BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].ImproperTorsions[j].B]&&
       BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].ImproperTorsions[j].C]&&
       BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].ImproperTorsions[j].D]&&
      (BoolToBePlaced[Components[CurrentComponent].ImproperTorsions[j].A]||
       BoolToBePlaced[Components[CurrentComponent].ImproperTorsions[j].B]||
       BoolToBePlaced[Components[CurrentComponent].ImproperTorsions[j].C]||
       BoolToBePlaced[Components[CurrentComponent].ImproperTorsions[j].D]))
      ImproperTorsions[NumberOfImproperTorsions++]=j;
  }

  NumberOfBondBonds=0;
  for(j=0;j<Components[CurrentComponent].NumberOfBondBonds;j++)
  {
    if(BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].BondBonds[j].A]&&
       BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].BondBonds[j].B]&&
       BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].BondBonds[j].C]&&
      (BoolToBePlaced[Components[CurrentComponent].BondBonds[j].A]||
       BoolToBePlaced[Components[CurrentComponent].BondBonds[j].B]||
       BoolToBePlaced[Components[CurrentComponent].BondBonds[j].C]))
      BondBonds[NumberOfBondBonds++]=j;
  }

  NumberOfBondBends=0;
  for(j=0;j<Components[CurrentComponent].NumberOfBondBends;j++)
  {
    if(BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].BondBends[j].A]&&
       BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].BondBends[j].B]&&
       BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].BondBends[j].C]&&
      (BoolToBePlaced[Components[CurrentComponent].BondBends[j].A]||
       BoolToBePlaced[Components[CurrentComponent].BondBends[j].B]||
       BoolToBePlaced[Components[CurrentComponent].BondBends[j].C]))
      BondBends[NumberOfBondBends++]=j;
  }

  NumberOfBondTorsions=0;
  for(j=0;j<Components[CurrentComponent].NumberOfBondTorsions;j++)
  {
    if(BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].BondTorsions[j].A]&&
       BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].BondTorsions[j].B]&&
       BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].BondTorsions[j].C]&&
       BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].BondTorsions[j].D]&&
      (BoolToBePlaced[Components[CurrentComponent].BondTorsions[j].A]||
       BoolToBePlaced[Components[CurrentComponent].BondTorsions[j].B]||
       BoolToBePlaced[Components[CurrentComponent].BondTorsions[j].C]||
       BoolToBePlaced[Components[CurrentComponent].BondTorsions[j].D]))
      BondTorsions[NumberOfBondTorsions++]=j;
  }


  NumberOfBendTorsions=0;
  for(j=0;j<Components[CurrentComponent].NumberOfBendTorsions;j++)
  {
    if(BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].BendTorsions[j].A]&&
       BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].BendTorsions[j].B]&&
       BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].BendTorsions[j].C]&&
       BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].BendTorsions[j].D]&&
      (BoolToBePlaced[Components[CurrentComponent].BendTorsions[j].A]||
       BoolToBePlaced[Components[CurrentComponent].BendTorsions[j].B]||
       BoolToBePlaced[Components[CurrentComponent].BendTorsions[j].C]||
       BoolToBePlaced[Components[CurrentComponent].BendTorsions[j].D]))
      BendTorsions[NumberOfBendTorsions++]=j;
  }

  NumberOfIntraVDW=0;
  for(j=0;j<Components[CurrentComponent].NumberOfIntraVDW;j++)
  {
    if (BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].IntraVDW[j].A]&&
        BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].IntraVDW[j].B]&&
       (BoolToBePlaced[Components[CurrentComponent].IntraVDW[j].A]||
        BoolToBePlaced[Components[CurrentComponent].IntraVDW[j].B]))
      VDW[NumberOfIntraVDW++]=j;
  }

  NumberOfIntraChargeCharge=0;
  for(j=0;j<Components[CurrentComponent].NumberOfIntraChargeCharge;j++)
  {
    if (BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].IntraChargeCharge[j].A]&&
        BoolAlreadyPlacedOrToBePlaced[Components[CurrentComponent].IntraChargeCharge[j].B]&&
       (BoolToBePlaced[Components[CurrentComponent].IntraChargeCharge[j].A]||
        BoolToBePlaced[Components[CurrentComponent].IntraChargeCharge[j].B]))
      IntraChargeCharge[NumberOfIntraChargeCharge++]=j;
  }

  NumberOfIntraChargeBondDipole=0;
  for(j=0;j<Components[CurrentComponent].NumberOfIntraChargeBondDipole;j++)
  {
    A=Components[CurrentComponent].IntraChargeBondDipole[j].A;
    index=Components[CurrentComponent].IntraChargeBondDipole[j].B;
    B=Components[CurrentComponent].BondDipoles[index].A;
    C=Components[CurrentComponent].BondDipoles[index].B;

    if (BoolAlreadyPlacedOrToBePlaced[A]&&BoolAlreadyPlacedOrToBePlaced[B]&&BoolAlreadyPlacedOrToBePlaced[C]&&
       (BoolToBePlaced[A]||BoolToBePlaced[B]||BoolToBePlaced[C]))
      IntraChargeBondDipole[NumberOfIntraChargeBondDipole++]=j;
  }

  NumberOfIntraBondDipoleBondDipole=0;
  for(j=0;j<Components[CurrentComponent].NumberOfIntraBondDipoleBondDipole;j++)
  {
    index=Components[CurrentComponent].IntraBondDipoleBondDipole[j].A;
    A=Components[CurrentComponent].BondDipoles[index].A;
    B=Components[CurrentComponent].BondDipoles[index].B;
    index=Components[CurrentComponent].IntraBondDipoleBondDipole[j].B;
    C=Components[CurrentComponent].BondDipoles[index].A;
    D=Components[CurrentComponent].BondDipoles[index].B;

    if (BoolAlreadyPlacedOrToBePlaced[A]&&BoolAlreadyPlacedOrToBePlaced[B]&&BoolAlreadyPlacedOrToBePlaced[C]&&BoolAlreadyPlacedOrToBePlaced[D]&&
       (BoolToBePlaced[A]||BoolToBePlaced[B]||BoolToBePlaced[C]||BoolToBePlaced[D]))
      IntraBondDipoleBondDipole[NumberOfIntraBondDipoleBondDipole++]=j;
  }
}

// Added by Ambroise de Izarra;
//-------------------------------------------------------------------
int Itrial;
//-------------------------------------------------------------------

int ComputeExternalEnergies(void)
{
	
  int i,j,A,B,type,typeA,typeB;
  REAL rr,r;
  REAL EnergiesIntra,EnergiesIntraChargeCharge,EnergiesIntraChargeBondDipole,EnergiesIntraBondDipoleBondDipole;
  REAL EnergyHostVDW,EnergyAdsorbateVDW,EnergyCationVDW;
  REAL EnergyHostChargeCharge,EnergyAdsorbateChargeCharge,EnergyCationChargeCharge;
  REAL EnergyHostChargeBondDipole,EnergyAdsorbateChargeBondDipole,EnergyCationChargeBondDipole;
  REAL EnergyHostBondDipoleBondDipole,EnergyAdsorbateBondDipoleBondDipole,EnergyCationBondDipoleBondDipole;
  REAL EnergiesHostVDW,EnergiesAdsorbateVDW,EnergiesCationVDW;
  REAL EnergiesHostChargeCharge,EnergiesAdsorbateChargeCharge,EnergiesCationChargeCharge;
  REAL EnergiesHostChargeBondDipole,EnergiesAdsorbateChargeBondDipole,EnergiesCationChargeBondDipole;
  REAL EnergiesHostBondDipoleBondDipole,EnergiesAdsorbateBondDipoleBondDipole,EnergiesCationBondDipoleBondDipole;
  REAL DipoleMagnitudeA,DipoleMagnitudeB,cosA,cosB,cosAB;
  REAL Bt1,Bt2,temp,ChargeA,ChargeB;
  REAL scaling,Magnitude;
  int index,A1,A2,B1,B2;
  VECTOR posA1,posA2,posB1,posB2,dipoleA,dipoleB,dr;

  int TRIAL_OVERLAP;
  POINT posA,posB,posAVDW;

  TRIAL_OVERLAP=FALSE;
  OVERLAP=TRUE;

  for(Itrial=0;Itrial<NumberOfTrialPositions;Itrial++)
  {
    EnergiesCationVDW=0.0;
    EnergiesAdsorbateVDW=0.0;
    EnergiesHostVDW=0.0;

    EnergiesHostChargeCharge=0.0;
    EnergiesAdsorbateChargeCharge=0.0;
    EnergiesCationChargeCharge=0.0;

    EnergiesHostChargeBondDipole=0.0;
    EnergiesAdsorbateChargeBondDipole=0.0;
    EnergiesCationChargeBondDipole=0.0;

    EnergiesHostBondDipoleBondDipole=0.0;
    EnergiesAdsorbateBondDipoleBondDipole=0.0;
    EnergiesCationBondDipoleBondDipole=0.0;
  
    for(j=0;j<NumberOfBeadsToBePlaced;j++)
    {
      TRIAL_OVERLAP=FALSE;
      if (BeadsToBePlaced[j]<Components[CurrentComponent].NumberOfAtoms)
      {
			
        posAVDW=posA=TrialPositions[Itrial][BeadsToBePlaced[j]];
        type=Components[CurrentComponent].Type[BeadsToBePlaced[j]];

        EnergyHostVDW=EnergyHostChargeCharge=EnergyHostChargeBondDipole=EnergyHostBondDipoleBondDipole=0.0;
        EnergyAdsorbateVDW=EnergyAdsorbateChargeCharge=EnergyAdsorbateChargeBondDipole=EnergyAdsorbateBondDipoleBondDipole=0.0;
        EnergyCationVDW=EnergyCationChargeCharge=EnergyCationChargeBondDipole=EnergyCationBondDipoleBondDipole=0.0;

        // Calculate External energy
        EnergyHostVDW=CalculateFrameworkVDWEnergyAtPosition(posAVDW,type,CFVDWScaling[BeadsToBePlaced[j]]);
        if(EnergyHostVDW>=EnergyOverlapCriteria)
        {
          TRIAL_OVERLAP=TRUE;
          break;
        }
        CalculateFrameworkChargeEnergyAtPosition(posA,type,&EnergyHostChargeCharge,&EnergyHostChargeBondDipole,CFChargeScaling[BeadsToBePlaced[j]]);
        if(EnergyHostChargeCharge>=EnergyOverlapCriteria)
        {
          TRIAL_OVERLAP=TRUE;
          break;
        }

        EnergiesHostVDW+=EnergyHostVDW;
        EnergiesHostChargeCharge+=EnergyHostChargeCharge;
        EnergiesHostChargeBondDipole+=EnergyHostChargeBondDipole;
        EnergiesHostBondDipoleBondDipole+=EnergyHostBondDipoleBondDipole;

        // compute VDW energy with adsorbates if no omit of adsorbate-adsorbate (current molecule is an adsorbate)
        // or no omit of adsorbate-cation (current molecule is a cation)
        if(Components[CurrentComponent].ExtraFrameworkMolecule?(!OmitAdsorbateCationVDWInteractions):(!OmitAdsorbateAdsorbateVDWInteractions))
          EnergyAdsorbateVDW=CalculateInterVDWEnergyAdsorbateAtPosition(posAVDW,type,CurrentAdsorbateMolecule,CFVDWScaling[BeadsToBePlaced[j]]);

        // compute Coulomb energy with adsorbates if no omit of adsorbate-adsorbate or the current molecule is a cation
        if(Components[CurrentComponent].ExtraFrameworkMolecule?(!OmitAdsorbateCationCoulombInteractions):(!OmitAdsorbateAdsorbateCoulombInteractions))
          CalculateInterChargeEnergyAdsorbateAtPosition(posA,type,&EnergyAdsorbateChargeCharge,&EnergyAdsorbateChargeBondDipole,CurrentAdsorbateMolecule,CFChargeScaling[BeadsToBePlaced[j]] * PseudoAtoms[type].Charge1);

        // compute VDW energy with cations if no omit of cation-cation or the current molecule is an adsorbate
        if(Components[CurrentComponent].ExtraFrameworkMolecule?(!OmitCationCationVDWInteractions):(!OmitAdsorbateCationVDWInteractions))
          EnergyCationVDW=CalculateInterVDWEnergyCationAtPosition(posAVDW,type,CurrentCationMolecule,CFVDWScaling[BeadsToBePlaced[j]]);

        // compute Coulomb energy with cations if no omit of cation-cation or the current molecule is an adsorbate
        if(Components[CurrentComponent].ExtraFrameworkMolecule?(!OmitCationCationCoulombInteractions):(!OmitAdsorbateCationCoulombInteractions))
          CalculateInterChargeEnergyCationAtPosition(posA,type,&EnergyCationChargeCharge,&EnergyCationChargeBondDipole,CurrentCationMolecule,CFChargeScaling[BeadsToBePlaced[j]] * PseudoAtoms[type].Charge1);

        // an overlap with an adsorbate or a cation (the same criteria as for the first bead in 'HandleFirstBead')
        if((EnergyAdsorbateVDW>=EnergyOverlapCriteria)||(EnergyAdsorbateChargeCharge>=EnergyOverlapCriteria)||
           (EnergyCationVDW>=EnergyOverlapCriteria)||(EnergyCationChargeCharge>=EnergyOverlapCriteria))
        {
          TRIAL_OVERLAP=TRUE;
          break;
        }

        EnergiesAdsorbateVDW+=EnergyAdsorbateVDW;
        EnergiesAdsorbateChargeCharge+=EnergyAdsorbateChargeCharge;
        EnergiesAdsorbateChargeBondDipole+=EnergyAdsorbateChargeBondDipole;
        EnergiesAdsorbateBondDipoleBondDipole+=EnergyAdsorbateBondDipoleBondDipole;
        EnergiesCationVDW+=EnergyCationVDW;
        EnergiesCationChargeCharge+=EnergyCationChargeCharge;
        EnergiesCationChargeBondDipole+=EnergyCationChargeBondDipole;
        EnergiesCationBondDipoleBondDipole+=EnergyCationBondDipoleBondDipole;
      }
    }
    for(j=0;j<NumberOfBondDipoles;j++)
    {
      A=Components[CurrentComponent].BondDipoles[BondDipoles[j]].A;
      posA=TrialPositions[Itrial][A];
      B=Components[CurrentComponent].BondDipoles[BondDipoles[j]].B;
      posB=TrialPositions[Itrial][B];
      Magnitude=0.5*(CFChargeScaling[A]+CFChargeScaling[B])*Components[CurrentComponent].BondDipoleMagnitude[BondDipoles[j]];

      EnergyAdsorbateChargeBondDipole=EnergyAdsorbateBondDipoleBondDipole=0.0;
      EnergyCationChargeBondDipole=EnergyCationBondDipoleBondDipole=0.0;

      CalculateFrameworkBondDipoleEnergyAtPosition(posA,posB,Magnitude,&EnergyHostChargeBondDipole,&EnergyHostBondDipoleBondDipole);
      if(EnergyHostChargeBondDipole>=EnergyOverlapCriteria||EnergyHostBondDipoleBondDipole>=EnergyOverlapCriteria)
      {
         TRIAL_OVERLAP=TRUE;
         break;
      }
      EnergiesHostChargeBondDipole+=EnergyHostChargeBondDipole;
      EnergiesHostBondDipoleBondDipole+=EnergyHostBondDipoleBondDipole;

      // compute Coulomb energy with adsorbates if no omit of adsorbate-adsorbate or the current molecule is a cation
      if(Components[CurrentComponent].ExtraFrameworkMolecule?(!OmitAdsorbateCationCoulombInteractions):(!OmitAdsorbateAdsorbateCoulombInteractions))
        CalculateInterBondDipoleEnergyAdsorbateAtPosition(posA,posB,Magnitude,&EnergyAdsorbateChargeBondDipole,&EnergyAdsorbateBondDipoleBondDipole,CurrentAdsorbateMolecule);
      if(EnergyAdsorbateChargeBondDipole>=EnergyOverlapCriteria||EnergyAdsorbateBondDipoleBondDipole>=EnergyOverlapCriteria)
      {
         TRIAL_OVERLAP=TRUE;
         break;
      }
      EnergiesAdsorbateChargeBondDipole+=EnergyAdsorbateChargeBondDipole;
      EnergiesAdsorbateBondDipoleBondDipole+=EnergyAdsorbateBondDipoleBondDipole;

      // compute Coulomb energy with cations if no omit of cation-cation or the current molecule is an adsorbate
      if(Components[CurrentComponent].ExtraFrameworkMolecule?(!OmitCationCationCoulombInteractions):(!OmitAdsorbateCationCoulombInteractions))
        CalculateInterBondDipoleEnergyCationAtPosition(posA,posB,Magnitude,&EnergyCationChargeBondDipole,&EnergyCationBondDipoleBondDipole,CurrentCationMolecule);
      if(EnergyCationChargeBondDipole>=EnergyOverlapCriteria||EnergyCationBondDipoleBondDipole>=EnergyOverlapCriteria)
      {
         TRIAL_OVERLAP=TRUE;
         break;
      }
      EnergiesCationChargeBondDipole+=EnergyCationChargeBondDipole;
      EnergiesCationBondDipoleBondDipole+=EnergyCationBondDipoleBondDipole;
    }

    EnergiesIntra=0.0;
    EnergiesIntraChargeCharge=0.0;
    EnergiesIntraChargeBondDipole=0.0;
    EnergiesIntraBondDipoleBondDipole=0.0;

    if(TRIAL_OVERLAP==FALSE)
    {
      for(i=0;i<NumberOfIntraVDW;i++)
      {
        A=Components[CurrentComponent].IntraVDW[VDW[i]].A;
        B=Components[CurrentComponent].IntraVDW[VDW[i]].B;
        scaling=Components[CurrentComponent].IntraVDWScaling[VDW[i]];
        rr=SQR(TrialPositions[Itrial][A].x-TrialPositions[Itrial][B].x)+
           SQR(TrialPositions[Itrial][A].y-TrialPositions[Itrial][B].y)+
           SQR(TrialPositions[Itrial][A].z-TrialPositions[Itrial][B].z);
        if(rr<CutOffVDWSquared)
        {
          typeA=Components[CurrentComponent].Type[A];
          typeB=Components[CurrentComponent].Type[B];
          EnergiesIntra+=scaling*PotentialValue(typeA,typeB,rr,1.0);
        }
      }

      if(ChargeMethod!=NONE)
      {
        for(i=0;i<NumberOfIntraChargeCharge;i++)
        {
          A=Components[CurrentComponent].IntraChargeCharge[IntraChargeCharge[i]].A;
          B=Components[CurrentComponent].IntraChargeCharge[IntraChargeCharge[i]].B;
          scaling=Components[CurrentComponent].IntraChargeChargeScaling[IntraChargeCharge[i]];
          r=sqrt(SQR(TrialPositions[Itrial][A].x-TrialPositions[Itrial][B].x)+
                 SQR(TrialPositions[Itrial][A].y-TrialPositions[Itrial][B].y)+
                 SQR(TrialPositions[Itrial][A].z-TrialPositions[Itrial][B].z));
          typeA=Components[CurrentComponent].Type[A];
          typeB=Components[CurrentComponent].Type[B];
          ChargeA=Components[CurrentComponent].Charge[A];
          ChargeB=Components[CurrentComponent].Charge[B];
          switch(ChargeMethod)
          {
            case NONE:
              break;
            case SHIFTED_COULOMB:
              EnergiesIntraChargeCharge+=scaling*COULOMBIC_CONVERSION_FACTOR*ChargeA*ChargeB/r;
              break;
            case TRUNCATED_COULOMB:
            case EWALD:
            default:
              EnergiesIntraChargeCharge+=scaling*COULOMBIC_CONVERSION_FACTOR*ChargeA*ChargeB/r;
              break;
          }
        }

        for(i=0;i<NumberOfIntraChargeBondDipole;i++)
        {
          index=IntraChargeBondDipole[i];

          A=Components[CurrentComponent].IntraChargeBondDipole[index].A;
          typeA=Components[CurrentComponent].Type[A];
          ChargeA=Components[CurrentComponent].Charge[A];
          posA=TrialPositions[Itrial][A];

          B=Components[CurrentComponent].IntraChargeBondDipole[index].B;
          DipoleMagnitudeB=Components[CurrentComponent].BondDipoleMagnitude[B];
          B1=Components[CurrentComponent].BondDipoles[B].A;
          B2=Components[CurrentComponent].BondDipoles[B].B;
          posB1=TrialPositions[Itrial][B1];
          posB2=TrialPositions[Itrial][B2];

          dipoleB.x=posB2.x-posB1.x;
          dipoleB.y=posB2.y-posB1.y;
          dipoleB.z=posB2.z-posB1.z;
          posB.x=posB1.x+0.5*dipoleB.x;
          posB.y=posB1.y+0.5*dipoleB.y;
          posB.z=posB1.z+0.5*dipoleB.z;
          temp=DipoleMagnitudeB/sqrt(SQR(dipoleB.x)+SQR(dipoleB.y)+SQR(dipoleB.z));
          dipoleB.x*=temp; dipoleB.y*=temp; dipoleB.z*=temp;

          dr.x=posB.x-posA.x;
          dr.y=posB.y-posA.y;
          dr.z=posB.z-posA.z;
          rr=SQR(dr.x)+SQR(dr.y)+SQR(dr.z);
          r=sqrt(rr);

          Bt1=1.0/(r*rr);
          cosB=dipoleB.x*dr.x+dipoleB.y*dr.y+dipoleB.z*dr.z;
          EnergiesIntraChargeBondDipole-=COULOMBIC_CONVERSION_FACTOR*(Bt1*ChargeA*cosB);
        }

        for(i=0;i<NumberOfIntraBondDipoleBondDipole;i++)
        {
          index=IntraBondDipoleBondDipole[i];

          A=Components[CurrentComponent].IntraBondDipoleBondDipole[index].A;
          DipoleMagnitudeA=Components[CurrentComponent].BondDipoleMagnitude[A];
          A1=Components[CurrentComponent].BondDipoles[A].A;
          A2=Components[CurrentComponent].BondDipoles[A].B;
          posA1=TrialPositions[Itrial][A1];
          posA2=TrialPositions[Itrial][A2];

          dipoleA.x=posA2.x-posA1.x;
          dipoleA.y=posA2.y-posA1.y;
          dipoleA.z=posA2.z-posA1.z;
          posA.x=posA1.x+0.5*dipoleA.x;
          posA.y=posA1.y+0.5*dipoleA.y;
          posA.z=posA1.z+0.5*dipoleA.z;
          temp=DipoleMagnitudeA/sqrt(SQR(dipoleA.x)+SQR(dipoleA.y)+SQR(dipoleA.z));
          dipoleA.x*=temp; dipoleA.y*=temp; dipoleA.z*=temp;

          B=Components[CurrentComponent].IntraBondDipoleBondDipole[index].B;
          DipoleMagnitudeB=Components[CurrentComponent].BondDipoleMagnitude[B];
          B1=Components[CurrentComponent].BondDipoles[B].A;
          B2=Components[CurrentComponent].BondDipoles[B].B;
          posB1=TrialPositions[Itrial][B1];
          posB2=TrialPositions[Itrial][B2];

          dipoleB.x=posB2.x-posB1.x;
          dipoleB.y=posB2.y-posB1.y;
          dipoleB.z=posB2.z-posB1.z;
          posB.x=posB1.x+0.5*dipoleB.x;
          posB.y=posB1.y+0.5*dipoleB.y;
          posB.z=posB1.z+0.5*dipoleB.z;
          temp=DipoleMagnitudeB/sqrt(SQR(dipoleB.x)+SQR(dipoleB.y)+SQR(dipoleB.z));
          dipoleB.x*=temp; dipoleB.y*=temp; dipoleB.z*=temp;

          dr.x=posA.x-posB.x;
          dr.y=posA.y-posB.y;
          dr.z=posA.z-posB.z;
          rr=SQR(dr.x)+SQR(dr.y)+SQR(dr.z);
          r=sqrt(rr);

          Bt1=1.0/(r*rr);
          Bt2=3.0/(r*rr*rr);

          cosAB=dipoleA.x*dipoleB.x+dipoleA.y*dipoleB.y+dipoleA.z*dipoleB.z;
          cosA=dipoleA.x*dr.x+dipoleA.y*dr.y+dipoleA.z*dr.z;
          cosB=dipoleB.x*dr.x+dipoleB.y*dr.y+dipoleB.z*dr.z;
          EnergiesIntraBondDipoleBondDipole+=COULOMBIC_CONVERSION_FACTOR*(Bt1*cosAB-Bt2*cosA*cosB);
        }

      }

      UHostVDWTrial[Itrial]=EnergiesHostVDW;
      UAdsorbateVDWTrial[Itrial]=EnergiesAdsorbateVDW;
      UCationVDWTrial[Itrial]=EnergiesCationVDW;

      UHostChargeChargeTrial[Itrial]=EnergiesHostChargeCharge;
      UAdsorbateChargeChargeTrial[Itrial]=EnergiesAdsorbateChargeCharge;
      UCationChargeChargeTrial[Itrial]=EnergiesCationChargeCharge;

      UHostChargeBondDipoleTrial[Itrial]=EnergiesHostChargeBondDipole;
      UAdsorbateChargeBondDipoleTrial[Itrial]=EnergiesAdsorbateChargeBondDipole;
      UCationChargeBondDipoleTrial[Itrial]=EnergiesCationChargeBondDipole;

      UHostBondDipoleBondDipoleTrial[Itrial]=EnergiesHostBondDipoleBondDipole;
      UAdsorbateBondDipoleBondDipoleTrial[Itrial]=EnergiesAdsorbateBondDipoleBondDipole;
      UCationBondDipoleBondDipoleTrial[Itrial]=EnergiesCationBondDipoleBondDipole;

      UIntraVDWTrial[Itrial]=EnergiesIntra;
      UIntraChargeChargeTrial[Itrial]=EnergiesIntraChargeCharge;
      UIntraChargeBondDipoleTrial[Itrial]=EnergiesIntraChargeBondDipole;
      UIntraBondDipoleBondDipoleTrial[Itrial]=EnergiesIntraBondDipoleBondDipole;

      if(BiasingMethod==LJ_BIASING)
      {
         // the biasing is done using only the VDW energies
         BoltzmannFactors[Itrial]=-Beta[CurrentSystem]*(EnergiesHostVDW+EnergiesAdsorbateVDW+EnergiesCationVDW+EnergiesIntra);
      }
      else
      {
         // the biasing is done using all external energies
         BoltzmannFactors[Itrial]=-Beta[CurrentSystem]*
                         (EnergiesHostVDW+EnergiesCationVDW+EnergiesAdsorbateVDW+
                          EnergiesHostChargeCharge+EnergiesHostChargeBondDipole+EnergiesHostBondDipoleBondDipole+
                          EnergiesAdsorbateChargeCharge+EnergiesAdsorbateChargeBondDipole+EnergiesAdsorbateBondDipoleBondDipole+
                          EnergiesCationChargeCharge+EnergiesCationChargeBondDipole+EnergiesCationBondDipoleBondDipole+
                          EnergiesIntra+EnergiesIntraChargeCharge+EnergiesIntraChargeBondDipole+EnergiesIntraBondDipoleBondDipole);
      }

      Overlap[Itrial]=FALSE;
      OVERLAP=FALSE;
    }
    else
    {
      BoltzmannFactors[Itrial]=0.0;
      Overlap[Itrial]=TRUE;
    }
  }

  return 0;
}

// the group of the current bead is a rigid unit with other atoms: growing from the first bead places the whole unit
// (a rigid group of a single atom has no other atoms to place, and is grown like a flexible atom)
static int CurrentGroupIsRigidUnit(void)
{
  return (Components[CurrentComponent].Groups[CurrentGroup].Rigid)&&
         (Components[CurrentComponent].Groups[CurrentGroup].NumberOfGroupAtoms>1);
}

int GenerateTrialOrientationsSimpleSphere(int Old)
{
  int j,iu;
  int A,B;
  VECTOR dr,vec;
  int atom_nr;

  for(iu=0;iu<NumberOfTrialPositions;iu++)
  {
    UBondTrial[iu]=0.0;
    UUreyBradleyTrial[iu]=0.0;
    UBendTrial[iu]=0.0;
    UBendBendTrial[iu]=0.0;
    UInversionBendTrial[iu]=0.0;
    UTorsionTrial[iu]=0.0;
    UImproperTorsionTrial[iu]=0.0;
    UBondBondTrial[iu]=0.0;
    UBondBendTrial[iu]=0.0;
    UBondTorsionTrial[iu]=0.0;
    UBendTorsionTrial[iu]=0.0;
  }

  if(Old)
  {
    // retracing: use the old bond-lengths
    for(j=0;j<NumberOfBonds;j++)
    {
      A=Components[CurrentComponent].Bonds[Bonds[j]].A;
      B=Components[CurrentComponent].Bonds[Bonds[j]].B;
      dr.x=TrialPositions[0][A].x-TrialPositions[0][B].x;
      dr.y=TrialPositions[0][A].y-TrialPositions[0][B].y;
      dr.z=TrialPositions[0][A].z-TrialPositions[0][B].z;
      bond_length[j]=sqrt(SQR(dr.x)+SQR(dr.y)+SQR(dr.z));
    }

    if(CurrentGroupIsRigidUnit())
    {
      for(j=0;j<Components[CurrentComponent].Groups[CurrentGroup].NumberOfGroupAtoms;j++)
      {
        atom_nr=Components[CurrentComponent].Groups[CurrentGroup].Atoms[j];
        TrialPositions[0][atom_nr]=OldPosition[atom_nr];
      }
    }
  }
  else
  {
    // growing: generate new bond-lengths
    for(j=0;j<NumberOfBonds;j++)
      bond_length[j]=GenerateBondlength(Bonds[j]);
  }

  

  for(iu=0;iu<NumberOfTrialPositions;iu++)
  {
    if(!(Old&&iu==0))    // generate 'k' new trial positions for the second bead except for the first trial position (iu=0) when retracing
    {
      vec=RandomNumberOnUnitSphere();

      if(CurrentGroupIsRigidUnit())
      {
        // case 1: a rigid part of the molecule has to be grown after the first bead.
        //         As a bias random orientations of the rigid part are generated
        for(j=0;j<Components[CurrentComponent].Groups[CurrentGroup].NumberOfGroupAtoms;j++)
        {
          atom_nr=Components[CurrentComponent].Groups[CurrentGroup].Atoms[j];
          cord[j].x=Components[CurrentComponent].Positions[atom_nr].x-Components[CurrentComponent].Positions[CurrentBead].x;
          cord[j].y=Components[CurrentComponent].Positions[atom_nr].y-Components[CurrentComponent].Positions[CurrentBead].y;
          cord[j].z=Components[CurrentComponent].Positions[atom_nr].z-Components[CurrentComponent].Positions[CurrentBead].z;          
        }

        RandomArrayRotationMatrix(cord,Components[CurrentComponent].Groups[CurrentGroup].NumberOfGroupAtoms);

        for(j=0;j<Components[CurrentComponent].Groups[CurrentGroup].NumberOfGroupAtoms;j++)
        {
          atom_nr=Components[CurrentComponent].Groups[CurrentGroup].Atoms[j];
          TrialPositions[iu][atom_nr].x=TrialPositions[0][CurrentBead].x+cord[j].x;
          TrialPositions[iu][atom_nr].y=TrialPositions[0][CurrentBead].y+cord[j].y;
          TrialPositions[iu][atom_nr].z=TrialPositions[0][CurrentBead].z+cord[j].z;
        }  
      }
      else
      {
        // case 2: a flexible part of the molecule has to be grown after the first bead.
        //         As a bias random orientations of the second bead are generated on a sphere
        //         (the bead is 'BeadsToBePlaced[0]', set in 'SetGrowingStatus', to which 'Bonds[0]' refers;
        //          'BranchAtoms[0][0]' is ordered by group and can be a different atom)
        TrialPositions[iu][BeadsToBePlaced[0]].x=TrialPositions[0][CurrentBead].x+vec.x*bond_length[0];
        TrialPositions[iu][BeadsToBePlaced[0]].y=TrialPositions[0][CurrentBead].y+vec.y*bond_length[0];
        TrialPositions[iu][BeadsToBePlaced[0]].z=TrialPositions[0][CurrentBead].z+vec.z*bond_length[0];
      }
    }
  }

  // compute the bond-stretching energies for non-rigid units,
  // (for rigid-units this energy is zero)
  if(!CurrentGroupIsRigidUnit())
  {
    for(iu=0;iu<NumberOfTrialPositions;iu++)
      UBondTrial[iu]=CalculateBondEnergy(Bonds[0],iu);
  }
  return 0;
}

// a unit vector perpendicular to 'a' and 'b' ('Perpendicular' divides by zero when 'a' is zero or parallel to 'b'):
// in that case any unit vector perpendicular to 'b' is returned
static VECTOR SafePerpendicular(VECTOR a,VECTOR b)
{
  VECTOR c,e;
  REAL aa,bb,cc;

  aa=SQR(a.x)+SQR(a.y)+SQR(a.z);
  bb=SQR(b.x)+SQR(b.y)+SQR(b.z);
  c.x=a.y*b.z-a.z*b.y;
  c.y=a.z*b.x-a.x*b.z;
  c.z=a.x*b.y-a.y*b.x;
  cc=SQR(c.x)+SQR(c.y)+SQR(c.z);
  if(cc>1e-16*aa*bb) return Perpendicular(a,b);

  // the cross product of 'b' with the Cartesian axis along its smallest component
  e.x=e.y=e.z=0.0;
  if((fabs(b.x)<=fabs(b.y))&&(fabs(b.x)<=fabs(b.z))) e.x=1.0;
  else if(fabs(b.y)<=fabs(b.z)) e.y=1.0;
  else e.z=1.0;
  c.x=e.y*b.z-e.z*b.y;
  c.y=e.z*b.x-e.x*b.z;
  c.z=e.x*b.y-e.y*b.x;
  cc=sqrt(SQR(c.x)+SQR(c.y)+SQR(c.z));
  if(cc>0.0) { c.x/=cc; c.y/=cc; c.z/=cc; }
  else { c.x=1.0; c.y=0.0; c.z=0.0; }
  return c;
}

int GenerateTrialOrientationsMCScheme(int Old)
{
  int i,j,k,jj,iu,choise,jjj,trialmove,jjopen,jjbranch,trialchi,A,B,C,D;
  int SpinRigidBranch;
  VECTOR vec,prev_vec,dr;
  VECTOR va,vb,vc;
  REAL BondLengthNew,BondLengthOld;
  REAL newbond,newbend,newbendbend,newureybradley,energy,normalize,tmp,
       newtrs,SinusNew,SinusOld,newinversionbend,newimpropertorsion;
  VECTOR com,com2;
  REAL_MATRIX3x3 rot;
  int sel,atom_nr;
  REAL bondlength;
  int UseCenterOfPreviousGroup;

  // intialize the trial-energies
  for(iu=0;iu<NumberOfTrialPositions;iu++)
  {
    UBondTrial[iu]=0.0;
    UUreyBradleyTrial[iu]=0.0;
    UBendTrial[iu]=0.0;
    UBendBendTrial[iu]=0.0;
    UInversionBendTrial[iu]=0.0;
    UTorsionTrial[iu]=0.0;
    UImproperTorsionTrial[iu]=0.0;
    UBondBondTrial[iu]=0.0;
    UBondBendTrial[iu]=0.0;
    UBondTorsionTrial[iu]=0.0;
    UBendTorsionTrial[iu]=0.0;
  }

  if(Old)
  {
    // use old bond length
    for(j=0;j<NumberOfBonds;j++)
    {
      A=Components[CurrentComponent].Bonds[Bonds[j]].A;
      B=Components[CurrentComponent].Bonds[Bonds[j]].B;
      dr.x=TrialPositions[0][A].x-TrialPositions[0][B].x;
      dr.y=TrialPositions[0][A].y-TrialPositions[0][B].y;
      dr.z=TrialPositions[0][A].z-TrialPositions[0][B].z;
      bond_length[j]=sqrt(SQR(dr.x)+SQR(dr.y)+SQR(dr.z));
    }
  }
  else
  {
    // generate new bondlengths
    for(j=0;j<NumberOfBonds;j++)
      bond_length[j]=GenerateBondlength(Bonds[j]);
  }

  // calculate the normalized vector prev_vec
  com.x=0.0;
  com.y=0.0;
  com.z=0.0;
  // with several previous beads the direction to the center of the previous group is used, unless the current bead
  // coincides with that center (the direction is then undefined): use the direction to the previous bead instead
  UseCenterOfPreviousGroup=(NumberOfPreviousBeads>1);
  if(UseCenterOfPreviousGroup)
  {
    for(j=0;j<Components[CurrentComponent].Groups[PreviousGroup].NumberOfGroupAtoms;j++)
    {
      atom_nr=Components[CurrentComponent].Groups[PreviousGroup].Atoms[j];
      com.x+=TrialPositions[0][atom_nr].x;
      com.y+=TrialPositions[0][atom_nr].y;
      com.z+=TrialPositions[0][atom_nr].z;
    }
    com.x/=Components[CurrentComponent].Groups[PreviousGroup].NumberOfGroupAtoms;
    com.y/=Components[CurrentComponent].Groups[PreviousGroup].NumberOfGroupAtoms;
    com.z/=Components[CurrentComponent].Groups[PreviousGroup].NumberOfGroupAtoms;
    if(SQR(com.x-TrialPositions[0][CurrentBead].x)+SQR(com.y-TrialPositions[0][CurrentBead].y)+
       SQR(com.z-TrialPositions[0][CurrentBead].z)<1e-16)
      UseCenterOfPreviousGroup=FALSE;

    // the stored configuration is matched using the same convention
    if(UseCenterOfPreviousGroup&&(!Old)&&Components[CurrentComponent].LMCMOL)
    {
      com2.x=com2.y=com2.z=0.0;
      for(j=0;j<Components[CurrentComponent].Groups[PreviousGroup].NumberOfGroupAtoms;j++)
      {
        atom_nr=Components[CurrentComponent].Groups[PreviousGroup].Atoms[j];
        com2.x+=Components[CurrentComponent].RMCMOL[atom_nr].x;
        com2.y+=Components[CurrentComponent].RMCMOL[atom_nr].y;
        com2.z+=Components[CurrentComponent].RMCMOL[atom_nr].z;
      }
      com2.x/=Components[CurrentComponent].Groups[PreviousGroup].NumberOfGroupAtoms;
      com2.y/=Components[CurrentComponent].Groups[PreviousGroup].NumberOfGroupAtoms;
      com2.z/=Components[CurrentComponent].Groups[PreviousGroup].NumberOfGroupAtoms;
      if(SQR(com2.x-Components[CurrentComponent].RMCMOL[CurrentBead].x)+SQR(com2.y-Components[CurrentComponent].RMCMOL[CurrentBead].y)+
         SQR(com2.z-Components[CurrentComponent].RMCMOL[CurrentBead].z)<1e-16)
        UseCenterOfPreviousGroup=FALSE;
    }
  }
  if(UseCenterOfPreviousGroup)
  {
    prev_vec.x=(com.x-TrialPositions[0][CurrentBead].x);
    prev_vec.y=(com.y-TrialPositions[0][CurrentBead].y);
    prev_vec.z=(com.z-TrialPositions[0][CurrentBead].z);
  }
  else
  {
    prev_vec.x=TrialPositions[0][PreviousBead].x-TrialPositions[0][CurrentBead].x;
    prev_vec.y=TrialPositions[0][PreviousBead].y-TrialPositions[0][CurrentBead].y;
    prev_vec.z=TrialPositions[0][PreviousBead].z-TrialPositions[0][CurrentBead].z;
  }
  normalize=sqrt(SQR(prev_vec.x)+SQR(prev_vec.y)+SQR(prev_vec.z));
  prev_vec.x/=normalize;
  prev_vec.y/=normalize;
  prev_vec.z/=normalize;

  // calculate an initial position for the first bead
  if(!Old)
  {
    // if no already grown configuration exist create one from scratch
    if(!Components[CurrentComponent].LMCMOL)
    {

      // for the branches place the first atoms of the branches at the proper bond-lengths and angles
      for(jj=0;jj<NumberOfBranches;jj++)
      {
        vec=RandomNumberOnCone(prev_vec,120*DEG2RAD);

        // get the reference bond-length for this bond
        bondlength=GetReferenceBondLength(CurrentBead,BranchAtoms[jj][0]);

        TrialPositions[0][BranchAtoms[jj][0]].x=TrialPositions[0][CurrentBead].x+bondlength*vec.x;
        TrialPositions[0][BranchAtoms[jj][0]].y=TrialPositions[0][CurrentBead].y+bondlength*vec.y;
        TrialPositions[0][BranchAtoms[jj][0]].z=TrialPositions[0][CurrentBead].z+bondlength*vec.z;
      }

      // if the current bead is the first atom of a rigid group (it is grown from another group, flexible or rigid),
      // then place all of the atoms of the current group
      if(Components[CurrentComponent].Groups[CurrentGroup].Rigid&&(PreviousGroup!=CurrentGroup))
      {
        va.x=Components[CurrentComponent].Positions[CurrentBead].x;
        va.y=Components[CurrentComponent].Positions[CurrentBead].y;
        va.z=Components[CurrentComponent].Positions[CurrentBead].z;

        com.x=prev_vec.x+RandomNumber()*0.1;
        com.y=prev_vec.y+RandomNumber()*0.1;
        com.z=prev_vec.z+RandomNumber()*0.1;
        if(SQR(va.x)+SQR(va.y)+SQR(va.z)<1e-12)
        {
          // the current bead is located at the origin of the body-fixed frame: no preferred direction, use the identity
          rot.ax=1.0; rot.bx=0.0; rot.cx=0.0;
          rot.ay=0.0; rot.by=1.0; rot.cy=0.0;
          rot.az=0.0; rot.bz=0.0; rot.cz=1.0;
        }
        else
          CalculateRotationMatrix(va,com,&rot);

        vc.x=rot.ax*va.x+rot.bx*va.y+rot.cx*va.z;
        vc.y=rot.ay*va.x+rot.by*va.y+rot.cy*va.z;
        vc.z=rot.az*va.x+rot.bz*va.y+rot.cz*va.z;

        for(j=0;j<Components[CurrentComponent].Groups[CurrentGroup].NumberOfGroupAtoms;j++)
        {
          atom_nr=Components[CurrentComponent].Groups[CurrentGroup].Atoms[j];
          va.x=Components[CurrentComponent].Positions[atom_nr].x;
          va.y=Components[CurrentComponent].Positions[atom_nr].y;
          va.z=Components[CurrentComponent].Positions[atom_nr].z;

          vb.x=(rot.ax*va.x+rot.bx*va.y+rot.cx*va.z)-vc.x;
          vb.y=(rot.ay*va.x+rot.by*va.y+rot.cy*va.z)-vc.y;
          vb.z=(rot.az*va.x+rot.bz*va.y+rot.cz*va.z)-vc.z;

          TrialPositions[0][atom_nr].x=TrialPositions[0][CurrentBead].x+vb.x;
          TrialPositions[0][atom_nr].y=TrialPositions[0][CurrentBead].y+vb.y;
          TrialPositions[0][atom_nr].z=TrialPositions[0][CurrentBead].z+vb.z;
        }
      }
    }
    else     // calculate initial positions from a previously stored configuration
    {
      // calculate rotation matrix for "matching" the positions using rotation around the prev_vec
      if(UseCenterOfPreviousGroup)
      {
        com.x=0.0;
        com.y=0.0;
        com.z=0.0;
        for(j=0;j<Components[CurrentComponent].Groups[PreviousGroup].NumberOfGroupAtoms;j++)
        {
          atom_nr=Components[CurrentComponent].Groups[PreviousGroup].Atoms[j];
          com.x+=Components[CurrentComponent].RMCMOL[atom_nr].x;
          com.y+=Components[CurrentComponent].RMCMOL[atom_nr].y;
          com.z+=Components[CurrentComponent].RMCMOL[atom_nr].z;
        }
        com.x/=Components[CurrentComponent].Groups[PreviousGroup].NumberOfGroupAtoms;
        com.y/=Components[CurrentComponent].Groups[PreviousGroup].NumberOfGroupAtoms;
        com.z/=Components[CurrentComponent].Groups[PreviousGroup].NumberOfGroupAtoms;
        va.x=Components[CurrentComponent].RMCMOL[CurrentBead].x-com.x;
        va.y=Components[CurrentComponent].RMCMOL[CurrentBead].y-com.y;
        va.z=Components[CurrentComponent].RMCMOL[CurrentBead].z-com.z;
      }
      else
      {
        va.x=Components[CurrentComponent].RMCMOL[CurrentBead].x-
             Components[CurrentComponent].RMCMOL[PreviousBead].x;
        va.y=Components[CurrentComponent].RMCMOL[CurrentBead].y-
             Components[CurrentComponent].RMCMOL[PreviousBead].y;
        va.z=Components[CurrentComponent].RMCMOL[CurrentBead].z-
             Components[CurrentComponent].RMCMOL[PreviousBead].z;
      }

      com2.x=-prev_vec.x;
      com2.y=-prev_vec.y;
      com2.z=-prev_vec.z;

      CalculateRotationMatrix(va,com2,&rot);

      vc.x=rot.ax*va.x+rot.bx*va.y+rot.cx*va.z;
      vc.y=rot.ay*va.x+rot.by*va.y+rot.cy*va.z;
      vc.z=rot.az*va.x+rot.bz*va.y+rot.cz*va.z;

      for(i=0;i<NumberOfBeadsToBePlaced;i++)
      {
        if(UseCenterOfPreviousGroup)
        {
          va.x=Components[CurrentComponent].RMCMOL[BeadsToBePlaced[i]].x-com.x;
          va.y=Components[CurrentComponent].RMCMOL[BeadsToBePlaced[i]].y-com.y;
          va.z=Components[CurrentComponent].RMCMOL[BeadsToBePlaced[i]].z-com.z;
        }
        else
        {
          va.x=Components[CurrentComponent].RMCMOL[BeadsToBePlaced[i]].x-
               Components[CurrentComponent].RMCMOL[PreviousBead].x;
          va.y=Components[CurrentComponent].RMCMOL[BeadsToBePlaced[i]].y-
               Components[CurrentComponent].RMCMOL[PreviousBead].y;
          va.z=Components[CurrentComponent].RMCMOL[BeadsToBePlaced[i]].z-
               Components[CurrentComponent].RMCMOL[PreviousBead].z;
        }

        vb.x=(rot.ax*va.x+rot.bx*va.y+rot.cx*va.z)-vc.x;
        vb.y=(rot.ay*va.x+rot.by*va.y+rot.cy*va.z)-vc.y;
        vb.z=(rot.az*va.x+rot.bz*va.y+rot.cz*va.z)-vc.z;

        TrialPositions[0][BeadsToBePlaced[i]].x=TrialPositions[0][CurrentBead].x+vb.x;
        TrialPositions[0][BeadsToBePlaced[i]].y=TrialPositions[0][CurrentBead].y+vb.y;
        TrialPositions[0][BeadsToBePlaced[i]].z=TrialPositions[0][CurrentBead].z+vb.z;
      }
    }
  }

  for(j=0;j<NumberOfBonds;j++)
    eobond[j]=enbond[j]=CalculateBondEnergy(Bonds[j],0);

  for(j=0;j<NumberOfBends;j++)
    eobend[j]=enbend[j]=CalculateBendEnergy(Bends[j],0);

  for(j=0;j<NumberOfBendBends;j++)
    eobendbend[j]=enbendbend[j]=CalculateBendBendEnergy(BendBends[j],0);

  for(j=0;j<NumberOfUreyBradleys;j++)
    eoureybradley[j]=enureybradley[j]=CalculateUreyBradleyEnergy(UreyBradleys[j],0);

  for(j=0;j<NumberOfInversionBends;j++)
    eoinversionbend[j]=eninversionbend[j]=CalculateInversionBendEnergy(InversionBends[j],0);

  for(j=0;j<NumberOfImproperTorsions;j++)
    eoimpropertorsion[j]=enimpropertorsion[j]=CalculateImproperTorsionEnergy(ImproperTorsions[j],0);

  if(Components[CurrentComponent].LMCMOL)
    trialmove=2*NumberOfTrialMovesPerOpenBead*NumberOfBranches;
  else trialmove=4*NumberOfTrialMovesPerOpenBead*NumberOfBranches;

  trialchi=(int)(trialmove/4.0);
  // after trialchi steps, an attempt is made to correct the
  // stereochemistry of the molecule...

  if(!Old)
  {
    // When there is more than one bead open and no chirality: decide with a
    // random number to change the identity of two beads
    // This is needed because we usually start from an previous stored configuration of this
    // component type leading otherwise to an unaltered arrangement of the branches.

    if((!Components[CurrentComponent].Chirality[CurrentBead])&&(NumberOfBonds>=2)&&(NumberOfBranches>=2)&&
       (NumberOfBranchAtoms[0]==1)&&(NumberOfBranchAtoms[1]==1)&&(RandomNumber()<0.5))
    {
      A=BranchAtoms[0][0];
      C=BranchAtoms[1][0];

      cord[A].x=TrialPositions[0][A].x-TrialPositions[0][CurrentBead].x;
      cord[A].y=TrialPositions[0][A].y-TrialPositions[0][CurrentBead].y;
      cord[A].z=TrialPositions[0][A].z-TrialPositions[0][CurrentBead].z;

      cord[C].x=TrialPositions[0][C].x-TrialPositions[0][CurrentBead].x;
      cord[C].y=TrialPositions[0][C].y-TrialPositions[0][CurrentBead].y;
      cord[C].z=TrialPositions[0][C].z-TrialPositions[0][CurrentBead].z;

      tmp=sqrt(SQR(cord[A].x)+SQR(cord[A].y)+SQR(cord[A].z))/sqrt(SQR(cord[C].x)+SQR(cord[C].y)+SQR(cord[C].z));
      TrialPositions[0][A].x=TrialPositions[0][CurrentBead].x+tmp*cord[C].x;
      TrialPositions[0][A].y=TrialPositions[0][CurrentBead].y+tmp*cord[C].y;
      TrialPositions[0][A].z=TrialPositions[0][CurrentBead].z+tmp*cord[C].z;

      tmp=1.0/tmp;
      TrialPositions[0][C].x=TrialPositions[0][CurrentBead].x+tmp*cord[A].x;
      TrialPositions[0][C].y=TrialPositions[0][CurrentBead].y+tmp*cord[A].y;
      TrialPositions[0][C].z=TrialPositions[0][CurrentBead].z+tmp*cord[A].z;

      for(j=0;j<NumberOfBonds;j++)
        eobond[j]=enbond[j]=CalculateBondEnergy(Bonds[j],0);

      for(j=0;j<NumberOfBends;j++)
        eobend[j]=enbend[j]=CalculateBendEnergy(Bends[j],0);

      for(j=0;j<NumberOfBendBends;j++)
        eobendbend[j]=enbendbend[j]=CalculateBendBendEnergy(BendBends[j],0);

      for(j=0;j<NumberOfUreyBradleys;j++)
        eoureybradley[j]=enureybradley[j]=CalculateUreyBradleyEnergy(UreyBradleys[j],0);

      for(j=0;j<NumberOfInversionBends;j++)
         eoinversionbend[j]=eninversionbend[j]=CalculateInversionBendEnergy(InversionBends[j],0);

      for(j=0;j<NumberOfImproperTorsions;j++)
         eoimpropertorsion[j]=enimpropertorsion[j]=CalculateImproperTorsionEnergy(ImproperTorsions[j],0);
    }

    for(jjj=0;jjj<trialmove;jjj++)
    {
      // select a trial move at random
      //
      // trialmove 1: change cone angle
      // trialmove 2: change position on the cone
      // trialmove 3: rotate everything around the cone so
      //              that there are no barriers
      //
      // probabilities of selecting trial moves:
      //
      //     only one bond-bending : tr1=0.9, tr2=0.0, tr3=0.1
      //     else                  : tr1=0.4, tr2=0.4, tr3=0.2
      //
      //     when IU=1, then the first 20 trialmoves TR2=1.0
      //     this is to equilibrate the positions on the cone very fast,
      //     because the cone-angles are chosen as in the equilibrium value

      // with a single bend, one previous bead, and one branch, the rotation around 'prev_vec' does not change the
      // energy and is sampled afterwards (the trial orientations). With more previous beads (no final rotation) or
      // more branches (their relative position on the cone) it has to be sampled here.
      if((NumberOfBends==1)&&(NumberOfPreviousBeads<=1)&&(NumberOfBranches<=1))
      {
        tmp=RandomNumber();
        if(tmp<0.3)
          choise=1;
        else
          choise=2;
      }
      else
      {
        if(jjj<20)
          choise=3;
        else
        {
          tmp=RandomNumber();
          if(tmp<0.2) choise=1;
          else if(tmp<0.6) choise=2;
          else choise=3;
        }
      }

      for(j=0;j<NumberOfBonds;j++)
        enbond[j]=eobond[j];

      for(j=0;j<NumberOfBends;j++)
        enbend[j]=eobend[j];

      for(j=0;j<NumberOfBendBends;j++)
        enbendbend[j]=eobendbend[j];

      for(j=0;j<NumberOfUreyBradleys;j++)
        enureybradley[j]=eoureybradley[j];

      for(j=0;j<NumberOfInversionBends;j++)
        eninversionbend[j]=eoinversionbend[j];

      for(j=0;j<NumberOfImproperTorsions;j++)
        enimpropertorsion[j]=eoimpropertorsion[j];

      newbond=0.0;
      newbend=0.0;
      newbendbend=0.0;
      newureybradley=0.0;
      newinversionbend=0.0;
      newimpropertorsion=0.0;
      newtrs=0.0;

      switch(choise)
      {
        case 1:    // change bondlength of real bonds
          if(NumberOfBonds>0)
          {
            jj=(int)(RandomNumber()*(REAL)NumberOfBonds);

            if(Components[CurrentComponent].BondType[Bonds[jj]]!=FIXED_BOND)
            {
              // the atom that is moved is the atom of bond 'Bonds[jj]' that is not the current bead
              // (the list of bonds and the list of branches are not aligned when one of the branches is a rigid unit)
              jjopen=Components[CurrentComponent].Bonds[Bonds[jj]].A;
              if(jjopen==CurrentBead) jjopen=Components[CurrentComponent].Bonds[Bonds[jj]].B;

              store[0]=TrialPositions[0][jjopen];

              // the statistics are stored per atom (like 'MaximumCBMCChangeBondLength')
              Components[CurrentComponent].CBMCChangeBondLengthAttempts[CurrentSystem][jjopen]+=1.0;

              vec.x=TrialPositions[0][jjopen].x-TrialPositions[0][CurrentBead].x;
              vec.y=TrialPositions[0][jjopen].y-TrialPositions[0][CurrentBead].y;
              vec.z=TrialPositions[0][jjopen].z-TrialPositions[0][CurrentBead].z;
              BondLengthOld=sqrt(SQR(vec.x)+SQR(vec.y)+SQR(vec.z));

              BondLengthNew=BondLengthOld+(2.0*RandomNumber()-1.0)*
                   Components[CurrentComponent].MaximumCBMCChangeBondLength[CurrentSystem][jjopen];
              TrialPositions[0][jjopen].x=TrialPositions[0][CurrentBead].x+(BondLengthNew/BondLengthOld)*vec.x;
              TrialPositions[0][jjopen].y=TrialPositions[0][CurrentBead].y+(BondLengthNew/BondLengthOld)*vec.y;
              TrialPositions[0][jjopen].z=TrialPositions[0][CurrentBead].z+(BondLengthNew/BondLengthOld)*vec.z;

              // when the atom is part of a rigid branch, the whole branch is translated
              jjbranch=-1;
              for(i=0;i<NumberOfBranches;i++)
                for(j=0;j<NumberOfBranchAtoms[i];j++)
                  if(BranchAtoms[i][j]==jjopen) jjbranch=i;
              if((jjbranch>=0)&&(NumberOfBranchAtoms[jjbranch]>1))
              {
                for(i=0;i<NumberOfBranchAtoms[jjbranch];i++)
                {
                  j=BranchAtoms[jjbranch][i];
                  if(j!=jjopen)
                  {
                    store[i+1]=TrialPositions[0][j];
                    TrialPositions[0][j].x+=TrialPositions[0][jjopen].x-store[0].x;
                    TrialPositions[0][j].y+=TrialPositions[0][jjopen].y-store[0].y;
                    TrialPositions[0][j].z+=TrialPositions[0][jjopen].z-store[0].z;
                  }
                }
              }
              else jjbranch=-1;

              enbond[jj]=CalculateBondEnergy(Bonds[jj],0);
              newbond+=enbond[jj]-eobond[jj];

              for(j=0;j<NumberOfUreyBradleys;j++)
              {
                enureybradley[j]=CalculateUreyBradleyEnergy(UreyBradleys[j],0);
                newureybradley+=enureybradley[j]-eoureybradley[j];
              }

              // this move can change the inversion bend energy for 'PLANAR' inversion
              for(j=0;j<NumberOfInversionBends;j++)
              {
                eninversionbend[j]=CalculateInversionBendEnergy(InversionBends[j],0);
                newinversionbend+=eninversionbend[j]-eoinversionbend[j];
              }
              for(j=0;j<NumberOfImproperTorsions;j++)
              {
                enimpropertorsion[j]=CalculateImproperTorsionEnergy(ImproperTorsions[j],0);
                newimpropertorsion+=enimpropertorsion[j]-eoimpropertorsion[j];
              }
              // the MM3 in-plane bend depends on the distance of the central atom to the plane of its three neighbors,
              // and therefore also changes with a bond length (the other bend types depend on the angle only)
              for(j=0;j<NumberOfBends;j++)
              {
                if(Components[CurrentComponent].BendType[Bends[j]]==MM3_IN_PLANE_BEND)
                {
                  enbend[j]=CalculateBendEnergy(Bends[j],0);
                  newbend+=enbend[j]-eobend[j];
                }
              }


              if((BondLengthNew>0.0)&&(RandomNumber()<SQR(BondLengthNew/BondLengthOld)*exp(-Beta[CurrentSystem]*(newbond+newureybradley+newinversionbend+newimpropertorsion+newbend))))
              {
                Components[CurrentComponent].CBMCChangeBondLengthAccepted[CurrentSystem][jjopen]+=1.0;
                eobond[jj]=enbond[jj];
                for(j=0;j<NumberOfBends;j++)
                  eobend[j]=enbend[j];
                for(j=0;j<NumberOfUreyBradleys;j++)
                  eoureybradley[j]=enureybradley[j];
                for(j=0;j<NumberOfInversionBends;j++)
                  eoinversionbend[j]=eninversionbend[j];
                for(j=0;j<NumberOfImproperTorsions;j++)
                  eoimpropertorsion[j]=enimpropertorsion[j];
              }
              else
              {
                TrialPositions[0][jjopen]=store[0];
                if(jjbranch>=0)
                {
                  for(i=0;i<NumberOfBranchAtoms[jjbranch];i++)
                    if(BranchAtoms[jjbranch][i]!=jjopen)
                      TrialPositions[0][BranchAtoms[jjbranch][i]]=store[i+1];
                }
              }
            }
          }
          break;
        case 2:    // change bend angle of one chosen bead
          if(NumberOfBranches>0)
          {
            jj=(int)(RandomNumber()*(REAL)NumberOfBranches);

            // a rigid branch has three orientational degrees of freedom: the rotation around 'prev_vec' (trial move 3),
            // the angle with 'prev_vec' (this trial move), and the rotation around its own axis. Without the latter
            // the orientation of the rigid unit around its own axis would never change (it would be the one of the
            // stored configuration). Half of the attempts on a rigid branch are therefore rotations around its own axis.
            SpinRigidBranch=FALSE;
            if(NumberOfBranchAtoms[jj]>1) SpinRigidBranch=(RandomNumber()<0.5);

            for(i=0;i<NumberOfBranchAtoms[jj];i++)
            {
              jjopen=BranchAtoms[jj][i];
              store[i]=TrialPositions[0][jjopen];
              cord[i].x=TrialPositions[0][jjopen].x-TrialPositions[0][CurrentBead].x;
              cord[i].y=TrialPositions[0][jjopen].y-TrialPositions[0][CurrentBead].y;
              cord[i].z=TrialPositions[0][jjopen].z-TrialPositions[0][CurrentBead].z;
            }

            if(NumberOfBranchAtoms[jj]==1)
            {
              SinusOld=sin(CalculateAngle(PreviousBead,CurrentBead,BranchAtoms[jj][0],0));
              dr.x=TrialPositions[0][CurrentBead].x-TrialPositions[0][BranchAtoms[jj][0]].x;
              dr.y=TrialPositions[0][CurrentBead].y-TrialPositions[0][BranchAtoms[jj][0]].y;
              dr.z=TrialPositions[0][CurrentBead].z-TrialPositions[0][BranchAtoms[jj][0]].z;
              perpen[jj]=SafePerpendicular(dr,prev_vec);
            }
            else
            {
              com.x=com.y=com.z=0.0;
              for(i=0;i<Components[CurrentComponent].Groups[CurrentGroup].NumberOfGroupAtoms;i++)
              {
                atom_nr=Components[CurrentComponent].Groups[CurrentGroup].Atoms[i];
                com.x+=TrialPositions[0][atom_nr].x;
                com.y+=TrialPositions[0][atom_nr].y;
                com.z+=TrialPositions[0][atom_nr].z;
              }
              com.x/=Components[CurrentComponent].Groups[CurrentGroup].NumberOfGroupAtoms;
              com.y/=Components[CurrentComponent].Groups[CurrentGroup].NumberOfGroupAtoms;
              com.z/=Components[CurrentComponent].Groups[CurrentGroup].NumberOfGroupAtoms;

              dr.x=com.x-TrialPositions[0][CurrentBead].x;
              dr.y=com.y-TrialPositions[0][CurrentBead].y;
              dr.z=com.z-TrialPositions[0][CurrentBead].z;
              perpen[jj]=SafePerpendicular(dr,prev_vec);

              // the axis of the rigid unit (from the current bead to the center of the unit)
              tmp=sqrt(SQR(dr.x)+SQR(dr.y)+SQR(dr.z));
              if(tmp>1e-8)
              {
                SinusOld=sin(CalculateAngle2(PreviousBead,CurrentBead,CurrentGroup,0));
                dr.x/=tmp; dr.y/=tmp; dr.z/=tmp;
              }
              else
              {
                // the center of the unit is at the current bead: there is no angle with 'prev_vec' (and no Jacobian)
                SinusOld=1.0;
                SpinRigidBranch=FALSE;
              }
            }

            if(SpinRigidBranch)
            {
              // rotation around the axis of the rigid unit (the angle with 'prev_vec' does not change)
              RotationAroundXYZAxis(dr,cord,NumberOfBranchAtoms[jj],(2.0*RandomNumber()-1.0)*M_PI);
            }
            else
            {
              Components[CurrentComponent].CBMCChangeBendAngleAttempts[CurrentSystem][CurrentBead]+=1.0;

              RotationAroundXYZAxis(perpen[jj],cord,NumberOfBranchAtoms[jj],(2.0*RandomNumber()-1.0)*
                   Components[CurrentComponent].MaximumCBMCChangeBendAngle[CurrentSystem][CurrentBead]);
            }

            for(i=0;i<NumberOfBranchAtoms[jj];i++)
            {
              jjopen=BranchAtoms[jj][i];
              TrialPositions[0][jjopen].x=TrialPositions[0][CurrentBead].x+cord[i].x;
              TrialPositions[0][jjopen].y=TrialPositions[0][CurrentBead].y+cord[i].y;
              TrialPositions[0][jjopen].z=TrialPositions[0][CurrentBead].z+cord[i].z;
            }

            if(NumberOfBranchAtoms[jj]==1)
              SinusNew=sin(CalculateAngle(PreviousBead,CurrentBead,BranchAtoms[jj][0],0));
            else
            {
              com.x=com.y=com.z=0.0;
              for(i=0;i<Components[CurrentComponent].Groups[CurrentGroup].NumberOfGroupAtoms;i++)
              {
                atom_nr=Components[CurrentComponent].Groups[CurrentGroup].Atoms[i];
                com.x+=TrialPositions[0][atom_nr].x;
                com.y+=TrialPositions[0][atom_nr].y;
                com.z+=TrialPositions[0][atom_nr].z;
              }
              com.x/=Components[CurrentComponent].Groups[CurrentGroup].NumberOfGroupAtoms;
              com.y/=Components[CurrentComponent].Groups[CurrentGroup].NumberOfGroupAtoms;
              com.z/=Components[CurrentComponent].Groups[CurrentGroup].NumberOfGroupAtoms;
              if(sqrt(SQR(com.x-TrialPositions[0][CurrentBead].x)+SQR(com.y-TrialPositions[0][CurrentBead].y)+SQR(com.z-TrialPositions[0][CurrentBead].z))>1e-8)
                SinusNew=sin(CalculateAngle2(PreviousBead,CurrentBead,CurrentGroup,0));
              else
                SinusNew=1.0;
            }
            // The rotation is around an axis perpendicular to 'prev_vec', so the Jacobian is the sine of the angle with
            // 'prev_vec'. With more than one previous bead (growing from a rigid unit) 'prev_vec' points to the center
            // of the previous unit and not to 'PreviousBead': use the angle with 'prev_vec' itself.
            if(NumberOfPreviousBeads>1)
            {
              VECTOR axis_old,axis_new;
              REAL cos_old,cos_new;

              axis_old.x=axis_old.y=axis_old.z=0.0;
              axis_new.x=axis_new.y=axis_new.z=0.0;
              for(i=0;i<NumberOfBranchAtoms[jj];i++)
              {
                axis_old.x+=store[i].x-TrialPositions[0][CurrentBead].x;
                axis_old.y+=store[i].y-TrialPositions[0][CurrentBead].y;
                axis_old.z+=store[i].z-TrialPositions[0][CurrentBead].z;
                axis_new.x+=cord[i].x;
                axis_new.y+=cord[i].y;
                axis_new.z+=cord[i].z;
              }
              // (an axis of zero length, the branch centered at the current bead, has no angle with 'prev_vec')
              cos_old=(axis_old.x*prev_vec.x+axis_old.y*prev_vec.y+axis_old.z*prev_vec.z)/
                      MAX2(1e-12,sqrt(SQR(axis_old.x)+SQR(axis_old.y)+SQR(axis_old.z)));
              // (an axis of zero length, the branch centered at the current bead, has no angle with 'prev_vec')
              cos_new=(axis_new.x*prev_vec.x+axis_new.y*prev_vec.y+axis_new.z*prev_vec.z)/
                      MAX2(1e-12,sqrt(SQR(axis_new.x)+SQR(axis_new.y)+SQR(axis_new.z)));
              SinusOld=sqrt(MAX2(0.0,1.0-SQR(cos_old)));
              SinusNew=sqrt(MAX2(0.0,1.0-SQR(cos_new)));
            }
            // a rotation around the own axis does not change the angle with 'prev_vec': the Jacobian ratio is one
            // (also when the axis is parallel to 'prev_vec', where both sines are zero)
            if(SpinRigidBranch) SinusNew=SinusOld=1.0;

            for(j=0;j<NumberOfBends;j++)
            {
              enbend[j]=CalculateBendEnergy(Bends[j],0);
              newbend+=enbend[j]-eobend[j];
            }

            for(j=0;j<NumberOfBendBends;j++)
            {
              enbendbend[j]=CalculateBendBendEnergy(BendBends[j],0);
              newbendbend+=enbendbend[j]-eobendbend[j];
            }

            for(j=0;j<NumberOfUreyBradleys;j++)
            {
              enureybradley[j]=CalculateUreyBradleyEnergy(UreyBradleys[j],0);
              newureybradley+=enureybradley[j]-eoureybradley[j];
            }

            for(j=0;j<NumberOfInversionBends;j++)
            {
              eninversionbend[j]=CalculateInversionBendEnergy(InversionBends[j],0);
              newinversionbend+=eninversionbend[j]-eoinversionbend[j];
            }

            for(j=0;j<NumberOfImproperTorsions;j++)
            {
              enimpropertorsion[j]=CalculateImproperTorsionEnergy(ImproperTorsions[j],0);
              newimpropertorsion+=enimpropertorsion[j]-eoimpropertorsion[j];
            }

            if(RandomNumber()<((SinusNew/SinusOld)*exp(-Beta[CurrentSystem]*(newbend+newbendbend+newureybradley+newinversionbend+newimpropertorsion))))
            {
              if(!SpinRigidBranch)
                Components[CurrentComponent].CBMCChangeBendAngleAccepted[CurrentSystem][CurrentBead]+=1.0;

              for(j=0;j<NumberOfBonds;j++)
                eobond[j]=enbond[j];
              for(j=0;j<NumberOfBends;j++)
                eobend[j]=enbend[j];
              for(j=0;j<NumberOfBendBends;j++)
                eobendbend[j]=enbendbend[j];
              for(j=0;j<NumberOfUreyBradleys;j++)
                eoureybradley[j]=enureybradley[j];
              for(j=0;j<NumberOfInversionBends;j++)
                eoinversionbend[j]=eninversionbend[j];
              for(j=0;j<NumberOfImproperTorsions;j++)
                eoimpropertorsion[j]=enimpropertorsion[j];
            }
            else
            {
              for(i=0;i<NumberOfBranchAtoms[jj];i++)
              {
                jjopen=BranchAtoms[jj][i];
                TrialPositions[0][jjopen]=store[i];
              }
            }
          }
          break;
        case 3:        // rotate one position on the cone while keeping the cone angle fixed
          if(NumberOfBranches>0)
          {
            jj=(int)(RandomNumber()*(REAL)NumberOfBranches);

            for(i=0;i<NumberOfBranchAtoms[jj];i++)
            {
              jjopen=BranchAtoms[jj][i];
              store[i]=TrialPositions[0][jjopen];
              cord[i].x=TrialPositions[0][jjopen].x-TrialPositions[0][CurrentBead].x;
              cord[i].y=TrialPositions[0][jjopen].y-TrialPositions[0][CurrentBead].y;
              cord[i].z=TrialPositions[0][jjopen].z-TrialPositions[0][CurrentBead].z;
            }

            Components[CurrentComponent].CBMCRotationOnConeAttempts[CurrentSystem][CurrentBead]+=1.0;

            RotationAroundXYZAxis(prev_vec,cord,NumberOfBranchAtoms[jj],(2.0*RandomNumber()-1.0)*
                 Components[CurrentComponent].MaximumCBMCRotationOnCone[CurrentSystem][CurrentBead]);

            for(i=0;i<NumberOfBranchAtoms[jj];i++)
            {
              jjopen=BranchAtoms[jj][i];
              TrialPositions[0][jjopen].x=TrialPositions[0][CurrentBead].x+cord[i].x;
              TrialPositions[0][jjopen].y=TrialPositions[0][CurrentBead].y+cord[i].y;
              TrialPositions[0][jjopen].z=TrialPositions[0][CurrentBead].z+cord[i].z;
            }

            for(j=0;j<NumberOfBends;j++)
            {
              enbend[j]=CalculateBendEnergy(Bends[j],0);
              newbend+=enbend[j]-eobend[j];
            }

            for(j=0;j<NumberOfBendBends;j++)
            {
              enbendbend[j]=CalculateBendBendEnergy(BendBends[j],0);
              newbendbend+=enbendbend[j]-eobendbend[j];
            }

            for(j=0;j<NumberOfUreyBradleys;j++)
            {
              enureybradley[j]=CalculateUreyBradleyEnergy(UreyBradleys[j],0);
              newureybradley+=enureybradley[j]-eoureybradley[j];
            }

            for(j=0;j<NumberOfInversionBends;j++)
            {
              eninversionbend[j]=CalculateInversionBendEnergy(InversionBends[j],0);
              newinversionbend+=eninversionbend[j]-eoinversionbend[j];
            }

            for(j=0;j<NumberOfImproperTorsions;j++)
            {
              enimpropertorsion[j]=CalculateImproperTorsionEnergy(ImproperTorsions[j],0);
              newimpropertorsion+=enimpropertorsion[j]-eoimpropertorsion[j];
            }

            if(RandomNumber()<exp(-Beta[CurrentSystem]*(newbend+newbendbend+newureybradley+newinversionbend+newimpropertorsion)))
            {
              Components[CurrentComponent].CBMCRotationOnConeAccepted[CurrentSystem][CurrentBead]+=1.0;

              for(j=0;j<NumberOfBends;j++)
                eobend[j]=enbend[j];
              for(j=0;j<NumberOfBendBends;j++)
                eobendbend[j]=enbendbend[j];
              for(j=0;j<NumberOfUreyBradleys;j++)
                eoureybradley[j]=enureybradley[j];
              for(j=0;j<NumberOfInversionBends;j++)
                eoinversionbend[j]=eninversionbend[j];
              for(j=0;j<NumberOfImproperTorsions;j++)
                eoimpropertorsion[j]=enimpropertorsion[j];

              for(i=0;i<NumberOfBranchAtoms[jj];i++)
              {
                jjopen=BranchAtoms[jj][i];
                dr.x=TrialPositions[0][CurrentBead].x-TrialPositions[0][jjopen].x;
                dr.y=TrialPositions[0][CurrentBead].y-TrialPositions[0][jjopen].y;
                dr.z=TrialPositions[0][CurrentBead].z-TrialPositions[0][jjopen].z;
                perpen[jjopen]=SafePerpendicular(dr,prev_vec);
              }
            }
            else
            {
              for(i=0;i<NumberOfBranchAtoms[jj];i++)
              {
                jjopen=BranchAtoms[jj][i];
                TrialPositions[0][jjopen]=store[i];
              }
            }
          }
          break;
      }

      // check if the stereochemistry of the molecule is correct
      if((Components[CurrentComponent].Chirality[CurrentBead])&&
         (NumberOfBonds>=2)&&(NumberOfBranches>=2)&&(NumberOfBranchAtoms[0]==1)&&(NumberOfBranchAtoms[1]==1)&&
         ((jjj==trialchi)||(jjj==trialmove-1)))
      {
        A=Components[CurrentComponent].ChiralA[CurrentBead];
        B=Components[CurrentComponent].ChiralB[CurrentBead];
        C=Components[CurrentComponent].ChiralC[CurrentBead];
        D=Components[CurrentComponent].ChiralD[CurrentBead];

        cord[A].x=TrialPositions[0][A].x-TrialPositions[0][CurrentBead].x;
        cord[A].y=TrialPositions[0][A].y-TrialPositions[0][CurrentBead].y;
        cord[A].z=TrialPositions[0][A].z-TrialPositions[0][CurrentBead].z;

        cord[C].x=TrialPositions[0][C].x-TrialPositions[0][CurrentBead].x;
        cord[C].y=TrialPositions[0][C].y-TrialPositions[0][CurrentBead].y;
        cord[C].z=TrialPositions[0][C].z-TrialPositions[0][CurrentBead].z;

        cord[D].x=TrialPositions[0][D].x-TrialPositions[0][CurrentBead].x;
        cord[D].y=TrialPositions[0][D].y-TrialPositions[0][CurrentBead].y;
        cord[D].z=TrialPositions[0][D].z-TrialPositions[0][CurrentBead].z;

        // calculate (D x C) . A    if > 0 then R else S
        tmp=cord[D].x*cord[C].y*cord[A].z+cord[D].y*cord[C].z*cord[A].x+
            cord[D].z*cord[C].x*cord[A].y-cord[D].x*cord[C].z*cord[A].y-
            cord[D].y*cord[C].x*cord[A].z-cord[D].z*cord[C].y*cord[A].x;

        if(((tmp<0.0)&&(Components[CurrentComponent].ChiralityType[CurrentBead]==R_CHIRAL))||
           ((tmp>0.0)&&(Components[CurrentComponent].ChiralityType[CurrentBead]==S_CHIRAL)))
        {
          // the stereochemistry of the molecule is incorrect
          // swap the positions of two beads to be placed

          A=BranchAtoms[0][0];
          C=BranchAtoms[1][0];

          cord[A].x=TrialPositions[0][A].x-TrialPositions[0][CurrentBead].x;
          cord[A].y=TrialPositions[0][A].y-TrialPositions[0][CurrentBead].y;
          cord[A].z=TrialPositions[0][A].z-TrialPositions[0][CurrentBead].z;

          cord[C].x=TrialPositions[0][C].x-TrialPositions[0][CurrentBead].x;
          cord[C].y=TrialPositions[0][C].y-TrialPositions[0][CurrentBead].y;
          cord[C].z=TrialPositions[0][C].z-TrialPositions[0][CurrentBead].z;

          tmp=sqrt(SQR(cord[A].x)+SQR(cord[A].y)+SQR(cord[A].z))/sqrt(SQR(cord[C].x)+SQR(cord[C].y)+SQR(cord[C].z));
          TrialPositions[0][A].x=TrialPositions[0][CurrentBead].x+tmp*cord[C].x;
          TrialPositions[0][A].y=TrialPositions[0][CurrentBead].y+tmp*cord[C].y;
          TrialPositions[0][A].z=TrialPositions[0][CurrentBead].z+tmp*cord[C].z;

          tmp=1.0/tmp;
          TrialPositions[0][C].x=TrialPositions[0][CurrentBead].x+tmp*cord[A].x;
          TrialPositions[0][C].y=TrialPositions[0][CurrentBead].y+tmp*cord[A].y;
          TrialPositions[0][C].z=TrialPositions[0][CurrentBead].z+tmp*cord[A].z;

          for(j=0;j<NumberOfBonds;j++)
            eobond[j]=enbond[j]=CalculateBondEnergy(Bonds[j],0);

          for(j=0;j<NumberOfBends;j++)
            eobend[j]=enbend[j]=CalculateBendEnergy(Bends[j],0);

          for(j=0;j<NumberOfBendBends;j++)
            eobendbend[j]=enbendbend[j]=CalculateBendBendEnergy(BendBends[j],0);

          for(j=0;j<NumberOfUreyBradleys;j++)
            eoureybradley[j]=enureybradley[j]=CalculateUreyBradleyEnergy(UreyBradleys[j],0);

          for(j=0;j<NumberOfInversionBends;j++)
            eoinversionbend[j]=eninversionbend[j]=CalculateInversionBendEnergy(InversionBends[j],0);

          for(j=0;j<NumberOfImproperTorsions;j++)
            eoimpropertorsion[j]=enimpropertorsion[j]=CalculateImproperTorsionEnergy(ImproperTorsions[j],0);

          // do an additional 50 steps
          trialmove+=50;
        }
      }
    }
  }

  for(j=0;j<NumberOfBonds;j++)
  {
    UBondTrial[0]+=(energy=CalculateBondEnergy(Bonds[j],0));
    if(fabs(energy-eobond[j])>0.0001)
    {
      fprintf(stderr, "Error: no energy conservation in internal MC scheme (Bond %f)\n",
              (double)fabs(energy-eobond[j]));
      exit(2);
    }
  }

  for(j=0;j<NumberOfUreyBradleys;j++)
  {
    UUreyBradleyTrial[0]+=(energy=CalculateUreyBradleyEnergy(UreyBradleys[j],0));
    if(fabs(energy-eoureybradley[j])>0.0001)
    {
      fprintf(stderr, "Error: no energy conservation in internal MC scheme (UreyBradley %f)\n",
              (double)fabs(energy-eoureybradley[j]));
      exit(2);
    }
  }

  for(j=0;j<NumberOfBends;j++)
  {
    UBendTrial[0]+=(energy=CalculateBendEnergy(Bends[j],0));
    if(fabs(energy-eobend[j])>0.0001)
    {
      fprintf(stderr, "Error: no energy conservation in internal MC scheme (Bend %f)\n",
              (double)fabs(energy-eobend[j]));
      exit(2);
    }
  }

  for(j=0;j<NumberOfBendBends;j++)
  {
    UBendBendTrial[0]+=(energy=CalculateBendBendEnergy(BendBends[j],0));
    if(fabs(energy-eobendbend[j])>0.0001)
    {
      fprintf(stderr, "Error: no energy conservation in internal MC scheme (Bend-Bend %f)\n",
              (double)fabs(energy-eobendbend[j]));
      exit(2);
    }
  }

  for(j=0;j<NumberOfInversionBends;j++)
  {
    UInversionBendTrial[0]+=(energy=CalculateInversionBendEnergy(InversionBends[j],0));
    if(fabs(energy-eoinversionbend[j])>0.0001)
    {
      fprintf(stderr, "Error: no energy conservation in internal MC scheme (Inversion-bend %f)\n",
              (double)fabs(energy-eoinversionbend[j]));
      exit(2);
    }
  }

  for(j=0;j<NumberOfImproperTorsions;j++)
  {
    UImproperTorsionTrial[0]+=(energy=CalculateImproperTorsionEnergy(ImproperTorsions[j],0));
    if(fabs(energy-eoimpropertorsion[j])>0.0001)
    {
      fprintf(stderr, "Error: no energy conservation in internal MC scheme (Improper torsion %f)\n",
              (double)fabs(energy-eoimpropertorsion[j]));
      exit(2);
    }
  }

  // use rotation around the prev_vec to generate torsion-biasing
  // this rotation will leave all bending angles etc unchanged
  if(NumberOfPreviousBeads>1)
  {
    for(iu=0;iu<NumberOfTrialPositions-1;iu++)
      for(jj=0;jj<NumberOfBeadsToBePlaced;jj++)
        TrialPositions[iu+1][BeadsToBePlaced[jj]]=TrialPositions[iu][BeadsToBePlaced[jj]];
    for(iu=0;iu<NumberOfTrialPositions;iu++)
      RosenbluthTorsion[iu]=1.0;

    // no torsion-biasing is possible here (all trial-positions are identical), the torsion energies
    // of the generated configuration are therefore taken into account as a Rosenbluth weight
    if((NumberOfTorsions>0)||(NumberOfBondTorsions>0)||(NumberOfBendTorsions>0))
    {
      for(iu=0;iu<NumberOfTrialPositions;iu++)
      {
        newtrs=0.0;
        for(j=0;j<NumberOfTorsions;j++)
          newtrs+=CalculateTorsionEnergy(Torsions[j],iu);

        for(j=0;j<NumberOfBondTorsions;j++)
          newtrs+=CalculateBondTorsionEnergy(BondTorsions[j],iu);

        for(j=0;j<NumberOfBendTorsions;j++)
          newtrs+=CalculateBendTorsionEnergy(BendTorsions[j],iu);

        RosenbluthTorsion[iu]=exp(-Beta[CurrentSystem]*newtrs);
      }
    }
  }
  else
  {
    for(jj=0;jj<NumberOfBeadsToBePlaced;jj++)
      store[jj]=TrialPositions[0][BeadsToBePlaced[jj]];

    for(iu=0;iu<NumberOfTrialPositions;iu++)
    {
      for(k=0;k<NumberOfTrialPositionsTorsion;k++)
      {
        for(jj=0;jj<NumberOfBeadsToBePlaced;jj++)
        {
          TrialPositions[iu][BeadsToBePlaced[jj]]=store[jj];
          cord[jj].x=TrialPositions[iu][BeadsToBePlaced[jj]].x-TrialPositions[iu][CurrentBead].x;
          cord[jj].y=TrialPositions[iu][BeadsToBePlaced[jj]].y-TrialPositions[iu][CurrentBead].y;
          cord[jj].z=TrialPositions[iu][BeadsToBePlaced[jj]].z-TrialPositions[iu][CurrentBead].z;
        }
        if((iu==0)&&(k==0)&&Old)
          angle[k]=0.0;
        else
        {
          angle[k]=(2.0*RandomNumber()-1.0)*M_PI;
          RotationAroundXYZAxis(prev_vec,cord,NumberOfBeadsToBePlaced,angle[k]);
        }

        for(jj=0;jj<NumberOfBeadsToBePlaced;jj++)
        {
          TrialPositions[iu][BeadsToBePlaced[jj]].x=cord[jj].x+TrialPositions[iu][CurrentBead].x;
          TrialPositions[iu][BeadsToBePlaced[jj]].y=cord[jj].y+TrialPositions[iu][CurrentBead].y;
          TrialPositions[iu][BeadsToBePlaced[jj]].z=cord[jj].z+TrialPositions[iu][CurrentBead].z;
        }

        newtrs=0.0;
        for(j=0;j<NumberOfTorsions;j++)
          newtrs+=CalculateTorsionEnergy(Torsions[j],iu);

        for(j=0;j<NumberOfBondTorsions;j++)
          newtrs+=CalculateBondTorsionEnergy(BondTorsions[j],iu);

        for(j=0;j<NumberOfBendTorsions;j++)
          newtrs+=CalculateBendTorsionEnergy(BendTorsions[j],iu);

        BoltzmannFactors[k]=-Beta[CurrentSystem]*newtrs;
        Overlap[k]=FALSE;
      }

      RosenbluthTorsion[iu]=ComputeNormalizedRosenbluthWeight(BoltzmannFactors,Overlap,NumberOfTrialPositionsTorsion);

      if((iu==0)&&Old)
        sel=0;
      else
      {
        if((NumberOfTorsions>0)||(NumberOfBondTorsions>0)||(NumberOfBendTorsions>0))
          sel=SelectTrialPosition(BoltzmannFactors,Overlap,NumberOfTrialPositionsTorsion);
        else
          sel=(int)(RandomNumber()*(REAL)NumberOfTrialPositionsTorsion);
      }

      for(jj=0;jj<NumberOfBeadsToBePlaced;jj++)
      {
        TrialPositions[iu][BeadsToBePlaced[jj]]=store[jj];
        cord[jj].x=TrialPositions[iu][BeadsToBePlaced[jj]].x-TrialPositions[iu][CurrentBead].x;
        cord[jj].y=TrialPositions[iu][BeadsToBePlaced[jj]].y-TrialPositions[iu][CurrentBead].y;
        cord[jj].z=TrialPositions[iu][BeadsToBePlaced[jj]].z-TrialPositions[iu][CurrentBead].z;
      }

      RotationAroundXYZAxis(prev_vec,cord,NumberOfBeadsToBePlaced,angle[sel]);

      for(jj=0;jj<NumberOfBeadsToBePlaced;jj++)
      {
        TrialPositions[iu][BeadsToBePlaced[jj]].x=cord[jj].x+TrialPositions[iu][CurrentBead].x;
        TrialPositions[iu][BeadsToBePlaced[jj]].y=cord[jj].y+TrialPositions[iu][CurrentBead].y;
        TrialPositions[iu][BeadsToBePlaced[jj]].z=cord[jj].z+TrialPositions[iu][CurrentBead].z;
      }
    }
  }


  // recompute internal bond, bend, Urey-Bradley, and torsion energy
  for(iu=0;iu<NumberOfTrialPositions;iu++)
  {
    UBondTrial[iu]=0.0;
    for(j=0;j<NumberOfBonds;j++)
      UBondTrial[iu]+=CalculateBondEnergy(Bonds[j],iu);

    UUreyBradleyTrial[iu]=0.0;
    for(j=0;j<NumberOfUreyBradleys;j++)
      UUreyBradleyTrial[iu]+=CalculateUreyBradleyEnergy(UreyBradleys[j],iu);

    UBendTrial[iu]=0.0;
    for(j=0;j<NumberOfBends;j++)
      UBendTrial[iu]+=CalculateBendEnergy(Bends[j],iu);

    UBendBendTrial[iu]=0.0;
    for(j=0;j<NumberOfBendBends;j++)
      UBendBendTrial[iu]+=CalculateBendBendEnergy(BendBends[j],iu);

    UInversionBendTrial[iu]=0.0;
    for(j=0;j<NumberOfInversionBends;j++)
      UInversionBendTrial[iu]+=CalculateInversionBendEnergy(InversionBends[j],iu);

    UTorsionTrial[iu]=0.0;
    for(j=0;j<NumberOfTorsions;j++)
      UTorsionTrial[iu]+=CalculateTorsionEnergy(Torsions[j],iu);

    UImproperTorsionTrial[iu]=0.0;
    for(j=0;j<NumberOfImproperTorsions;j++)
      UImproperTorsionTrial[iu]+=CalculateImproperTorsionEnergy(ImproperTorsions[j],iu);

    UBondBondTrial[iu]=0.0;
    for(j=0;j<NumberOfBondBonds;j++)
      UBondBondTrial[iu]+=CalculateBondBondEnergy(BondBonds[j],iu);

    UBondBendTrial[iu]=0.0;
    for(j=0;j<NumberOfBondBends;j++)
      UBondBendTrial[iu]+=CalculateBondBendEnergy(BondBends[j],iu);

    UBondTorsionTrial[iu]=0.0;
    for(j=0;j<NumberOfBondTorsions;j++)
      UBondTorsionTrial[iu]+=CalculateBondTorsionEnergy(BondTorsions[j],iu);

    UBendTorsionTrial[iu]=0.0;
    for(j=0;j<NumberOfBendTorsions;j++)
      UBendTorsionTrial[iu]+=CalculateBendTorsionEnergy(BendTorsions[j],iu);
  }

  return 0;
}

void CheckConfigMoves(void)
{
  int i,j,l,n,iu,comp,totalb,ip;

  for(comp=0;comp<NumberOfComponents;comp++)
  {
    for(n=0;n<Components[comp].NumberOfConfigMoves;n++)
    {
      for(iu=0;iu<Components[comp].NumberOfAtoms;iu++)
        for(l=0;l<Components[comp].NumberOfAtoms;l++)
          MoleculeTodoConnectivity[iu][l]=FALSE;

      for(l=0;l<Components[comp].NumberOfBonds;l++)
      {
        MoleculeTodoConnectivity[Components[comp].Bonds[l].A][Components[comp].Bonds[l].B]=TRUE;
        MoleculeTodoConnectivity[Components[comp].Bonds[l].B][Components[comp].Bonds[l].A]=TRUE;
      }

      for(iu=0;iu<Components[comp].NumberOfAtoms;iu++)
        for(l=0;l<Components[comp].NumberOfAtoms;l++)
          MoleculeConnectivity[iu][l]=MoleculeTodoConnectivity[iu][l];

      NumberOfBeadsAlreadyPlaced=Components[comp].NumberOfUnchangedAtomsConfig[n];
      for(i=0;i<NumberOfBeadsAlreadyPlaced;i++)
        BeadsAlreadyPlaced[i]=Components[comp].UnchangedAtomsConfig[n][i];

      for(iu=0;iu<NumberOfBeadsAlreadyPlaced;iu++)
        for(l=0;l<Components[comp].NumberOfAtoms;l++)
          MoleculeTodoConnectivity[BeadsAlreadyPlaced[iu]][l]=FALSE;

      do
      {
        totalb=0;
        for(iu=0;iu<NumberOfBeadsAlreadyPlaced;iu++)
        {
          l=BeadsAlreadyPlaced[iu];
          for(j=0;j<Components[comp].NumberOfAtoms;j++)
          {
            if(MoleculeTodoConnectivity[j][l])
            {
              beadn[totalb]=j;
              PossibleCurrentBeads[totalb]=l;
              totalb++;
            }
          }
        }
        // start always with the first one: fixed growth path
        CurrentBead=PossibleCurrentBeads[0];
        PreviousBead=-2;

        NumberOfPreviousBeads=0;
        NumberOfBeadsToBePlaced=0;
        for(iu=0;iu<Components[comp].NumberOfAtoms;iu++)
        {
          if(MoleculeConnectivity[iu][CurrentBead])
          {
            if(MoleculeTodoConnectivity[iu][CurrentBead])
              BeadsToBePlaced[NumberOfBeadsToBePlaced++]=iu;
            else
            {
              NumberOfPreviousBeads++;
              PreviousBead=iu;
            }
          }
        }


        if((Components[comp].Connectivity[CurrentBead]>1)&&
           ((Components[comp].Connectivity[CurrentBead]-NumberOfBeadsToBePlaced)>1))
        {
          fprintf(stderr, "Error in config move %d of component: %d (%s)\n",n,comp,Components[comp].Name);
          fprintf(stderr, "All branches need to be grown at the same time, this config move keeps two branches fixed\n");
          exit(0);
        }

        for(iu=0;iu<NumberOfBeadsToBePlaced;iu++)
        {
          j=BeadsToBePlaced[iu];
          BeadsAlreadyPlaced[NumberOfBeadsAlreadyPlaced++]=j;

          for(ip=0;ip<Components[comp].NumberOfAtoms;ip++)
             MoleculeTodoConnectivity[j][ip]=FALSE;
        }
      } while(NumberOfBeadsAlreadyPlaced!=Components[comp].NumberOfAtoms);
    }
  }
}

/****************************************************************************************************************
 * Name       | SetConnectivityMatrix                                                                           *
 * ------------------------------------------------------------------------------------------------------------ *
 * Function   | Computes two matrices:                                                                          *
 *            | 1) 'MoleculeConnectivity' which defines the connectivity of the molecule                        *
 *            | 2) 'MoleculeTodoConnectivity' which defines the connectivity of the part of the molecule that   *
 *            |    needs to be grown (indices corresponding to 'BeadsAlreadyPlaced[i]' are set to FALSE)        *
 *            | Matrix[i][j] is TRUE means i and j are connected, FALSE means not connected                     *
 ****************************************************************************************************************/

void SetConnectivityMatrix(void)
{
  int i,j;

  // set the bond-connectivity to all FALSE at first
  for(i=0;i<Components[CurrentComponent].NumberOfAtoms;i++)
    for(j=0;j<Components[CurrentComponent].NumberOfAtoms;j++)
      MoleculeConnectivity[i][j]=FALSE;

  // loop over the bonds and set the appropriate elements (i,j) to TRUE when i is bonded to j
  for(j=0;j<Components[CurrentComponent].NumberOfBonds;j++)
  {
    MoleculeConnectivity[Components[CurrentComponent].Bonds[j].A][Components[CurrentComponent].Bonds[j].B]=TRUE;
    MoleculeConnectivity[Components[CurrentComponent].Bonds[j].B][Components[CurrentComponent].Bonds[j].A]=TRUE;
  }

  // copy 'MoleculeConnectivity' to 'MoleculeTodoConnectivity'
  for(i=0;i<Components[CurrentComponent].NumberOfAtoms;i++)
    for(j=0;j<Components[CurrentComponent].NumberOfAtoms;j++)
      MoleculeTodoConnectivity[i][j]=MoleculeConnectivity[i][j];

  // set elements to FALSE for beads that are already placed (see CBMC-move which only reinsertion a part of a molecule)
  // the matrix can now be used to determine future atoms that still have to be placed
  for(i=0;i<NumberOfBeadsAlreadyPlaced;i++)
    for(j=0;j<Components[CurrentComponent].NumberOfAtoms;j++)
      MoleculeTodoConnectivity[BeadsAlreadyPlaced[i]][j]=FALSE;
}

void SetGrowingStatus(void)
{
  int i,j,k;
  int atom_nr,nchoice;
  static int *IsGroupAttached=NULL;   // indexed by group number, sized 'MaxNumberOfBeads' (groups <= atoms)
  static int SizeIsGroupAttached=0;

  if(MaxNumberOfBeads>SizeIsGroupAttached)
  {
    IsGroupAttached=(int*)realloc(IsGroupAttached,MaxNumberOfBeads*sizeof(int));
    SizeIsGroupAttached=MaxNumberOfBeads;
  }

  // set 'BoolToBePlaced' all FALSE
  for(i=0;i<Components[CurrentComponent].NumberOfAtoms;i++)
    BoolToBePlaced[i]=FALSE;

  // set element 'BoolToBePlaced' to TRUE i already placed
  for(i=0;i<NumberOfBeadsAlreadyPlaced;i++)
    BoolToBePlaced[BeadsAlreadyPlaced[i]]=TRUE;

  nchoice=0;
  for(i=0;i<NumberOfBeadsAlreadyPlaced;i++)
  {
    k=BeadsAlreadyPlaced[i];
    for(j=0;j<Components[CurrentComponent].NumberOfAtoms;j++)
    {
      if(MoleculeTodoConnectivity[j][k])
      {
        beadn[nchoice]=j;
        PossibleCurrentBeads[nchoice]=k;
        nchoice++;
      }
    }
  }

  if(nchoice==0)
  {
    fprintf(stderr, "Error in CBMC growing scheme.. No atoms can be grown, check the connectivity of your molecule.\n");
    exit(2);
  }

  // start always with the first one possible atom, i.e. a fixed growth path in both 'grow' and 'retrace'
  CurrentBead=PossibleCurrentBeads[0];
  PreviousBead=-2;

  NumberOfBranches=0;
  for(i=0;i<MaxNumberOfBeads;i++)
  {
    NumberOfBranchAtoms[i]=0;
    IsGroupAttached[i]=FALSE;
  }

  // determine the beads to be placed and the number of previous beads
  // the number of previous beads is usually 1, but can be >1 coming of a rigid unit and growing a flexible bond
  NumberOfPreviousBeads=0;
  NumberOfBeadsToBePlaced=0;
  for(i=0;i<Components[CurrentComponent].NumberOfAtoms;i++)
  {
    if(MoleculeConnectivity[i][CurrentBead])
    {
      if(MoleculeTodoConnectivity[i][CurrentBead])
        IsGroupAttached[Components[CurrentComponent].group[i]]=TRUE;
      else
      {
        NumberOfPreviousBeads++;
        PreviousBead=i;
      }
    }
  }

  // determine the current 'group' to which the 'currentbead' belongs
  CurrentGroup=Components[CurrentComponent].group[CurrentBead];


  // determine number of branches to be grown
  NumberOfBranches=0;
  for(i=0;i<MaxNumberOfBeads;i++)
  {
    if(IsGroupAttached[i])
    {
      // 'i' is group number that is a branch

      // if the current-bead is part of a rigid group that still has to be grown, then add all of the atoms of that group.
      // (another rigid group that is attached to the current bead is handled like a flexible group: first only the
      // atom that is connected to the current bead is grown, the rest of that rigid group follows from that atom)
      if((i==CurrentGroup)&&(Components[CurrentComponent].Groups[CurrentGroup].Rigid))
      {
        // if the group is rigid, add all the elements
        for(j=0;j<Components[CurrentComponent].Groups[i].NumberOfGroupAtoms;j++)
        {
          // get the atom number of the group-elements
          atom_nr=Components[CurrentComponent].Groups[i].Atoms[j];

          // if the atom in the group is not the 'CurrentBead' and not already placed, add then to the 'BeadsTobePlaced'-array
          // (at this point 'BoolToBePlaced' flags the atoms that are already placed)
          if((atom_nr!=CurrentBead)&&(!BoolToBePlaced[atom_nr]))
          {
            BeadsToBePlaced[NumberOfBeadsToBePlaced++]=atom_nr;
            BranchAtoms[NumberOfBranches][NumberOfBranchAtoms[NumberOfBranches]++]=atom_nr;
          }
        }
        NumberOfBranches++;
      }
      else
      {
        // if the group is flexible, add only the atom connected to the current bead
        for(j=0;j<Components[CurrentComponent].Groups[i].NumberOfGroupAtoms;j++)
        {
          // get the atom number of the group-elements
          atom_nr=Components[CurrentComponent].Groups[i].Atoms[j];

          // if the atom in the group is not the 'CurrentBead' and not already placed, add then to the 'BeadsTobePlaced'-array
          if(MoleculeTodoConnectivity[atom_nr][CurrentBead])
          {
            BeadsToBePlaced[NumberOfBeadsToBePlaced++]=atom_nr;
            BranchAtoms[NumberOfBranches][NumberOfBranchAtoms[NumberOfBranches]++]=atom_nr;
            NumberOfBranches++;
          }
        }
      }
    }
  }

  if(NumberOfPreviousBeads==0)
  {
    if(CurrentGroupIsRigidUnit())
    {
      NumberOfBeadsToBePlaced=0;
      for(i=0;i<Components[CurrentComponent].Groups[CurrentGroup].NumberOfGroupAtoms;i++)
        if(Components[CurrentComponent].Groups[CurrentGroup].Atoms[i]!=CurrentBead)
          BeadsToBePlaced[NumberOfBeadsToBePlaced++]=Components[CurrentComponent].Groups[CurrentGroup].Atoms[i];
    }
    else
    {
      NumberOfBeadsToBePlaced=1;
      BeadsToBePlaced[0]=beadn[0];
    }
  }
  else
  {
    if(PreviousBead==-2)
    {
      fprintf(stderr, "Error: no prev and PreviousBead=-2\n");
      exit(2);
    }
  }

  // if there is a 'previousbead' determine the 'group' to which it belongs
  if(PreviousBead>=0)
    PreviousGroup=Components[CurrentComponent].group[PreviousBead];
  else
    PreviousGroup=-1;
}

/****************************************************************************************************************
 * Name       | HandleChain                                                                                     *
 * ------------------------------------------------------------------------------------------------------------ *
 * Function   | Implements the growing/retracing of chain after the first-bead has been placed                  *
 * Parameters | boolean Old: old chain (TRUE) or new chain (FALSE)                                              *
 ****************************************************************************************************************/

int Rosen(void)
{
  int iu,ip,iwalk,j;
  REAL weight;

  SetConnectivityMatrix();

  // loop until all atoms of the molecule are placed
  do
  {
    SetGrowingStatus();

    Interactions();
    
   
    
    // fill trialpositions of the beads that are already grown
    for(iu=0;iu<NumberOfTrialPositions;iu++)
      for(j=0;j<NumberOfBeadsAlreadyPlaced;j++)
        TrialPositions[iu][BeadsAlreadyPlaced[j]]=NewPosition[CurrentSystem][BeadsAlreadyPlaced[j]];
		
    for(iu=0;iu<NumberOfTrialPositions;iu++)
      RosenbluthTorsion[iu]=1.0;

    if(NumberOfPreviousBeads==0)
      GenerateTrialOrientationsSimpleSphere(FALSE);
    else
      GenerateTrialOrientationsMCScheme(FALSE);

    ComputeExternalEnergies();

    if(OVERLAP) return 2;
    weight=ComputeNormalizedRosenbluthWeight(BoltzmannFactors,Overlap,NumberOfTrialPositions);
    iwalk=SelectTrialPosition(BoltzmannFactors,Overlap,NumberOfTrialPositions);

    RosenbluthNew*=weight*RosenbluthTorsion[iwalk];

    if(RosenbluthNew<MinimumRosenbluthFactor)
    {
      OVERLAP=TRUE;
      return 2;
    }

    UBondNew[CurrentSystem]+=UBondTrial[iwalk];
    UBendNew[CurrentSystem]+=UBendTrial[iwalk];
    UBendBendNew[CurrentSystem]+=UBendBendTrial[iwalk];
    UInversionBendNew[CurrentSystem]+=UInversionBendTrial[iwalk];
    UUreyBradleyNew[CurrentSystem]+=UUreyBradleyTrial[iwalk];
    UTorsionNew[CurrentSystem]+=UTorsionTrial[iwalk];
    UImproperTorsionNew[CurrentSystem]+=UImproperTorsionTrial[iwalk];
    UBondBondNew[CurrentSystem]+=UBondBondTrial[iwalk];
    UBondBendNew[CurrentSystem]+=UBondBendTrial[iwalk];
    UBondTorsionNew[CurrentSystem]+=UBondTorsionTrial[iwalk];
    UBendTorsionNew[CurrentSystem]+=UBendTorsionTrial[iwalk];
    UIntraVDWNew[CurrentSystem]+=UIntraVDWTrial[iwalk];
    UIntraChargeChargeNew[CurrentSystem]+=UIntraChargeChargeTrial[iwalk];
    UIntraChargeBondDipoleNew[CurrentSystem]+=UIntraChargeBondDipoleTrial[iwalk];
    UIntraBondDipoleBondDipoleNew[CurrentSystem]+=UIntraBondDipoleBondDipoleTrial[iwalk];

    UCationVDWNew[CurrentSystem]+=UCationVDWTrial[iwalk];
    UAdsorbateVDWNew[CurrentSystem]+=UAdsorbateVDWTrial[iwalk];
    UHostVDWNew[CurrentSystem]+=UHostVDWTrial[iwalk];
    UHostChargeChargeNew[CurrentSystem]+=UHostChargeChargeTrial[iwalk];
    UAdsorbateChargeChargeNew[CurrentSystem]+=UAdsorbateChargeChargeTrial[iwalk];
    UCationChargeChargeNew[CurrentSystem]+=UCationChargeChargeTrial[iwalk];
    UHostChargeBondDipoleNew[CurrentSystem]+=UHostChargeBondDipoleTrial[iwalk];
    UAdsorbateChargeBondDipoleNew[CurrentSystem]+=UAdsorbateChargeBondDipoleTrial[iwalk];
    UCationChargeBondDipoleNew[CurrentSystem]+=UCationChargeBondDipoleTrial[iwalk];
    UHostBondDipoleBondDipoleNew[CurrentSystem]+=UHostBondDipoleBondDipoleTrial[iwalk];
    UAdsorbateBondDipoleBondDipoleNew[CurrentSystem]+=UAdsorbateBondDipoleBondDipoleTrial[iwalk];
    UCationBondDipoleBondDipoleNew[CurrentSystem]+=UCationBondDipoleBondDipoleTrial[iwalk];

    for(iu=0;iu<NumberOfBeadsToBePlaced;iu++)
    {
      j=BeadsToBePlaced[iu];

      // update the selected trial-position to the 'NewPosition'
      NewPosition[CurrentSystem][j]=TrialPositions[iwalk][j];

      // update the 'BeadsAlreadyPlaced'
      BeadsAlreadyPlaced[NumberOfBeadsAlreadyPlaced++]=j;

      // update the connectivity of the remainder of the molecule
      for(ip=0;ip<Components[CurrentComponent].NumberOfAtoms;ip++)
        MoleculeTodoConnectivity[j][ip]=FALSE;
    }
  } while(NumberOfBeadsAlreadyPlaced!=Components[CurrentComponent].NumberOfAtoms);
  
  return 0;
}

int RosenOld(void)
{
  int iu,ip,j,k;
  REAL weight;

  SetConnectivityMatrix();

  // loop until all atoms of the molecule are placed
  do
  {
    SetGrowingStatus();

    Interactions();

    // fill trialpositions of the beads that are already grown
    for(iu=0;iu<NumberOfTrialPositions;iu++)
      for(k=0;k<Components[CurrentComponent].NumberOfAtoms;k++)
        TrialPositions[iu][k]=OldPosition[k];

    for(iu=0;iu<NumberOfTrialPositions;iu++)
      RosenbluthTorsion[iu]=1.0;

    if(NumberOfPreviousBeads==0)
      GenerateTrialOrientationsSimpleSphere(TRUE);
    else
      GenerateTrialOrientationsMCScheme(TRUE);

    ComputeExternalEnergies();

    // the energies of the old configuration (trial-position 0) are not available when it overlaps
    if(Overlap[0]) OVERLAP=TRUE;

    if (OVERLAP) return 2;

    weight=ComputeNormalizedRosenbluthWeight(BoltzmannFactors,Overlap,NumberOfTrialPositions);
    RosenbluthOld*=weight*RosenbluthTorsion[0];

    UBondOld[CurrentSystem]+=UBondTrial[0];
    UUreyBradleyOld[CurrentSystem]+=UUreyBradleyTrial[0];
    UBendOld[CurrentSystem]+=UBendTrial[0];
    UBendBendOld[CurrentSystem]+=UBendBendTrial[0];
    UInversionBendOld[CurrentSystem]+=UInversionBendTrial[0];
    UTorsionOld[CurrentSystem]+=UTorsionTrial[0];
    UImproperTorsionOld[CurrentSystem]+=UImproperTorsionTrial[0];
    UBondBondOld[CurrentSystem]+=UBondBondTrial[0];
    UBondBendOld[CurrentSystem]+=UBondBendTrial[0];
    UBondTorsionOld[CurrentSystem]+=UBondTorsionTrial[0];
    UBendTorsionOld[CurrentSystem]+=UBendTorsionTrial[0];
    UIntraVDWOld[CurrentSystem]+=UIntraVDWTrial[0];
    UIntraChargeChargeOld[CurrentSystem]+=UIntraChargeChargeTrial[0];
    UIntraChargeBondDipoleOld[CurrentSystem]+=UIntraChargeBondDipoleTrial[0];
    UIntraBondDipoleBondDipoleOld[CurrentSystem]+=UIntraBondDipoleBondDipoleTrial[0];

    UHostVDWOld[CurrentSystem]+=UHostVDWTrial[0];
    UAdsorbateVDWOld[CurrentSystem]+=UAdsorbateVDWTrial[0];
    UCationVDWOld[CurrentSystem]+=UCationVDWTrial[0];
    UHostChargeChargeOld[CurrentSystem]+=UHostChargeChargeTrial[0];
    UAdsorbateChargeChargeOld[CurrentSystem]+=UAdsorbateChargeChargeTrial[0];
    UCationChargeChargeOld[CurrentSystem]+=UCationChargeChargeTrial[0];
    UHostChargeBondDipoleOld[CurrentSystem]+=UHostChargeBondDipoleTrial[0];
    UAdsorbateChargeBondDipoleOld[CurrentSystem]+=UAdsorbateChargeBondDipoleTrial[0];
    UCationChargeBondDipoleOld[CurrentSystem]+=UCationChargeBondDipoleTrial[0];
    UHostBondDipoleBondDipoleOld[CurrentSystem]+=UHostBondDipoleBondDipoleTrial[0];
    UAdsorbateBondDipoleBondDipoleOld[CurrentSystem]+=UAdsorbateBondDipoleBondDipoleTrial[0];
    UCationBondDipoleBondDipoleOld[CurrentSystem]+=UCationBondDipoleBondDipoleTrial[0];

    for(iu=0;iu<NumberOfBeadsToBePlaced;iu++)
    {
      j=BeadsToBePlaced[iu];
      BeadsAlreadyPlaced[NumberOfBeadsAlreadyPlaced++]=j;

      for(ip=0;ip<Components[CurrentComponent].NumberOfAtoms;ip++)
        MoleculeTodoConnectivity[j][ip]=FALSE;
    }
  }
  while(NumberOfBeadsAlreadyPlaced!=Components[CurrentComponent].NumberOfAtoms);

  return 0;
}

// whether the anisotropic-site correction can be nonzero for the current component
static int CurrentComponentHasAnisotropicSites(void)
{
  int k;

  for(k=0;k<Components[CurrentComponent].NumberOfAtoms;k++)
    if(PseudoAtoms[Components[CurrentComponent].Type[k]].AnisotropicCorrection) return TRUE;
  return FALSE;
}

REAL RetraceMolecule(int Iicode)
{
  int start,k,j;
  REAL UVDWCorrectionAdsorbate,UVDWCorrectionCation;
  REAL UVDWCorrectionFramework,UVDWCorrectionReplicasOld;
  REAL UChargeChargeCorrectionReplicasOld;

  UBondOld[CurrentSystem]=0.0;
  UBendOld[CurrentSystem]=0.0;
  UBendBendOld[CurrentSystem]=0.0;
  UInversionBendOld[CurrentSystem]=0.0;
  UUreyBradleyOld[CurrentSystem]=0.0;
  UTorsionOld[CurrentSystem]=0.0;
  UImproperTorsionOld[CurrentSystem]=0.0;
  UBondBondOld[CurrentSystem]=0.0;
  UBondBendOld[CurrentSystem]=0.0;
  UBondTorsionOld[CurrentSystem]=0.0;
  UBendTorsionOld[CurrentSystem]=0.0;
  UIntraVDWOld[CurrentSystem]=0.0;
  UIntraChargeChargeOld[CurrentSystem]=0.0;
  UIntraChargeBondDipoleOld[CurrentSystem]=0.0;
  UIntraBondDipoleBondDipoleOld[CurrentSystem]=0.0;

  UHostVDWOld[CurrentSystem]=0.0;
  UAdsorbateVDWOld[CurrentSystem]=0.0;
  UCationVDWOld[CurrentSystem]=0.0;
  UHostChargeChargeOld[CurrentSystem]=0.0;
  UAdsorbateChargeChargeOld[CurrentSystem]=0.0;
  UCationChargeChargeOld[CurrentSystem]=0.0;
  UHostChargeBondDipoleOld[CurrentSystem]=0.0;
  UAdsorbateChargeBondDipoleOld[CurrentSystem]=0.0;
  UCationChargeBondDipoleOld[CurrentSystem]=0.0;
  UHostBondDipoleBondDipoleOld[CurrentSystem]=0.0;
  UAdsorbateBondDipoleBondDipoleOld[CurrentSystem]=0.0;
  UCationBondDipoleBondDipoleOld[CurrentSystem]=0.0;
  
  RosenbluthOld=1.0;

  OVERLAP=FALSE;

  for(k=0;k<NumberOfTrialPositions;k++)
  {
    for(j=0;j<MaxNumberOfBeads;j++)
    {
      TrialPositions[k][j].x=0.0;
      TrialPositions[k][j].y=0.0;
      TrialPositions[k][j].z=0.0;
    }
  }

  start=Components[CurrentComponent].StartingBead;
  if (NumberOfBeadsAlreadyPlaced==0)
  {
    FirstBeadPosition=OldPosition[start];
    HandleFirstBead(Iicode);

    RosenbluthOld=RosenBluthFactorFirstBead;

    // the old configuration overlaps: no (valid) energies are available, the caller has to check 'OVERLAP'
    if(OVERLAP) return 0;

    UCationVDWOld[CurrentSystem]=EnergyCationVDWFirstBead;
    
    UAdsorbateVDWOld[CurrentSystem]=EnergyAdsorbateVDWFirstBead;
    UHostVDWOld[CurrentSystem]=EnergyHostVDWFirstBead;

    UCationChargeChargeOld[CurrentSystem]=EnergyCationChargeChargeFirstBead;
    UAdsorbateChargeChargeOld[CurrentSystem]=EnergyAdsorbateChargeChargeFirstBead;
    UHostChargeChargeOld[CurrentSystem]=EnergyHostChargeChargeFirstBead;

    UCationChargeBondDipoleOld[CurrentSystem]=EnergyCationChargeBondDipoleFirstBead;
    UAdsorbateChargeBondDipoleOld[CurrentSystem]=EnergyAdsorbateChargeBondDipoleFirstBead;
    UHostChargeBondDipoleOld[CurrentSystem]=EnergyHostChargeBondDipoleFirstBead;

    UCationBondDipoleBondDipoleOld[CurrentSystem]=0.0;
    UAdsorbateBondDipoleBondDipoleOld[CurrentSystem]=0.0;
    UHostBondDipoleBondDipoleOld[CurrentSystem]=0.0;

    NumberOfBeadsAlreadyPlaced=1;
    BeadsAlreadyPlaced[0]=start;
  }

  if(Components[CurrentComponent].NumberOfAtoms>1)
    RosenOld();

  // the old configuration overlaps: no (valid) energies are available, the caller has to check 'OVERLAP'
  if(OVERLAP) return 0;

  // calculate anisotropic sites
  CalculateAnisotropicTrialPositions(CurrentComponent,TrialPositions[0],TrialAnisotropicPositionRetrace);
  UVDWCorrectionFramework=CalculateFrameworkVDWEnergyCorrection(TrialPositions[0],TrialAnisotropicPositionRetrace,CFVDWScaling);
  // the anisotropic-site correction is only applied to the VDW interactions that are taken into account during the growth
  UVDWCorrectionAdsorbate=UVDWCorrectionCation=0.0;
  if(Components[CurrentComponent].ExtraFrameworkMolecule?(!OmitAdsorbateCationVDWInteractions):(!OmitAdsorbateAdsorbateVDWInteractions))
    UVDWCorrectionAdsorbate=CalculateInterVDWEnergyCorrectionAdsorbate(TrialPositions[0],TrialAnisotropicPositionRetrace,CurrentAdsorbateMolecule);
  if(Components[CurrentComponent].ExtraFrameworkMolecule?(!OmitCationCationVDWInteractions):(!OmitAdsorbateCationVDWInteractions))
    UVDWCorrectionCation=CalculateInterVDWEnergyCorrectionCation(TrialPositions[0],TrialAnisotropicPositionRetrace,CurrentCationMolecule);

  RosenbluthOld*=exp(-Beta[CurrentSystem]*(UVDWCorrectionFramework+UVDWCorrectionAdsorbate+UVDWCorrectionCation));

  // an overlap of the anisotropic sites is handled as an overlap of the beads during the growth: no valid energies
  if(CurrentComponentHasAnisotropicSites()&&
     ((!(UVDWCorrectionFramework<EnergyOverlapCriteria))||(!(UVDWCorrectionAdsorbate<EnergyOverlapCriteria))||
      (!(UVDWCorrectionCation<EnergyOverlapCriteria))||(!(RosenbluthOld>0.0))||(!isfinite(RosenbluthOld))))
  {
    OVERLAP=TRUE;
    return 0;
  }

  UHostVDWOld[CurrentSystem]+=UVDWCorrectionFramework;
  UAdsorbateVDWOld[CurrentSystem]+=UVDWCorrectionAdsorbate;
  UCationVDWOld[CurrentSystem]+=UVDWCorrectionCation;

  // correct for self-energy when using replica unit cells
  UVDWCorrectionReplicasOld=0.0;
  UChargeChargeCorrectionReplicasOld=0.0;
  if(Components[CurrentComponent].ExtraFrameworkMolecule)
  {
    UVDWCorrectionReplicasOld=CalculateInterVDWSelfEnergyCorrectionCationOld(CurrentCationMolecule);
    UChargeChargeCorrectionReplicasOld=CalculateInterChargeChargeSelfEnergyCorrectionCationOld(CurrentCationMolecule);
    UCationVDWOld[CurrentSystem]+=UVDWCorrectionReplicasOld;
    UCationChargeChargeOld[CurrentSystem]+=UChargeChargeCorrectionReplicasOld;
  }
  else
  {
    UVDWCorrectionReplicasOld=CalculateInterVDWSelfEnergyCorrectionAdsorbateOld(CurrentAdsorbateMolecule);
    UChargeChargeCorrectionReplicasOld=CalculateInterChargeChargeSelfEnergyCorrectionAdsorbateOld(CurrentAdsorbateMolecule);
    UAdsorbateVDWOld[CurrentSystem]+=UVDWCorrectionReplicasOld;
    UAdsorbateChargeChargeOld[CurrentSystem]+=UChargeChargeCorrectionReplicasOld;
  }
  // (for LJ-biasing the charge-charge part is included in the correction below, via 'U[Adsorbate/Cation]ChargeChargeOld')
  if(BiasingMethod==LJ_BIASING)
    RosenbluthOld*=exp(-Beta[CurrentSystem]*UVDWCorrectionReplicasOld);
  else
    RosenbluthOld*=exp(-Beta[CurrentSystem]*(UVDWCorrectionReplicasOld+UChargeChargeCorrectionReplicasOld));

  // replicas: the interaction of the charges of the molecule with the replicas of its own bond-dipoles
  // (skipped when the inter-molecular interactions are switched off, e.g. when growing a reservoir/ideal-gas molecule:
  //  the molecule-index is then not a valid molecule)
  if(UseReplicas[CurrentSystem]&&(!OmitInterMolecularInteractions))
  {
    REAL UChargeBondDipoleCorrectionReplicasOld;

    if(Components[CurrentComponent].ExtraFrameworkMolecule)
    {
      UChargeBondDipoleCorrectionReplicasOld=CalculateInterChargeBondDipoleSelfEnergyCorrectionCationOld(CurrentCationMolecule);
      UCationChargeBondDipoleOld[CurrentSystem]+=UChargeBondDipoleCorrectionReplicasOld;
    }
    else
    {
      UChargeBondDipoleCorrectionReplicasOld=CalculateInterChargeBondDipoleSelfEnergyCorrectionAdsorbateOld(CurrentAdsorbateMolecule);
      UAdsorbateChargeBondDipoleOld[CurrentSystem]+=UChargeBondDipoleCorrectionReplicasOld;
    }
    if(BiasingMethod!=LJ_BIASING)
      RosenbluthOld*=exp(-Beta[CurrentSystem]*UChargeBondDipoleCorrectionReplicasOld);
  }

  // replicas: the interaction of the bond-dipoles of the molecule with the replicas of its own bond-dipoles
  // (for LJ-biasing it is included in the correction below, via 'U[Adsorbate/Cation]BondDipoleBondDipoleOld')
  if(UseReplicas[CurrentSystem]&&(!OmitInterMolecularInteractions))
  {
    REAL UBondDipoleBondDipoleCorrectionReplicasOld;

    if(Components[CurrentComponent].ExtraFrameworkMolecule)
    {
      UBondDipoleBondDipoleCorrectionReplicasOld=CalculateInterBondDipoleBondDipoleSelfEnergyCorrectionCationOld(CurrentCationMolecule);
      UCationBondDipoleBondDipoleOld[CurrentSystem]+=UBondDipoleBondDipoleCorrectionReplicasOld;
    }
    else
    {
      UBondDipoleBondDipoleCorrectionReplicasOld=CalculateInterBondDipoleBondDipoleSelfEnergyCorrectionAdsorbateOld(CurrentAdsorbateMolecule);
      UAdsorbateBondDipoleBondDipoleOld[CurrentSystem]+=UBondDipoleBondDipoleCorrectionReplicasOld;
    }
    if(BiasingMethod!=LJ_BIASING)
      RosenbluthOld*=exp(-Beta[CurrentSystem]*UBondDipoleBondDipoleCorrectionReplicasOld);
  }

  // correction for certain cross-terms that can not be handled during the growth
  RosenbluthOld*=exp(-Beta[CurrentSystem]*(UBondBondOld[CurrentSystem]+UBondBendOld[CurrentSystem]));

  // biasing using only LJ requires a correction to the Rosenbluth weight aftwards
  if(BiasingMethod==LJ_BIASING)
  {
    RosenbluthOld*=exp(-Beta[CurrentSystem]*
            (UHostChargeChargeOld[CurrentSystem]+UAdsorbateChargeChargeOld[CurrentSystem]+UCationChargeChargeOld[CurrentSystem]+
             UHostChargeBondDipoleOld[CurrentSystem]+UAdsorbateChargeBondDipoleOld[CurrentSystem]+UCationChargeBondDipoleOld[CurrentSystem]+
             UHostBondDipoleBondDipoleOld[CurrentSystem]+UAdsorbateBondDipoleBondDipoleOld[CurrentSystem]+UCationBondDipoleBondDipoleOld[CurrentSystem]+
             UIntraChargeChargeOld[CurrentSystem]+UIntraChargeBondDipoleOld[CurrentSystem]+UIntraBondDipoleBondDipoleOld[CurrentSystem]));
  }


  return RosenbluthOld;
}

REAL GrowMolecule(int Iicode)
{
  int j,start;
  REAL UVDWCorrectionAdsorbate,UVDWCorrectionCation;
  REAL UVDWCorrectionFramework,UVDWCorrectionReplicasNew;
  REAL UChargeChargeCorrectionReplicasNew;

  UBondNew[CurrentSystem]=0.0;
  UBendNew[CurrentSystem]=0.0;
  UBendBendNew[CurrentSystem]=0.0;
  UInversionBendNew[CurrentSystem]=0.0;
  UUreyBradleyNew[CurrentSystem]=0.0;
  UTorsionNew[CurrentSystem]=0.0;
  UImproperTorsionNew[CurrentSystem]=0.0;
  UBondBondNew[CurrentSystem]=0.0;
  UBondBendNew[CurrentSystem]=0.0;
  UBondTorsionNew[CurrentSystem]=0.0;
  UBendTorsionNew[CurrentSystem]=0.0;
  UIntraVDWNew[CurrentSystem]=0.0;
  UIntraChargeChargeNew[CurrentSystem]=0.0;
  UIntraChargeBondDipoleNew[CurrentSystem]=0.0;
  UIntraBondDipoleBondDipoleNew[CurrentSystem]=0.0;

  UHostVDWNew[CurrentSystem]=0.0;
  UAdsorbateVDWNew[CurrentSystem]=0.0;
  UCationVDWNew[CurrentSystem]=0.0;
  UHostChargeChargeNew[CurrentSystem]=0.0;
  UAdsorbateChargeChargeNew[CurrentSystem]=0.0;
  UCationChargeChargeNew[CurrentSystem]=0.0;
  UHostChargeBondDipoleNew[CurrentSystem]=0.0;
  UAdsorbateChargeBondDipoleNew[CurrentSystem]=0.0;
  UCationChargeBondDipoleNew[CurrentSystem]=0.0;
  UHostBondDipoleBondDipoleNew[CurrentSystem]=0.0;
  UAdsorbateBondDipoleBondDipoleNew[CurrentSystem]=0.0;
  UCationBondDipoleBondDipoleNew[CurrentSystem]=0.0;

  RosenbluthNew=1.0;
  OVERLAP=FALSE;

  if(NumberOfBeadsAlreadyPlaced==0)
  {
    start=Components[CurrentComponent].StartingBead;
    if(Iicode==CBMC_PARTIAL_INSERTION)
      FirstBeadPosition=NewPosition[CurrentSystem][start];
    HandleFirstBead(Iicode);
    RosenbluthNew=RosenBluthFactorFirstBead;
    if(OVERLAP) return 0;


    UCationVDWNew[CurrentSystem]=EnergyCationVDWFirstBead;
    UAdsorbateVDWNew[CurrentSystem]=EnergyAdsorbateVDWFirstBead;
    UHostVDWNew[CurrentSystem]=EnergyHostVDWFirstBead;

    UCationChargeChargeNew[CurrentSystem]=EnergyCationChargeChargeFirstBead;
    UAdsorbateChargeChargeNew[CurrentSystem]=EnergyAdsorbateChargeChargeFirstBead;
    UHostChargeChargeNew[CurrentSystem]=EnergyHostChargeChargeFirstBead;

    UCationChargeBondDipoleNew[CurrentSystem]=EnergyCationChargeBondDipoleFirstBead;
    UAdsorbateChargeBondDipoleNew[CurrentSystem]=EnergyAdsorbateChargeBondDipoleFirstBead;
    UHostChargeBondDipoleNew[CurrentSystem]=EnergyHostChargeBondDipoleFirstBead;

    UCationBondDipoleBondDipoleNew[CurrentSystem]=0.0;
    UAdsorbateBondDipoleBondDipoleNew[CurrentSystem]=0.0;
    UHostBondDipoleBondDipoleNew[CurrentSystem]=0.0;

    NumberOfBeadsAlreadyPlaced=1;
    BeadsAlreadyPlaced[0]=start;
    NewPosition[CurrentSystem][BeadsAlreadyPlaced[0]]=FirstBeadPosition;
  }

  if(Components[CurrentComponent].NumberOfAtoms>1)
    Rosen();

  if (OVERLAP) return 0;

  // copy coordinates for small MC-scheme
  for(j=0;j<Components[CurrentComponent].NumberOfAtoms;j++)
  {
    Components[CurrentComponent].RMCMOL[j]=NewPosition[CurrentSystem][j];
    TrialPosition[CurrentSystem][j]=NewPosition[CurrentSystem][j];
  }

  // calculate anisotropic sites
  CalculateAnisotropicTrialPositions(CurrentComponent,TrialPosition[CurrentSystem],TrialAnisotropicPosition[CurrentSystem]);
  UVDWCorrectionFramework=CalculateFrameworkVDWEnergyCorrection(TrialPosition[CurrentSystem],TrialAnisotropicPosition[CurrentSystem],CFVDWScaling);
  // the anisotropic-site correction is only applied to the VDW interactions that are taken into account during the growth
  UVDWCorrectionAdsorbate=UVDWCorrectionCation=0.0;
  if(Components[CurrentComponent].ExtraFrameworkMolecule?(!OmitAdsorbateCationVDWInteractions):(!OmitAdsorbateAdsorbateVDWInteractions))
    UVDWCorrectionAdsorbate=CalculateInterVDWEnergyCorrectionAdsorbate(TrialPosition[CurrentSystem],TrialAnisotropicPosition[CurrentSystem],CurrentAdsorbateMolecule);
  if(Components[CurrentComponent].ExtraFrameworkMolecule?(!OmitCationCationVDWInteractions):(!OmitAdsorbateCationVDWInteractions))
    UVDWCorrectionCation=CalculateInterVDWEnergyCorrectionCation(TrialPosition[CurrentSystem],TrialAnisotropicPosition[CurrentSystem],CurrentCationMolecule);
  RosenbluthNew*=exp(-Beta[CurrentSystem]*(UVDWCorrectionFramework+UVDWCorrectionAdsorbate+UVDWCorrectionCation));

  // an overlap of the anisotropic sites is handled as an overlap of the beads during the growth (see 'Rosen')
  if(CurrentComponentHasAnisotropicSites()&&
     ((!(UVDWCorrectionFramework<EnergyOverlapCriteria))||(!(UVDWCorrectionAdsorbate<EnergyOverlapCriteria))||
      (!(UVDWCorrectionCation<EnergyOverlapCriteria))||(!(RosenbluthNew>=MinimumRosenbluthFactor))||(!isfinite(RosenbluthNew))))
  {
    OVERLAP=TRUE;
    return 0;
  }

  UHostVDWNew[CurrentSystem]+=UVDWCorrectionFramework;
  UAdsorbateVDWNew[CurrentSystem]+=UVDWCorrectionAdsorbate;
  UCationVDWNew[CurrentSystem]+=UVDWCorrectionCation;

  // correct for self-energy when using replica unit cells
  UVDWCorrectionReplicasNew=CalculateInterVDWSelfEnergyCorrectionNew();
  UChargeChargeCorrectionReplicasNew=CalculateInterChargeChargeSelfEnergyCorrectionNew();
  // (for LJ-biasing the charge-charge part is included in the correction below, via 'U[Adsorbate/Cation]ChargeChargeNew')
  if(BiasingMethod==LJ_BIASING)
    RosenbluthNew*=exp(-Beta[CurrentSystem]*UVDWCorrectionReplicasNew);
  else
    RosenbluthNew*=exp(-Beta[CurrentSystem]*(UVDWCorrectionReplicasNew+UChargeChargeCorrectionReplicasNew));
  if(Components[CurrentComponent].ExtraFrameworkMolecule)
  {
    UCationVDWNew[CurrentSystem]+=UVDWCorrectionReplicasNew;
    UCationChargeChargeNew[CurrentSystem]+=UChargeChargeCorrectionReplicasNew;
  }
  else
  {
    UAdsorbateVDWNew[CurrentSystem]+=UVDWCorrectionReplicasNew;
    UAdsorbateChargeChargeNew[CurrentSystem]+=UChargeChargeCorrectionReplicasNew;
  }

  // the old config can be used as a starting point
  Components[CurrentComponent].LMCMOL=TRUE;

  // replicas: the interaction of the charges of the molecule with the replicas of its own bond-dipoles
  if(Components[CurrentComponent].ExtraFrameworkMolecule)
  {
    UCationChargeBondDipoleNew[CurrentSystem]+=CalculateInterChargeBondDipoleSelfEnergyCorrectionNew(CurrentComponent);
    if(BiasingMethod!=LJ_BIASING)
      RosenbluthNew*=exp(-Beta[CurrentSystem]*CalculateInterChargeBondDipoleSelfEnergyCorrectionNew(CurrentComponent));
  }
  else
  {
    UAdsorbateChargeBondDipoleNew[CurrentSystem]+=CalculateInterChargeBondDipoleSelfEnergyCorrectionNew(CurrentComponent);
    if(BiasingMethod!=LJ_BIASING)
      RosenbluthNew*=exp(-Beta[CurrentSystem]*CalculateInterChargeBondDipoleSelfEnergyCorrectionNew(CurrentComponent));
  }

  // replicas: the interaction of the bond-dipoles of the molecule with the replicas of its own bond-dipoles
  // (for LJ-biasing it is included in the correction below, via 'U[Adsorbate/Cation]BondDipoleBondDipoleNew')
  if(Components[CurrentComponent].ExtraFrameworkMolecule)
  {
    UCationBondDipoleBondDipoleNew[CurrentSystem]+=CalculateInterBondDipoleBondDipoleSelfEnergyCorrectionNew(CurrentComponent);
    if(BiasingMethod!=LJ_BIASING)
      RosenbluthNew*=exp(-Beta[CurrentSystem]*CalculateInterBondDipoleBondDipoleSelfEnergyCorrectionNew(CurrentComponent));
  }
  else
  {
    UAdsorbateBondDipoleBondDipoleNew[CurrentSystem]+=CalculateInterBondDipoleBondDipoleSelfEnergyCorrectionNew(CurrentComponent);
    if(BiasingMethod!=LJ_BIASING)
      RosenbluthNew*=exp(-Beta[CurrentSystem]*CalculateInterBondDipoleBondDipoleSelfEnergyCorrectionNew(CurrentComponent));
  }

  // correction for certain cross-terms that can not be handled during the growth
  RosenbluthNew*=exp(-Beta[CurrentSystem]*(UBondBondNew[CurrentSystem]+UBondBendNew[CurrentSystem]));

  // biasing using only LJ requires a correction to the Rosenbluth weight aftwards
  if(BiasingMethod==LJ_BIASING)
  {
    RosenbluthNew*=exp(-Beta[CurrentSystem]*
            (UHostChargeChargeNew[CurrentSystem]+UAdsorbateChargeChargeNew[CurrentSystem]+UCationChargeChargeNew[CurrentSystem]+
             UHostChargeBondDipoleNew[CurrentSystem]+UAdsorbateChargeBondDipoleNew[CurrentSystem]+UCationChargeBondDipoleNew[CurrentSystem]+
             UHostBondDipoleBondDipoleNew[CurrentSystem]+UAdsorbateBondDipoleBondDipoleNew[CurrentSystem]+UCationBondDipoleBondDipoleNew[CurrentSystem]+
             UIntraChargeChargeNew[CurrentSystem]+UIntraChargeBondDipoleNew[CurrentSystem]+UIntraBondDipoleBondDipoleNew[CurrentSystem]));
  }

  return RosenbluthNew;
}



// Create reservoir ideal-gas particle of type 'CurrentComponent' with only intra-interactions
// Final positions for atoms 'i' are in 'NewPosition[CurrentSystem][i]'
void GrowReservoirMolecule(void)
{
  int GrowOverlap,RetraceOverlap;
  int j,k;
  REAL accepted,rejected;
  int step;
  int FrameworkModel;
  int OmitInterMolecularInteractionsStored;
  int OmitInterMolecularVDWInteractionsStored;
  int OmitInterMolecularCoulombInteractionsStored;
  int OmitAdsorbateAdsorbateVDWInteractionsStored;
  int OmitAdsorbateAdsorbateCoulombInteractionsStored;
  int OmitAdsorbateCationVDWInteractionsStored;
  int OmitAdsorbateCationCoulombInteractionsStored;
  int OmitCationCationVDWInteractionsStored;
  int OmitCationCationCoulombInteractionsStored;

  FrameworkModel=Framework[CurrentSystem].FrameworkModel;
  OmitInterMolecularInteractionsStored=OmitInterMolecularInteractions;
  OmitInterMolecularVDWInteractionsStored=OmitInterMolecularVDWInteractions;
  OmitInterMolecularCoulombInteractionsStored=OmitInterMolecularCoulombInteractions;
  OmitAdsorbateAdsorbateVDWInteractionsStored=OmitAdsorbateAdsorbateVDWInteractions;
  OmitAdsorbateAdsorbateCoulombInteractionsStored=OmitAdsorbateAdsorbateCoulombInteractions;
  OmitAdsorbateCationVDWInteractionsStored=OmitAdsorbateCationVDWInteractions;
  OmitAdsorbateCationCoulombInteractionsStored=OmitAdsorbateCationCoulombInteractions;
  OmitCationCationVDWInteractionsStored=OmitCationCationVDWInteractions;
  OmitCationCationCoulombInteractionsStored=OmitCationCationCoulombInteractions;

  Framework[CurrentSystem].FrameworkModel=NONE;
  OmitInterMolecularInteractions=TRUE;
  OmitInterMolecularVDWInteractions=TRUE;
  OmitInterMolecularCoulombInteractions=TRUE;
  OmitAdsorbateAdsorbateVDWInteractions=TRUE;
  OmitAdsorbateAdsorbateCoulombInteractions=TRUE;
  OmitAdsorbateCationVDWInteractions=TRUE;
  OmitAdsorbateCationCoulombInteractions=TRUE;
  OmitCationCationVDWInteractions=TRUE;
  OmitCationCationCoulombInteractions=TRUE;

  accepted=0.0;
  rejected=0.0;

  // grow an initial adsorbate with no external interactions
  for(j=0;j<MaxNumberOfBeads;j++)
  {
    CFVDWScaling[j]=0.0;
    CFChargeScaling[j]=0.0;
  }

  // generate initial NewPosition
  do
  {
    CurrentAdsorbateMolecule=NumberOfAdsorbateMolecules[CurrentSystem];
    CurrentCationMolecule=NumberOfCationMolecules[CurrentSystem];

    NumberOfBeadsAlreadyPlaced=0;
    RosenbluthNew=GrowMolecule(CBMC_INSERTION);
  }
  while(OVERLAP==TRUE);


  for(step=0;step<20;step++)   // a fixed number of steps (the acceptance is counted separately in 'accepted')
  {
    for(k=0;k<Components[CurrentComponent].NumberOfAtoms;k++)
      StoredPosition[k]=NewPosition[CurrentSystem][k];

    NumberOfBeadsAlreadyPlaced=0;
    RosenbluthNew=GrowMolecule(CBMC_INSERTION);
    GrowOverlap=OVERLAP;

    for(k=0;k<Components[CurrentComponent].NumberOfAtoms;k++)
      OldPosition[k]=StoredPosition[k];

    NumberOfBeadsAlreadyPlaced=0;
    RosenbluthOld=RetraceMolecule(CBMC_RETRACE_REINSERTION);
    RetraceOverlap=OVERLAP;

    // an overlapping new configuration is rejected (the Rosenbluth weights are not available then)
    if((!GrowOverlap)&&(RetraceOverlap||(RandomNumber()<RosenbluthNew/RosenbluthOld)))
    {
      accepted+=1.0;
    }
    else
    {
      rejected-=1.0;
      for(k=0;k<Components[CurrentComponent].NumberOfAtoms;k++)
        NewPosition[CurrentSystem][k]=StoredPosition[k];
    }
  }

  Framework[CurrentSystem].FrameworkModel=FrameworkModel;;
  OmitInterMolecularInteractions=OmitInterMolecularInteractionsStored;
  OmitInterMolecularVDWInteractions=OmitInterMolecularVDWInteractionsStored;
  OmitInterMolecularCoulombInteractions=OmitInterMolecularCoulombInteractionsStored;
  OmitAdsorbateAdsorbateVDWInteractions=OmitAdsorbateAdsorbateVDWInteractionsStored;
  OmitAdsorbateAdsorbateCoulombInteractions=OmitAdsorbateAdsorbateCoulombInteractionsStored;
  OmitAdsorbateCationVDWInteractions=OmitAdsorbateCationVDWInteractionsStored;
  OmitAdsorbateCationCoulombInteractions=OmitAdsorbateCationCoulombInteractionsStored;
  OmitCationCationVDWInteractions=OmitCationCationVDWInteractionsStored;
  OmitCationCationCoulombInteractions=OmitCationCationCoulombInteractionsStored;
}

// grow multiple reservoir particle and return positions in 'RXMCTrialAnisotropicPositions'
void GrowReservoirMolecules(int reaction)
{
  int GrowOverlap,RetraceOverlap;
  int j,k,n;
  REAL accepted,rejected;
  int step;
  int mol_index;
  int FrameworkModel;
  int OmitInterMolecularInteractionsStored;
  int OmitInterMolecularVDWInteractionsStored;
  int OmitInterMolecularCoulombInteractionsStored;
  int OmitAdsorbateAdsorbateVDWInteractionsStored;
  int OmitAdsorbateAdsorbateCoulombInteractionsStored;
  int OmitAdsorbateCationVDWInteractionsStored;
  int OmitAdsorbateCationCoulombInteractionsStored;
  int OmitCationCationVDWInteractionsStored;
  int OmitCationCationCoulombInteractionsStored;

  FrameworkModel=Framework[CurrentSystem].FrameworkModel;
  OmitInterMolecularInteractionsStored=OmitInterMolecularInteractions;
  OmitInterMolecularVDWInteractionsStored=OmitInterMolecularVDWInteractions;
  OmitInterMolecularCoulombInteractionsStored=OmitInterMolecularCoulombInteractions;
  OmitAdsorbateAdsorbateVDWInteractionsStored=OmitAdsorbateAdsorbateVDWInteractions;
  OmitAdsorbateAdsorbateCoulombInteractionsStored=OmitAdsorbateAdsorbateCoulombInteractions;
  OmitAdsorbateCationVDWInteractionsStored=OmitAdsorbateCationVDWInteractions;
  OmitAdsorbateCationCoulombInteractionsStored=OmitAdsorbateCationCoulombInteractions;
  OmitCationCationVDWInteractionsStored=OmitCationCationVDWInteractions;
  OmitCationCationCoulombInteractionsStored=OmitCationCationCoulombInteractions;

  Framework[CurrentSystem].FrameworkModel=NONE;
  OmitInterMolecularInteractions=TRUE;
  OmitInterMolecularVDWInteractions=TRUE;
  OmitInterMolecularCoulombInteractions=TRUE;
  OmitAdsorbateAdsorbateVDWInteractions=TRUE;
  OmitAdsorbateAdsorbateCoulombInteractions=TRUE;
  OmitAdsorbateCationVDWInteractions=TRUE;
  OmitAdsorbateCationCoulombInteractions=TRUE;
  OmitCationCationVDWInteractions=TRUE;
  OmitCationCationCoulombInteractions=TRUE;

  mol_index=0;
  for(CurrentComponent=0;CurrentComponent<NumberOfComponents;CurrentComponent++)
  {
    // grow an initial adsorbate with no external interactions
    for(j=0;j<MaxNumberOfBeads;j++)
    {
      CFVDWScaling[j]=0.0;
      CFChargeScaling[j]=0.0;
    }

    // generate initial NewPosition
    do
    {
      CurrentAdsorbateMolecule=NumberOfAdsorbateMolecules[CurrentSystem];
      CurrentCationMolecule=NumberOfCationMolecules[CurrentSystem];

      NumberOfBeadsAlreadyPlaced=0;
      RosenbluthNew=GrowMolecule(CBMC_INSERTION);
    }
    while(OVERLAP==TRUE);

    for(n=0;n<ProductsStoichiometry[reaction][CurrentComponent];n++)
    {
      accepted=0.0;
      rejected=0.0;

      for(step=0;step<20;step++)   // a fixed number of steps (the acceptance is counted separately in 'accepted')
      {
        for(k=0;k<Components[CurrentComponent].NumberOfAtoms;k++)
          StoredPosition[k]=NewPosition[CurrentSystem][k];

        NumberOfBeadsAlreadyPlaced=0;
        RosenbluthNew=GrowMolecule(CBMC_INSERTION);
        GrowOverlap=OVERLAP;

        for(k=0;k<Components[CurrentComponent].NumberOfAtoms;k++)
          OldPosition[k]=StoredPosition[k];

        NumberOfBeadsAlreadyPlaced=0;
        RosenbluthOld=RetraceMolecule(CBMC_RETRACE_REINSERTION);
        RetraceOverlap=OVERLAP;

        // an overlapping new configuration is rejected (the Rosenbluth weights are not available then)
        if((!GrowOverlap)&&(RetraceOverlap||(RandomNumber()<RosenbluthNew/RosenbluthOld)))
        {
          accepted+=1.0;
        }
        else
        {
          rejected-=1.0;
          for(k=0;k<Components[CurrentComponent].NumberOfAtoms;k++)
            NewPosition[CurrentSystem][k]=StoredPosition[k];
        }
      }

      for(k=0;k<Components[CurrentComponent].NumberOfAtoms;k++)
        RXMCTrialAnisotropicPositions[CurrentSystem][mol_index][k]=NewPosition[CurrentSystem][k];
      mol_index++;
    }
  }
  Framework[CurrentSystem].FrameworkModel=FrameworkModel;;
  OmitInterMolecularInteractions=OmitInterMolecularInteractionsStored;
  OmitInterMolecularVDWInteractions=OmitInterMolecularVDWInteractionsStored;
  OmitInterMolecularCoulombInteractions=OmitInterMolecularCoulombInteractionsStored;
  OmitAdsorbateAdsorbateVDWInteractions=OmitAdsorbateAdsorbateVDWInteractionsStored;
  OmitAdsorbateAdsorbateCoulombInteractions=OmitAdsorbateAdsorbateCoulombInteractionsStored;
  OmitAdsorbateCationVDWInteractions=OmitAdsorbateCationVDWInteractionsStored;
  OmitAdsorbateCationCoulombInteractions=OmitAdsorbateCationCoulombInteractionsStored;
  OmitCationCationVDWInteractions=OmitCationCationVDWInteractionsStored;
  OmitCationCationCoulombInteractions=OmitCationCationCoulombInteractionsStored;
}

// grow multiple reservoir particle and return positions in 'RXMCTrialAnisotropicPositions'
void GrowReservoirMolecules2(int reaction)
{
  int GrowOverlap,RetraceOverlap;
  int j,k,n;
  REAL accepted,rejected;
  int step;
  int mol_index;
  int FrameworkModel;
  int OmitInterMolecularInteractionsStored;
  int OmitInterMolecularVDWInteractionsStored;
  int OmitInterMolecularCoulombInteractionsStored;
  int OmitAdsorbateAdsorbateVDWInteractionsStored;
  int OmitAdsorbateAdsorbateCoulombInteractionsStored;
  int OmitAdsorbateCationVDWInteractionsStored;
  int OmitAdsorbateCationCoulombInteractionsStored;
  int OmitCationCationVDWInteractionsStored;
  int OmitCationCationCoulombInteractionsStored;

  FrameworkModel=Framework[CurrentSystem].FrameworkModel;
  OmitInterMolecularInteractionsStored=OmitInterMolecularInteractions;
  OmitInterMolecularVDWInteractionsStored=OmitInterMolecularVDWInteractions;
  OmitInterMolecularCoulombInteractionsStored=OmitInterMolecularCoulombInteractions;
  OmitAdsorbateAdsorbateVDWInteractionsStored=OmitAdsorbateAdsorbateVDWInteractions;
  OmitAdsorbateAdsorbateCoulombInteractionsStored=OmitAdsorbateAdsorbateCoulombInteractions;
  OmitAdsorbateCationVDWInteractionsStored=OmitAdsorbateCationVDWInteractions;
  OmitAdsorbateCationCoulombInteractionsStored=OmitAdsorbateCationCoulombInteractions;
  OmitCationCationVDWInteractionsStored=OmitCationCationVDWInteractions;
  OmitCationCationCoulombInteractionsStored=OmitCationCationCoulombInteractions;

  Framework[CurrentSystem].FrameworkModel=NONE;
  OmitInterMolecularInteractions=TRUE;
  OmitInterMolecularVDWInteractions=TRUE;
  OmitInterMolecularCoulombInteractions=TRUE;
  OmitAdsorbateAdsorbateVDWInteractions=TRUE;
  OmitAdsorbateAdsorbateCoulombInteractions=TRUE;
  OmitAdsorbateCationVDWInteractions=TRUE;
  OmitAdsorbateCationCoulombInteractions=TRUE;
  OmitCationCationVDWInteractions=TRUE;
  OmitCationCationCoulombInteractions=TRUE;

  mol_index=0;
  for(CurrentComponent=0;CurrentComponent<NumberOfComponents;CurrentComponent++)
  {
    // grow an initial adsorbate with no external interactions
    for(j=0;j<MaxNumberOfBeads;j++)
    {
      CFVDWScaling[j]=0.0;
      CFChargeScaling[j]=0.0;
    }

    // generate initial NewPosition
    do
    {
      CurrentAdsorbateMolecule=NumberOfAdsorbateMolecules[CurrentSystem];
      CurrentCationMolecule=NumberOfCationMolecules[CurrentSystem];

      NumberOfBeadsAlreadyPlaced=0;
      RosenbluthNew=GrowMolecule(CBMC_INSERTION);
    }
    while(OVERLAP==TRUE);

    for(n=0;n<ReactantsStoichiometry[reaction][CurrentComponent];n++)
    {
      accepted=0.0;
      rejected=0.0;

      for(step=0;step<20;step++)   // a fixed number of steps (the acceptance is counted separately in 'accepted')
      {
        for(k=0;k<Components[CurrentComponent].NumberOfAtoms;k++)
          StoredPosition[k]=NewPosition[CurrentSystem][k];

        NumberOfBeadsAlreadyPlaced=0;
        RosenbluthNew=GrowMolecule(CBMC_INSERTION);
        GrowOverlap=OVERLAP;

        for(k=0;k<Components[CurrentComponent].NumberOfAtoms;k++)
          OldPosition[k]=StoredPosition[k];

        NumberOfBeadsAlreadyPlaced=0;
        RosenbluthOld=RetraceMolecule(CBMC_RETRACE_REINSERTION);
        RetraceOverlap=OVERLAP;

        // an overlapping new configuration is rejected (the Rosenbluth weights are not available then)
        if((!GrowOverlap)&&(RetraceOverlap||(RandomNumber()<RosenbluthNew/RosenbluthOld)))
        {
          accepted+=1.0;
        }
        else
        {
          rejected-=1.0;
          for(k=0;k<Components[CurrentComponent].NumberOfAtoms;k++)
            NewPosition[CurrentSystem][k]=StoredPosition[k];
        }
      }

      for(k=0;k<Components[CurrentComponent].NumberOfAtoms;k++)
        RXMCTrialAnisotropicPositions[CurrentSystem][mol_index][k]=NewPosition[CurrentSystem][k];
      mol_index++;
    }
  }
  Framework[CurrentSystem].FrameworkModel=FrameworkModel;;
  OmitInterMolecularInteractions=OmitInterMolecularInteractionsStored;
  OmitInterMolecularVDWInteractions=OmitInterMolecularVDWInteractionsStored;
  OmitInterMolecularCoulombInteractions=OmitInterMolecularCoulombInteractionsStored;
  OmitAdsorbateAdsorbateVDWInteractions=OmitAdsorbateAdsorbateVDWInteractionsStored;
  OmitAdsorbateAdsorbateCoulombInteractions=OmitAdsorbateAdsorbateCoulombInteractionsStored;
  OmitAdsorbateCationVDWInteractions=OmitAdsorbateCationVDWInteractionsStored;
  OmitAdsorbateCationCoulombInteractions=OmitAdsorbateCationCoulombInteractionsStored;
  OmitCationCationVDWInteractions=OmitCationCationVDWInteractionsStored;
  OmitCationCationCoulombInteractions=OmitCationCationCoulombInteractionsStored;
}


// TRUE if any atom of the grown molecule is in a blocked pocket (the same check as the insertion moves)
static int BlockedPocketGrownMolecule(void)
{
  int j;

  for(j=0;j<Components[CurrentComponent].NumberOfAtoms;j++)
    if(BlockedPocket(NewPosition[CurrentSystem][j])) return TRUE;
  return FALSE;
}

void MakeInitialAdsorbate(void)
{
  int j,k;
  int StartingBead;
  POINT s;

  // grow an initial adsorbate with full interactions
  for(j=0;j<MaxNumberOfBeads;j++)
  {
    CFVDWScaling[j]=1.0;
    CFChargeScaling[j]=1.0;
  }

  do
  {
    for(k=0;k<NumberOfTrialPositions;k++)
    {
      for(j=0;j<MaxNumberOfBeads;j++)
      {
        TrialPositions[k][j].x=0.0;
        TrialPositions[k][j].y=0.0;
        TrialPositions[k][j].z=0.0;
      }
    }
    CurrentAdsorbateMolecule=NumberOfAdsorbateMolecules[CurrentSystem];
    CurrentCationMolecule=NumberOfCationMolecules[CurrentSystem];
    NumberOfBeadsAlreadyPlaced=0;
    StartingBead=Components[CurrentComponent].StartingBead;

    if(Components[CurrentComponent].RestrictMoves)
    {
      do
      {
        s.x=s.y=s.z=0.0;
        switch(Dimension)
        {
          case 3:
            s.z=RandomNumber();
          case 2:
            s.y=RandomNumber();
          case 1:
            s.x=RandomNumber();
            break;
        }
        NewPosition[CurrentSystem][StartingBead].x=Box[CurrentSystem].ax*s.x+Box[CurrentSystem].bx*s.y+Box[CurrentSystem].cx*s.z;
        NewPosition[CurrentSystem][StartingBead].y=Box[CurrentSystem].ay*s.x+Box[CurrentSystem].by*s.y+Box[CurrentSystem].cy*s.z;
        NewPosition[CurrentSystem][StartingBead].z=Box[CurrentSystem].az*s.x+Box[CurrentSystem].bz*s.y+Box[CurrentSystem].cz*s.z;
      } while(!ValidCartesianPoint(CurrentComponent,NewPosition[CurrentSystem][StartingBead]));
      GrowMolecule(CBMC_PARTIAL_INSERTION);
    }
    else GrowMolecule(CBMC_INSERTION);
  }
  while(OVERLAP==TRUE||BlockedPocketGrownMolecule());
  InsertAdsorbateMolecule();
}

void MakeInitialAdsorbates(int n,int type)
{
  int i;

  CurrentComponent=type;
  for(i=0;i<n;i++)
    MakeInitialAdsorbate();
}

void MakeInitialCation(void)
{
  int j,k;
  int StartingBead;
  POINT s;

  // grow an initial cations with full interactions
  for(j=0;j<MaxNumberOfBeads;j++)
  {
    CFVDWScaling[j]=1.0;
    CFChargeScaling[j]=1.0;
  }

  do
  {
    for(k=0;k<NumberOfTrialPositions;k++)
    {
      for(j=0;j<MaxNumberOfBeads;j++)
      {
        TrialPositions[k][j].x=0.0;
        TrialPositions[k][j].y=0.0;
        TrialPositions[k][j].z=0.0;
      }
    }
    CurrentCationMolecule=NumberOfCationMolecules[CurrentSystem];
    CurrentAdsorbateMolecule=NumberOfAdsorbateMolecules[CurrentSystem];
    NumberOfBeadsAlreadyPlaced=0;
    StartingBead=Components[CurrentComponent].StartingBead;

    if(Components[CurrentComponent].RestrictMoves)
    {
      do
      {
        s.x=s.y=s.z=0.0;
        switch(Dimension)
        {
          case 3:
            s.z=RandomNumber();
          case 2:
            s.y=RandomNumber();
          case 1:
            s.x=RandomNumber();
            break;
        }
        // convert to a the Cartesian position in the simulation box
        NewPosition[CurrentSystem][StartingBead].x=Box[CurrentSystem].ax*s.x+Box[CurrentSystem].bx*s.y+Box[CurrentSystem].cx*s.z;
        NewPosition[CurrentSystem][StartingBead].y=Box[CurrentSystem].ay*s.x+Box[CurrentSystem].by*s.y+Box[CurrentSystem].cy*s.z;
        NewPosition[CurrentSystem][StartingBead].z=Box[CurrentSystem].az*s.x+Box[CurrentSystem].bz*s.y+Box[CurrentSystem].cz*s.z;
      }
      while(!ValidCartesianPoint(CurrentComponent,NewPosition[CurrentSystem][StartingBead]));
      GrowMolecule(CBMC_PARTIAL_INSERTION);
    }
    else GrowMolecule(CBMC_INSERTION);
  }
  while(OVERLAP==TRUE||BlockedPocketGrownMolecule());

  InsertCationMolecule();
}

void MakeInitialCations(int n,int type)
{
  int i;

  CurrentComponent=type;
  for(i=0;i<n;i++)
    MakeInitialCation();
}

void RescaleMaximumRotationAnglesSmallMC(void)
{
  int i,j;
  REAL rm;

  // the maximum changes are only adjusted during the initialization and equilibration: adjusting them during the
  // production run (using the history of the run) violates detailed balance (as for the other moves)
  // during the production run only the statistics are accumulated (printed by 'PrintSmallMCAddStatistics')
  if((SimulationStage==PRODUCTION)||(SimulationStage==FINISHED))
  {
    for(i=0;i<NumberOfComponents;i++)
    {
      for(j=0;j<Components[i].NumberOfAtoms;j++)
      {
        Components[i].TotalCBMCChangeBondLengthAttempts[CurrentSystem][j]+=Components[i].CBMCChangeBondLengthAttempts[CurrentSystem][j];
        Components[i].TotalCBMCChangeBondLengthAccepted[CurrentSystem][j]+=Components[i].CBMCChangeBondLengthAccepted[CurrentSystem][j];
        Components[i].CBMCChangeBondLengthAttempts[CurrentSystem][j]=0.0;
        Components[i].CBMCChangeBondLengthAccepted[CurrentSystem][j]=0.0;
        Components[i].TotalCBMCChangeBendAngleAttempts[CurrentSystem][j]+=Components[i].CBMCChangeBendAngleAttempts[CurrentSystem][j];
        Components[i].TotalCBMCChangeBendAngleAccepted[CurrentSystem][j]+=Components[i].CBMCChangeBendAngleAccepted[CurrentSystem][j];
        Components[i].CBMCChangeBendAngleAttempts[CurrentSystem][j]=0.0;
        Components[i].CBMCChangeBendAngleAccepted[CurrentSystem][j]=0.0;
        Components[i].TotalCBMCRotationOnConeAttempts[CurrentSystem][j]+=Components[i].CBMCRotationOnConeAttempts[CurrentSystem][j];
        Components[i].TotalCBMCRotationOnConeAccepted[CurrentSystem][j]+=Components[i].CBMCRotationOnConeAccepted[CurrentSystem][j];
        Components[i].CBMCRotationOnConeAttempts[CurrentSystem][j]=0.0;
        Components[i].CBMCRotationOnConeAccepted[CurrentSystem][j]=0.0;
      }
    }
    return;
  }

  for(i=0;i<NumberOfComponents;i++)
  {
    for(j=0;j<Components[i].NumberOfAtoms;j++)
    {
      if(Components[i].CBMCChangeBondLengthAttempts[CurrentSystem][j]>5000.0)
      {
        rm=(1.0/TargetAccRatioSmallMCScheme)*Components[i].CBMCChangeBondLengthAccepted[CurrentSystem][j]/
           Components[i].CBMCChangeBondLengthAttempts[CurrentSystem][j];
        if (rm>2.0) rm=2.0;
        else if (rm<0.5) rm=0.5;
        Components[i].MaximumCBMCChangeBondLength[CurrentSystem][j]=rm*Components[i].MaximumCBMCChangeBondLength[CurrentSystem][j];
        Components[i].TotalCBMCChangeBondLengthAttempts[CurrentSystem][j]+=Components[i].CBMCChangeBondLengthAttempts[CurrentSystem][j];
        Components[i].TotalCBMCChangeBondLengthAccepted[CurrentSystem][j]+=Components[i].CBMCChangeBondLengthAccepted[CurrentSystem][j];
        Components[i].CBMCChangeBondLengthAttempts[CurrentSystem][j]=0.0;
        Components[i].CBMCChangeBondLengthAccepted[CurrentSystem][j]=0.0;
        if(Components[i].MaximumCBMCChangeBondLength[CurrentSystem][j]>0.5) Components[i].MaximumCBMCChangeBondLength[CurrentSystem][j]=0.5;
        if(Components[i].MaximumCBMCChangeBondLength[CurrentSystem][j]<0.01) Components[i].MaximumCBMCChangeBondLength[CurrentSystem][j]=0.01;
      }
    }

    for(j=0;j<Components[i].NumberOfAtoms;j++)
    {
      if(Components[i].CBMCChangeBendAngleAttempts[CurrentSystem][j]>5000.0)
      {
        rm=(1.0/TargetAccRatioSmallMCScheme)*Components[i].CBMCChangeBendAngleAccepted[CurrentSystem][j]/
           Components[i].CBMCChangeBendAngleAttempts[CurrentSystem][j];
        if (rm>2.0) rm=2.0;
        else if (rm<0.5) rm=0.5;
        Components[i].MaximumCBMCChangeBendAngle[CurrentSystem][j]=rm*Components[i].MaximumCBMCChangeBendAngle[CurrentSystem][j];
        Components[i].TotalCBMCChangeBendAngleAttempts[CurrentSystem][j]+=Components[i].CBMCChangeBendAngleAttempts[CurrentSystem][j];
        Components[i].TotalCBMCChangeBendAngleAccepted[CurrentSystem][j]+=Components[i].CBMCChangeBendAngleAccepted[CurrentSystem][j];
        Components[i].CBMCChangeBendAngleAttempts[CurrentSystem][j]=0.0;
        Components[i].CBMCChangeBendAngleAccepted[CurrentSystem][j]=0.0;
        if(Components[i].MaximumCBMCChangeBendAngle[CurrentSystem][j]>M_PI) Components[i].MaximumCBMCChangeBendAngle[CurrentSystem][j]=M_PI;
      }
    }

    for(j=0;j<Components[i].NumberOfAtoms;j++)
    {
      if(Components[i].CBMCRotationOnConeAttempts[CurrentSystem][j]>5000.0)
      {
        rm=(1.0/TargetAccRatioSmallMCScheme)*Components[i].CBMCRotationOnConeAccepted[CurrentSystem][j]/
           Components[i].CBMCRotationOnConeAttempts[CurrentSystem][j];
        if (rm>2.0) rm=2.0;
        else if(rm<0.5) rm=0.5;
        Components[i].MaximumCBMCRotationOnCone[CurrentSystem][j]=rm*Components[i].MaximumCBMCRotationOnCone[CurrentSystem][j];
        Components[i].TotalCBMCRotationOnConeAttempts[CurrentSystem][j]+=Components[i].CBMCRotationOnConeAttempts[CurrentSystem][j];
        Components[i].TotalCBMCRotationOnConeAccepted[CurrentSystem][j]+=Components[i].CBMCRotationOnConeAccepted[CurrentSystem][j];
        Components[i].CBMCRotationOnConeAttempts[CurrentSystem][j]=0.0;
        Components[i].CBMCRotationOnConeAccepted[CurrentSystem][j]=0.0;
        if(Components[i].MaximumCBMCRotationOnCone[CurrentSystem][j]>M_PI) Components[i].MaximumCBMCRotationOnCone[CurrentSystem][j]=M_PI;
      }
    }
  }
}

void InitializeSmallMCStatisticsAllSystems(void)
{
  int i,j,k;

  for(i=0;i<NumberOfComponents;i++)
    for(j=0;j<Components[i].NumberOfAtoms;j++)
      for(k=0;k<NumberOfSystems;k++)
      {
        Components[i].TotalCBMCChangeBondLengthAttempts[k][j]=0.0;
        Components[i].TotalCBMCChangeBondLengthAccepted[k][j]=0.0;
        Components[i].TotalCBMCChangeBendAngleAttempts[k][j]=0.0;
        Components[i].TotalCBMCChangeBendAngleAccepted[k][j]=0.0;
        Components[i].TotalCBMCRotationOnConeAttempts[k][j]=0.0;
        Components[i].TotalCBMCRotationOnConeAccepted[k][j]=0.0;
        Components[i].CBMCChangeBondLengthAttempts[k][j]=0.0;
        Components[i].CBMCChangeBondLengthAccepted[k][j]=0.0;
        Components[i].CBMCChangeBendAngleAttempts[k][j]=0.0;
        Components[i].CBMCChangeBendAngleAccepted[k][j]=0.0;
        Components[i].CBMCRotationOnConeAttempts[k][j]=0.0;
        Components[i].CBMCRotationOnConeAccepted[k][j]=0.0;
      }
}

void PrintSmallMCAddStatistics(FILE *FilePtr)
{
  int i,j;
  REAL LengthChangeAcceptance;
  REAL BendAngleChangeAcceptance;
  REAL RotationOnConeChangeAcceptance;

  fprintf(FilePtr,"Performance of the small-MC scheme\n");
  fprintf(FilePtr,"==================================\n");
  fprintf(FilePtr,"\n");
  for(i=0;i<NumberOfComponents;i++)
  {
    fprintf(FilePtr,"Component %d [%s]\n",i,Components[i].Name);
    fprintf(FilePtr,"----------------------------------------------\n");
    for(j=0;j<Components[i].NumberOfAtoms;j++)
    {
      if(Components[i].TotalCBMCChangeBondLengthAttempts[CurrentSystem][j]>0.5)
        LengthChangeAcceptance=100.0*Components[i].TotalCBMCChangeBondLengthAccepted[CurrentSystem][j]/Components[i].TotalCBMCChangeBondLengthAttempts[CurrentSystem][j];
      else
        LengthChangeAcceptance=0.0;

      if(Components[i].TotalCBMCChangeBendAngleAttempts[CurrentSystem][j]>0.5)
        BendAngleChangeAcceptance=100.0*Components[i].TotalCBMCChangeBendAngleAccepted[CurrentSystem][j]/Components[i].TotalCBMCChangeBendAngleAttempts[CurrentSystem][j];
      else
        BendAngleChangeAcceptance=0.0;

      if(Components[i].TotalCBMCRotationOnConeAttempts[CurrentSystem][j]>0.5)
        RotationOnConeChangeAcceptance=100.0*Components[i].TotalCBMCRotationOnConeAccepted[CurrentSystem][j]/Components[i].TotalCBMCRotationOnConeAttempts[CurrentSystem][j];
      else
        RotationOnConeChangeAcceptance=0.0;

      fprintf(FilePtr,"Bead: %d\n",j);
      if(Components[i].Connectivity[j]>0)
      {
        fprintf(FilePtr,"\tmaximum bond length change          : %lf\n",(double)Components[i].MaximumCBMCChangeBondLength[CurrentSystem][j]);
        fprintf(FilePtr,"\tbond length change acceptence       : %lf [%%]\n",(double)LengthChangeAcceptance);
      }
      if(Components[i].Connectivity[j]>=2)
      {
        fprintf(FilePtr,"\tmaximum change bend angle           : %lf\n",(double)Components[i].MaximumCBMCChangeBendAngle[CurrentSystem][j]);
        fprintf(FilePtr,"\tchange bend angle acceptence        : %lf [%%]\n",(double)BendAngleChangeAcceptance);
      }
      if(Components[i].Connectivity[j]>2)
      {
        fprintf(FilePtr,"\tmaximum rotation on a cone angle    : %lf\n",(double)Components[i].MaximumCBMCRotationOnCone[CurrentSystem][j]);
        fprintf(FilePtr,"\trotation on a cone angle acceptence : %lf [%%]\n",(double)RotationOnConeChangeAcceptance);
      }
      fprintf(FilePtr,"\n");
    }
  }
  fprintf(FilePtr,"\n\n");
}

static int versionNumber=1;

void WriteRestartCBMC(FILE *FilePtr)
{
  REAL Check;

  fwrite(&versionNumber,sizeof(int),1,FilePtr);
  fwrite(&BiasingMethod,sizeof(BiasingMethod),1,FilePtr);
  fwrite(&NumberOfTrialPositions,sizeof(NumberOfTrialPositions),1,FilePtr);
  fwrite(&NumberOfTrialPositionsForTheFirstBead,sizeof(NumberOfTrialPositionsForTheFirstBead),1,FilePtr);
  fwrite(&NumberOfTrialMovesPerOpenBead,sizeof(NumberOfTrialMovesPerOpenBead),1,FilePtr);
  fwrite(&NumberOfTrialPositionsTorsion,sizeof(NumberOfTrialPositionsTorsion),1,FilePtr);

  fwrite(&NumberOfTrialPositionsReinsertion,sizeof(NumberOfTrialPositionsReinsertion),1,FilePtr);
  fwrite(&NumberOfTrialPositionsPartialReinsertion,sizeof(NumberOfTrialPositionsPartialReinsertion),1,FilePtr);
  fwrite(&NumberOfTrialPositionsIdentityChange,sizeof(NumberOfTrialPositionsIdentityChange),1,FilePtr);
  fwrite(&NumberOfTrialPositionsGibbs,sizeof(NumberOfTrialPositionsGibbs),1,FilePtr);
  fwrite(&NumberOfTrialPositionsSwap,sizeof(NumberOfTrialPositionsSwap),1,FilePtr);
  fwrite(&NumberOfTrialPositionsWidom,sizeof(NumberOfTrialPositionsWidom),1,FilePtr);

  fwrite(&NumberOfTrialPositionsForTheFirstBeadReinsertion,sizeof(NumberOfTrialPositionsForTheFirstBeadReinsertion),1,FilePtr);
  fwrite(&NumberOfTrialPositionsForTheFirstBeadPartialReinsertion,sizeof(NumberOfTrialPositionsForTheFirstBeadPartialReinsertion),1,FilePtr);
  fwrite(&NumberOfTrialPositionsForTheFirstBeadIdentityChange,sizeof(NumberOfTrialPositionsForTheFirstBeadIdentityChange),1,FilePtr);
  fwrite(&NumberOfTrialPositionsForTheFirstBeadGibbs,sizeof(NumberOfTrialPositionsForTheFirstBeadGibbs),1,FilePtr);
  fwrite(&NumberOfTrialPositionsForTheFirstBeadSwap,sizeof(NumberOfTrialPositionsForTheFirstBeadSwap),1,FilePtr);
  fwrite(&NumberOfTrialPositionsForTheFirstBeadWidom,sizeof(NumberOfTrialPositionsForTheFirstBeadWidom),1,FilePtr);

  fwrite(&TargetAccRatioSmallMCScheme,sizeof(TargetAccRatioSmallMCScheme),1,FilePtr);
  fwrite(&EnergyOverlapCriteria,sizeof(EnergyOverlapCriteria),1,FilePtr);
  fwrite(&MinimumRosenbluthFactor,sizeof(MinimumRosenbluthFactor),1,FilePtr);

  fwrite(&MaxNumberOfBeads,sizeof(int),1,FilePtr);
  fwrite(&MaxNumberOfBonds,sizeof(int),1,FilePtr);
  fwrite(&MaxNumberOfBondDipoles,sizeof(int),1,FilePtr);
  fwrite(&MaxNumberOfBends,sizeof(int),1,FilePtr);
  fwrite(&MaxNumberOfBendBends,sizeof(int),1,FilePtr);
  fwrite(&MaxNumberOfInversionBends,sizeof(int),1,FilePtr);
  fwrite(&MaxNumberOfUreyBradleys,sizeof(int),1,FilePtr);
  fwrite(&MaxNumberOfTorsions,sizeof(int),1,FilePtr);
  fwrite(&MaxNumberOfImproperTorsions,sizeof(int),1,FilePtr);
  fwrite(&MaxNumberOfBondBonds,sizeof(int),1,FilePtr);
  fwrite(&MaxNumberOfBondBends,sizeof(int),1,FilePtr);
  fwrite(&MaxNumberOfBondTorsions,sizeof(int),1,FilePtr);
  fwrite(&MaxNumberOfBendTorsions,sizeof(int),1,FilePtr);
  fwrite(&MaxNumberOfIntraVDW,sizeof(int),1,FilePtr);
  fwrite(&MaxNumberOfIntraChargeCharge,sizeof(int),1,FilePtr);
  fwrite(&MaxNumberOfIntraChargeBondDipole,sizeof(int),1,FilePtr);
  fwrite(&MaxNumberOfIntraBondDipoleBondDipole,sizeof(int),1,FilePtr);

  Check=123456789.0;
  fwrite(&Check,1,sizeof(REAL),FilePtr);
}

void AllocateCBMCMemory(void)
{
  int i;
  int MaxNumberOfIntraMolecularInteractions,MaxTrial;

  MaxNumberOfTrialPositions=NumberOfTrialPositions;
  if(NumberOfTrialPositionsReinsertion>MaxNumberOfTrialPositions) MaxNumberOfTrialPositions=NumberOfTrialPositionsReinsertion;
  if(NumberOfTrialPositionsPartialReinsertion>MaxNumberOfTrialPositions) MaxNumberOfTrialPositions=NumberOfTrialPositionsPartialReinsertion;
  if(NumberOfTrialPositionsIdentityChange>MaxNumberOfTrialPositions) MaxNumberOfTrialPositions=NumberOfTrialPositionsIdentityChange;
  if(NumberOfTrialPositionsGibbs>MaxNumberOfTrialPositions) MaxNumberOfTrialPositions=NumberOfTrialPositionsGibbs;
  if(NumberOfTrialPositionsSwap>MaxNumberOfTrialPositions) MaxNumberOfTrialPositions=NumberOfTrialPositionsSwap;
  if(NumberOfTrialPositionsWidom>MaxNumberOfTrialPositions) MaxNumberOfTrialPositions=NumberOfTrialPositionsWidom;

  MaxNumberOfTrialPositionsForTheFirstBead=NumberOfTrialPositionsForTheFirstBead;
  if(NumberOfTrialPositionsForTheFirstBeadReinsertion>MaxNumberOfTrialPositionsForTheFirstBead) MaxNumberOfTrialPositionsForTheFirstBead=NumberOfTrialPositionsForTheFirstBeadReinsertion;
  if(NumberOfTrialPositionsForTheFirstBeadPartialReinsertion>MaxNumberOfTrialPositionsForTheFirstBead) MaxNumberOfTrialPositionsForTheFirstBead=NumberOfTrialPositionsForTheFirstBeadPartialReinsertion;
  if(NumberOfTrialPositionsForTheFirstBeadIdentityChange>MaxNumberOfTrialPositionsForTheFirstBead) MaxNumberOfTrialPositionsForTheFirstBead=NumberOfTrialPositionsForTheFirstBeadIdentityChange;
  if(NumberOfTrialPositionsForTheFirstBeadGibbs>MaxNumberOfTrialPositionsForTheFirstBead) MaxNumberOfTrialPositionsForTheFirstBead=NumberOfTrialPositionsForTheFirstBeadGibbs;
  if(NumberOfTrialPositionsForTheFirstBeadSwap>MaxNumberOfTrialPositionsForTheFirstBead) MaxNumberOfTrialPositionsForTheFirstBead=NumberOfTrialPositionsForTheFirstBeadSwap;
  if(NumberOfTrialPositionsForTheFirstBeadWidom>MaxNumberOfTrialPositionsForTheFirstBead) MaxNumberOfTrialPositionsForTheFirstBead=NumberOfTrialPositionsForTheFirstBeadWidom;

  MaxTrial=MAX3(MaxNumberOfTrialPositions,NumberOfTrialPositionsTorsion,MaxNumberOfTrialPositionsForTheFirstBead);

  RosenbluthTorsion=(REAL*)calloc(MaxTrial,sizeof(REAL));

  BeadsToBePlaced=(int*)calloc(MaxNumberOfBeads,sizeof(int));
  BeadsAlreadyPlaced=(int*)calloc(MaxNumberOfBeads,sizeof(int));

  NumberOfBranchAtoms=(int*)calloc(MaxNumberOfBeads,sizeof(int));
  BranchAtoms=(int**)calloc(MaxNumberOfBeads,sizeof(int*));
  for(i=0;i<MaxNumberOfBeads;i++)
    BranchAtoms[i]=(int*)calloc(MaxNumberOfBeads,sizeof(int));

  StoredPosition=(VECTOR*)calloc(MaxNumberOfBeads,sizeof(VECTOR));
  OldPosition=(VECTOR*)calloc(MaxNumberOfBeads,sizeof(VECTOR));

  NewPosition=(VECTOR**)calloc(NumberOfSystems,sizeof(VECTOR*));
  NewVelocity=(VECTOR**)calloc(NumberOfSystems,sizeof(VECTOR*));
  NewForce=(VECTOR**)calloc(NumberOfSystems,sizeof(VECTOR*));

  for(i=0;i<NumberOfSystems;i++)
  {
    NewPosition[i]=(VECTOR*)calloc(MaxNumberOfBeads,sizeof(VECTOR));
    NewVelocity[i]=(VECTOR*)calloc(MaxNumberOfBeads,sizeof(VECTOR));
    NewForce[i]=(VECTOR*)calloc(MaxNumberOfBeads,sizeof(VECTOR));
  }

  TrialAnisotropicPositionRetrace=(VECTOR*)calloc(MaxNumberOfBeads,sizeof(VECTOR));
  CFVDWScaling=(REAL*)calloc(MaxNumberOfBeads,sizeof(REAL));
  CFChargeScaling=(REAL*)calloc(MaxNumberOfBeads,sizeof(REAL));

  CFVDWScalingRXMC=(REAL**)calloc(80,sizeof(REAL*));
  CFChargeScalingRXMC=(REAL**)calloc(80,sizeof(REAL*));
  for(i=0;i<80;i++)
  {
    CFVDWScalingRXMC[i]=(REAL*)calloc(MaxNumberOfBeads+200,sizeof(REAL));
    CFChargeScalingRXMC[i]=(REAL*)calloc(MaxNumberOfBeads+200,sizeof(REAL));
  }


  TrialPositions=(VECTOR**)calloc(MaxNumberOfTrialPositions,sizeof(VECTOR*));
  for(i=0;i<MaxNumberOfTrialPositions;i++)
    TrialPositions[i]=(VECTOR*)calloc(MaxNumberOfBeads,sizeof(VECTOR));

  BoltzmannFactors=(REAL*)calloc(MaxTrial,sizeof(REAL));
  Overlap=(int*)calloc(MaxTrial,sizeof(int));
  ShiftedBoltzmannFactors=(REAL*)calloc(MaxTrial,sizeof(REAL));

  Trial=(VECTOR*)calloc(MaxTrial,sizeof(VECTOR));

  EnergiesHostVDW=(REAL*)calloc(MaxTrial,sizeof(REAL));
  EnergiesAdsorbateVDW=(REAL*)calloc(MaxTrial,sizeof(REAL));
  EnergiesCationVDW=(REAL*)calloc(MaxTrial,sizeof(REAL));
  EnergiesHostChargeCharge=(REAL*)calloc(MaxTrial,sizeof(REAL));
  EnergiesAdsorbateChargeCharge=(REAL*)calloc(MaxTrial,sizeof(REAL));
  EnergiesCationChargeCharge=(REAL*)calloc(MaxTrial,sizeof(REAL));
  EnergiesHostChargeBondDipole=(REAL*)calloc(MaxTrial,sizeof(REAL));
  EnergiesAdsorbateChargeBondDipole=(REAL*)calloc(MaxTrial,sizeof(REAL));
  EnergiesCationChargeBondDipole=(REAL*)calloc(MaxTrial,sizeof(REAL));
  EnergiesHostChargePermanentDipole=(REAL*)calloc(MaxTrial,sizeof(REAL));
  EnergiesAdsorbateChargePermanentDipole=(REAL*)calloc(MaxTrial,sizeof(REAL));
  EnergiesCationChargePermanentDipole=(REAL*)calloc(MaxTrial,sizeof(REAL));
  EnergiesHostBondDipoleBondDipole=(REAL*)calloc(MaxTrial,sizeof(REAL));
  EnergiesAdsorbateBondDipoleBondDipole=(REAL*)calloc(MaxTrial,sizeof(REAL));
  EnergiesCationBondDipoleBondDipole=(REAL*)calloc(MaxTrial,sizeof(REAL));
  EnergiesHostBondDipolePermanentDipole=(REAL*)calloc(MaxTrial,sizeof(REAL));
  EnergiesAdsorbateBondDipolePermanentDipole=(REAL*)calloc(MaxTrial,sizeof(REAL));
  EnergiesCationBondDipolePermanentDipole=(REAL*)calloc(MaxTrial,sizeof(REAL));
  EnergiesHostPermanentDipolePermanentDipole=(REAL*)calloc(MaxTrial,sizeof(REAL));
  EnergiesAdsorbatePermanentDipolePermanentDipole=(REAL*)calloc(MaxTrial,sizeof(REAL));
  EnergiesCationPermanentDipolePermanentDipole=(REAL*)calloc(MaxTrial,sizeof(REAL));

  BoolToBePlaced=(int*)calloc(MaxNumberOfBeads,sizeof(int));
  BoolAlreadyPlacedOrToBePlaced=(int*)calloc(MaxNumberOfBeads,sizeof(int));

  bond_length=(REAL*)calloc(MaxNumberOfBeads,sizeof(REAL));
  cord=(VECTOR*)calloc(MaxNumberOfBeads,sizeof(VECTOR));
  store=(VECTOR*)calloc(MaxNumberOfBeads,sizeof(VECTOR));
  angle=(REAL*)calloc(MaxTrial,sizeof(REAL));
  perpen=(VECTOR*)calloc(MaxNumberOfBeads,sizeof(VECTOR));

  // 'beadn' and 'PossibleCurrentBeads' hold one entry per bond between a placed and a not yet placed atom:
  // for molecules with rings or cages the number of bonds can exceed the number of atoms
  {
    int comp,MaxNumberOfBondsOrBeads=MaxNumberOfBeads;

    for(comp=0;comp<NumberOfComponents;comp++)
      MaxNumberOfBondsOrBeads=MAX2(MaxNumberOfBondsOrBeads,Components[comp].NumberOfBonds);
    beadn=(int*)calloc(MaxNumberOfBondsOrBeads,sizeof(int));
    PossibleCurrentBeads=(int*)calloc(MaxNumberOfBondsOrBeads,sizeof(int));
  }
  MoleculeTodoConnectivity=(int**)calloc(MaxNumberOfBeads,sizeof(int*));
  MoleculeConnectivity=(int**)calloc(MaxNumberOfBeads,sizeof(int*));
  for(i=0;i<MaxNumberOfBeads;i++)
  {
    MoleculeTodoConnectivity[i]=(int*)calloc(MaxNumberOfBeads,sizeof(int));
    MoleculeConnectivity[i]=(int*)calloc(MaxNumberOfBeads,sizeof(int));
  }

  MaxNumberOfIntraMolecularInteractions=0;
  if(MaxNumberOfBonds>MaxNumberOfIntraMolecularInteractions) MaxNumberOfIntraMolecularInteractions=MaxNumberOfBonds;
  if(MaxNumberOfBondDipoles>MaxNumberOfIntraMolecularInteractions) MaxNumberOfIntraMolecularInteractions=MaxNumberOfBondDipoles;
  if(MaxNumberOfBends>MaxNumberOfIntraMolecularInteractions) MaxNumberOfIntraMolecularInteractions=MaxNumberOfBends;
  if(MaxNumberOfBendBends>MaxNumberOfIntraMolecularInteractions) MaxNumberOfIntraMolecularInteractions=MaxNumberOfBendBends;
  if(MaxNumberOfUreyBradleys>MaxNumberOfIntraMolecularInteractions) MaxNumberOfIntraMolecularInteractions=MaxNumberOfUreyBradleys;
  if(MaxNumberOfInversionBends>MaxNumberOfIntraMolecularInteractions) MaxNumberOfIntraMolecularInteractions=MaxNumberOfInversionBends;
  if(MaxNumberOfTorsions>MaxNumberOfIntraMolecularInteractions) MaxNumberOfIntraMolecularInteractions=MaxNumberOfTorsions;
  if(MaxNumberOfImproperTorsions>MaxNumberOfIntraMolecularInteractions) MaxNumberOfIntraMolecularInteractions=MaxNumberOfImproperTorsions;
  if(MaxNumberOfBondBonds>MaxNumberOfIntraMolecularInteractions) MaxNumberOfIntraMolecularInteractions=MaxNumberOfBondBonds;
  if(MaxNumberOfBondBends>MaxNumberOfIntraMolecularInteractions) MaxNumberOfIntraMolecularInteractions=MaxNumberOfBondBends;
  if(MaxNumberOfBondTorsions>MaxNumberOfIntraMolecularInteractions) MaxNumberOfIntraMolecularInteractions=MaxNumberOfBondTorsions;
  if(MaxNumberOfBendTorsions>MaxNumberOfIntraMolecularInteractions) MaxNumberOfIntraMolecularInteractions=MaxNumberOfBendTorsions;

  enbend=(REAL*)calloc(MaxNumberOfIntraMolecularInteractions,sizeof(REAL));
  eobend=(REAL*)calloc(MaxNumberOfIntraMolecularInteractions,sizeof(REAL));
  enbendbend=(REAL*)calloc(MaxNumberOfIntraMolecularInteractions,sizeof(REAL));
  eobendbend=(REAL*)calloc(MaxNumberOfIntraMolecularInteractions,sizeof(REAL));
  enbond=(REAL*)calloc(MaxNumberOfIntraMolecularInteractions,sizeof(REAL));
  eobond=(REAL*)calloc(MaxNumberOfIntraMolecularInteractions,sizeof(REAL));
  enureybradley=(REAL*)calloc(MaxNumberOfIntraMolecularInteractions,sizeof(REAL));
  eoureybradley=(REAL*)calloc(MaxNumberOfIntraMolecularInteractions,sizeof(REAL));
  eninversionbend=(REAL*)calloc(MaxNumberOfIntraMolecularInteractions,sizeof(REAL));
  eoinversionbend=(REAL*)calloc(MaxNumberOfIntraMolecularInteractions,sizeof(REAL));
  enimpropertorsion=(REAL*)calloc(MaxNumberOfIntraMolecularInteractions,sizeof(REAL));
  eoimpropertorsion=(REAL*)calloc(MaxNumberOfIntraMolecularInteractions,sizeof(REAL));

  Bonds=(int*)calloc(MaxNumberOfBonds,sizeof(int));
  BondDipoles=(int*)calloc(MaxNumberOfBondDipoles,sizeof(int));
  Bends=(int*)calloc(MaxNumberOfBends,sizeof(int));
  BendBends=(int*)calloc(MaxNumberOfBendBends,sizeof(int));
  UreyBradleys=(int*)calloc(MaxNumberOfUreyBradleys,sizeof(int));
  InversionBends=(int*)calloc(MaxNumberOfInversionBends,sizeof(int));
  Torsions=(int*)calloc(MaxNumberOfTorsions,sizeof(int));
  ImproperTorsions=(int*)calloc(MaxNumberOfImproperTorsions,sizeof(int));
  BondBonds=(int*)calloc(MaxNumberOfBondBonds,sizeof(int));
  BondBends=(int*)calloc(MaxNumberOfBondBends,sizeof(int));
  BondTorsions=(int*)calloc(MaxNumberOfBondTorsions,sizeof(int));
  BendTorsions=(int*)calloc(MaxNumberOfBendTorsions,sizeof(int));
  VDW=(int*)calloc(MaxNumberOfIntraVDW,sizeof(int));
  IntraChargeCharge=(int*)calloc(MaxNumberOfIntraChargeCharge,sizeof(int));
  IntraChargeBondDipole=(int*)calloc(MaxNumberOfIntraChargeBondDipole,sizeof(int));
  IntraBondDipoleBondDipole=(int*)calloc(MaxNumberOfIntraBondDipoleBondDipole,sizeof(int));

  // grow energies
  UBondNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UBendNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UBendBendNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UUreyBradleyNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UInversionBendNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UTorsionNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UImproperTorsionNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UBondBondNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UBondBendNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UBondTorsionNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UBendTorsionNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UIntraVDWNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UIntraChargeChargeNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UIntraChargeBondDipoleNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UIntraBondDipoleBondDipoleNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));

  UAdsorbateVDWNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UCationVDWNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UHostVDWNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UAdsorbateChargeChargeNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UCationChargeChargeNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UHostChargeChargeNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UAdsorbateChargeBondDipoleNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UCationChargeBondDipoleNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UHostChargeBondDipoleNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UAdsorbateChargePermanentDipoleNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UCationChargePermanentDipoleNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UHostChargePermanentDipoleNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UAdsorbateBondDipoleBondDipoleNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UCationBondDipoleBondDipoleNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UHostBondDipoleBondDipoleNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UAdsorbateBondDipolePermanentDipoleNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UCationBondDipolePermanentDipoleNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UHostBondDipolePermanentDipoleNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UAdsorbatePermanentDipolePermanentDipoleNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UCationPermanentDipolePermanentDipoleNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UHostPermanentDipolePermanentDipoleNew=(REAL*)calloc(NumberOfSystems,sizeof(REAL));

  // retrace energies
  UBondOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UBendOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UBendBendOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UUreyBradleyOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UInversionBendOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UTorsionOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UImproperTorsionOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UBondBondOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UBondBendOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UBondTorsionOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UBendTorsionOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UIntraVDWOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UIntraChargeChargeOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UIntraChargeBondDipoleOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UIntraBondDipoleBondDipoleOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));

  UAdsorbateVDWOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UCationVDWOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UHostVDWOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UAdsorbateChargeChargeOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UCationChargeChargeOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UHostChargeChargeOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UAdsorbateChargeBondDipoleOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UCationChargeBondDipoleOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UHostChargeBondDipoleOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UAdsorbateChargePermanentDipoleOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UCationChargePermanentDipoleOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UHostChargePermanentDipoleOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UAdsorbateBondDipoleBondDipoleOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UCationBondDipoleBondDipoleOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UHostBondDipoleBondDipoleOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UAdsorbateBondDipolePermanentDipoleOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UCationBondDipolePermanentDipoleOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UHostBondDipolePermanentDipoleOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UAdsorbatePermanentDipolePermanentDipoleOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UCationPermanentDipolePermanentDipoleOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  UHostPermanentDipolePermanentDipoleOld=(REAL*)calloc(NumberOfSystems,sizeof(REAL));

  // trial energies
  UBondTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UBendTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UBendBendTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UUreyBradleyTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UInversionBendTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UTorsionTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UImproperTorsionTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UBondBondTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UBondBendTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UBondTorsionTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UBendTorsionTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UIntraVDWTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UIntraChargeChargeTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UIntraChargeBondDipoleTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UIntraBondDipoleBondDipoleTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));

  UHostVDWTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UAdsorbateVDWTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UCationVDWTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UHostChargeChargeTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UAdsorbateChargeChargeTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UCationChargeChargeTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UHostChargeBondDipoleTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UAdsorbateChargeBondDipoleTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UCationChargeBondDipoleTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UHostChargePermanentDipoleTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UAdsorbateChargePermanentDipoleTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UCationChargePermanentDipoleTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UHostBondDipoleBondDipoleTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UAdsorbateBondDipoleBondDipoleTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UCationBondDipoleBondDipoleTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UHostBondDipolePermanentDipoleTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UAdsorbateBondDipolePermanentDipoleTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UCationBondDipolePermanentDipoleTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UHostPermanentDipolePermanentDipoleTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UAdsorbatePermanentDipolePermanentDipoleTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
  UCationPermanentDipolePermanentDipoleTrial=(REAL*)calloc(MaxNumberOfTrialPositions,sizeof(REAL));
}

void ReadRestartCBMC(FILE *FilePtr)
{
  REAL Check;
  int readversionNumber=0;

  fread(&readversionNumber,sizeof(int),1,FilePtr);
  if(readversionNumber > versionNumber)
  {
    fprintf(stderr,"Upgrade to last version of RASPA to read binary restart-file");
    exit(-1);
  }

  fread(&BiasingMethod,sizeof(BiasingMethod),1,FilePtr);
  fread(&NumberOfTrialPositions,sizeof(NumberOfTrialPositions),1,FilePtr);
  fread(&NumberOfTrialPositionsForTheFirstBead,sizeof(NumberOfTrialPositionsForTheFirstBead),1,FilePtr);
  fread(&NumberOfTrialMovesPerOpenBead,sizeof(NumberOfTrialMovesPerOpenBead),1,FilePtr);
  fread(&NumberOfTrialPositionsTorsion,sizeof(NumberOfTrialPositionsTorsion),1,FilePtr);

  fread(&NumberOfTrialPositionsReinsertion,sizeof(NumberOfTrialPositionsReinsertion),1,FilePtr);
  fread(&NumberOfTrialPositionsPartialReinsertion,sizeof(NumberOfTrialPositionsPartialReinsertion),1,FilePtr);
  fread(&NumberOfTrialPositionsIdentityChange,sizeof(NumberOfTrialPositionsIdentityChange),1,FilePtr);
  fread(&NumberOfTrialPositionsGibbs,sizeof(NumberOfTrialPositionsGibbs),1,FilePtr);
  fread(&NumberOfTrialPositionsSwap,sizeof(NumberOfTrialPositionsSwap),1,FilePtr);
  fread(&NumberOfTrialPositionsWidom,sizeof(NumberOfTrialPositionsWidom),1,FilePtr);

  fread(&NumberOfTrialPositionsForTheFirstBeadReinsertion,sizeof(NumberOfTrialPositionsForTheFirstBeadReinsertion),1,FilePtr);
  fread(&NumberOfTrialPositionsForTheFirstBeadPartialReinsertion,sizeof(NumberOfTrialPositionsForTheFirstBeadPartialReinsertion),1,FilePtr);
  fread(&NumberOfTrialPositionsForTheFirstBeadIdentityChange,sizeof(NumberOfTrialPositionsForTheFirstBeadIdentityChange),1,FilePtr);
  fread(&NumberOfTrialPositionsForTheFirstBeadGibbs,sizeof(NumberOfTrialPositionsForTheFirstBeadGibbs),1,FilePtr);
  fread(&NumberOfTrialPositionsForTheFirstBeadSwap,sizeof(NumberOfTrialPositionsForTheFirstBeadSwap),1,FilePtr);
  fread(&NumberOfTrialPositionsForTheFirstBeadWidom,sizeof(NumberOfTrialPositionsForTheFirstBeadWidom),1,FilePtr);


  fread(&TargetAccRatioSmallMCScheme,sizeof(TargetAccRatioSmallMCScheme),1,FilePtr);
  fread(&EnergyOverlapCriteria,sizeof(EnergyOverlapCriteria),1,FilePtr);
  fread(&MinimumRosenbluthFactor,sizeof(MinimumRosenbluthFactor),1,FilePtr);

  fread(&MaxNumberOfBeads,sizeof(int),1,FilePtr);
  fread(&MaxNumberOfBonds,sizeof(int),1,FilePtr);
  fread(&MaxNumberOfBondDipoles,sizeof(int),1,FilePtr);
  fread(&MaxNumberOfBends,sizeof(int),1,FilePtr);
  fread(&MaxNumberOfBendBends,sizeof(int),1,FilePtr);
  fread(&MaxNumberOfInversionBends,sizeof(int),1,FilePtr);
  fread(&MaxNumberOfUreyBradleys,sizeof(int),1,FilePtr);
  fread(&MaxNumberOfTorsions,sizeof(int),1,FilePtr);
  fread(&MaxNumberOfImproperTorsions,sizeof(int),1,FilePtr);
  fread(&MaxNumberOfBondBonds,sizeof(int),1,FilePtr);
  fread(&MaxNumberOfBondBends,sizeof(int),1,FilePtr);
  fread(&MaxNumberOfBondTorsions,sizeof(int),1,FilePtr);
  fread(&MaxNumberOfBendTorsions,sizeof(int),1,FilePtr);
  fread(&MaxNumberOfIntraVDW,sizeof(int),1,FilePtr);
  fread(&MaxNumberOfIntraChargeCharge,sizeof(int),1,FilePtr);
  fread(&MaxNumberOfIntraChargeBondDipole,sizeof(int),1,FilePtr);
  fread(&MaxNumberOfIntraBondDipoleBondDipole,sizeof(int),1,FilePtr);

  AllocateCBMCMemory();

  fread(&Check,1,sizeof(REAL),FilePtr);
  if(fabs(Check-123456789.0)>1e-10)
  {
    fprintf(stderr, "Error in binary restart-file (ReadRestartCBMC)\n");
    ContinueAfterCrash=FALSE;
  }
}
