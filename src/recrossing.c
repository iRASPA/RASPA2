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
#include <stdbool.h>
#include <time.h>
#include <math.h>
#include <string.h>
#include <float.h>
#include <sys/stat.h>
#include "simulation.h"
#include "molecule.h"
#include "framework.h"
#include "framework_energy.h"
#include "utils.h"
#include "molecule.h"
#include "input.h"
#include "output.h"
#include "mc_moves.h"
#include "statistics.h"
#include "potentials.h"
#include "cbmc.h"
#include "grids.h"
#include "thermo_baro_stats.h"
#include "integration.h"
#include "recrossing.h"
#include "sample.h"
#include "movies.h"
#include "rigid.h"
#include "matrix.h"
#include "ewald.h"
#include "minimization.h"

// BarrierRecrossing calculates the transmission coefficient. The transmission coefficient
// is the fraction of particles that start on top of the barrier and end up in the cage A
// when the initial velocity was directed to A. If the particle ends up in B it has recrossed
// the barrier and this will lower the transmission coefficient.

// This perticular implementation uses two particles (which do not notice eachother) with opposite
// velocities. Only if the particles end up in different cages do we get a contribution (the other
// two possibilities cancel exactly).

// As input the routine needs
// (1) a file "window_confs.dat" with center-of-mass coordinates of the particle on top of the barrier.
// (2) a windows-center point (the location of the barrier).
// (3) a vector describing the direction of reaction coordinate. This can often be chosen
//     as a vector normal to the cage window.

// As output the routine gives a file "kt.data" containing
//   column 1: the reaction coordinate
//   column 2: the transmission coeficient
//   column 3: the error of the transmission coefficient

extern bool STREAM;

VECTOR *BarrierPosition;
VECTOR *BarrierNormal;
VECTOR *BarrierAngle;
REAL *MaxBarrierDistance;
REAL *MaxBarrierTime;
int *NumberOfVelocities;
int *PutMoleculeOnBarrier;

// the box at the start of the recrossing run: every trajectory (A and B) starts from this box
// (for the isobaric ensembles the box changes during the integration)
static REAL_MATRIX3x3 *BarrierStartBox;
// the positions of a rigid framework at the start of the recrossing run: in the isobaric ensembles they are scaled with the box
// (a flexible framework is restored from the reference positions instead)
static VECTOR ***BarrierStartFrameworkPositions;

// the velocity of the (logarithm of the) volume of the isotropic barostat (thermo_baro_stats.c)
extern REAL *LnVolumeVelocity;

static void RestoreBarrierStartBox(void)
{
  int i,f1;
  REAL det;

  if(memcmp(&Box[CurrentSystem],&BarrierStartBox[CurrentSystem],sizeof(REAL_MATRIX3x3))==0) return;

  Box[CurrentSystem]=BarrierStartBox[CurrentSystem];
  Invert3x3Matrix(&Box[CurrentSystem],&InverseBox[CurrentSystem],&det);
  if(Framework[CurrentSystem].FrameworkModel!=FLEXIBLE)
  {
    for(f1=0;f1<Framework[CurrentSystem].NumberOfFrameworks;f1++)
      for(i=0;i<Framework[CurrentSystem].NumberOfAtoms[f1];i++)
        Framework[CurrentSystem].Atoms[f1][i].Position=BarrierStartFrameworkPositions[CurrentSystem][f1][i];
  }
  UpdateReplicaBox();
  CellProperties(&Box[CurrentSystem],&BoxProperties[CurrentSystem],&Volume[CurrentSystem]);
  CellProperties(&InverseBox[CurrentSystem],&InverseBoxProperties[CurrentSystem],&det);
  if((ChargeMethod==EWALD)&&(!OmitEwaldFourier))
  {
    SetupKVectors();
    EwaldEnergyIon();
  }
}


int ReadMoleculePosition(FILE *fileptr)
{
  int i,j,l;
  int NumberOfAdsorbates,NumberOfCations,NumberOfFrameworkAtoms;
  VECTOR s;
  FILE *FilePtr;

  FilePtr=fileptr;

  // the header of a configuration: stop (as for the end of the file) when it can not be read
  if(fscanf(FilePtr,"#NumberOfAdsorbateMolecules:%d\n",&NumberOfAdsorbates)!=1) return EOF;
  if(fscanf(FilePtr,"#NumberOfCationMolecules:%d\n",&NumberOfCations)!=1) return EOF;
  if(fscanf(FilePtr,"#NumberOfFrameworkAtoms:%d\n",&NumberOfFrameworkAtoms)!=1) return EOF;
  if(fscanf(FilePtr,"#Barrier:%lf %lf %lf\n",&s.x,&s.y,&s.z)!=3) return EOF;

  // the positions are read into the molecules of the current system: the configuration must contain exactly the molecules
  // of the system (the molecule counts, degrees of freedom, and atom-type counts are not changed when reading)
  // (the first adsorbate is the tagged molecule that crosses the barrier: it has to be present)
  if((NumberOfAdsorbates<1)||(NumberOfAdsorbates!=NumberOfAdsorbateMolecules[CurrentSystem])||
     (NumberOfCations!=NumberOfCationMolecules[CurrentSystem]))
  {
    fprintf(stderr, "Error: the number of molecules of the dcTST-configuration (%d adsorbates, %d cations) must be equal to the number of\n"
                    "       molecules of the system (%d adsorbates, %d cations; at least 1 adsorbate, the tagged molecule)\n",
            NumberOfAdsorbates,NumberOfCations,NumberOfAdsorbateMolecules[CurrentSystem],NumberOfCationMolecules[CurrentSystem]);
    exit(1);
  }
  // the framework atoms are read per framework with the numbers of the current system: the total has to match
  // (previously the total of the file was copied into the system)
  if(NumberOfFrameworkAtoms!=Framework[CurrentSystem].TotalNumberOfAtoms)
  {
    fprintf(stderr, "Error: the number of framework atoms of the dcTST-configuration (%d) does not match the system (%d)\n",
            NumberOfFrameworkAtoms,Framework[CurrentSystem].TotalNumberOfAtoms);
    exit(1);
  }

  // barrier position in Cartesian coordinates
  BarrierPosition[CurrentSystem].x=UnitCellBox[CurrentSystem].ax*s.x+UnitCellBox[CurrentSystem].bx*s.y+UnitCellBox[CurrentSystem].cx*s.z;
  BarrierPosition[CurrentSystem].y=UnitCellBox[CurrentSystem].ay*s.x+UnitCellBox[CurrentSystem].by*s.y+UnitCellBox[CurrentSystem].cy*s.z;
  BarrierPosition[CurrentSystem].z=UnitCellBox[CurrentSystem].az*s.x+UnitCellBox[CurrentSystem].bz*s.y+UnitCellBox[CurrentSystem].cz*s.z;

  for(i=0;i<NumberOfAdsorbateMolecules[CurrentSystem];i++)
  {
    for(j=0;j<Adsorbates[CurrentSystem][i].NumberOfAtoms;j++)
    {
      if(fscanf(FilePtr,"%lf %lf %lf %lf %lf %lf\n",
        &Adsorbates[CurrentSystem][i].Atoms[j].ReferencePosition.x,&Adsorbates[CurrentSystem][i].Atoms[j].ReferencePosition.y,
        &Adsorbates[CurrentSystem][i].Atoms[j].ReferencePosition.z,&Adsorbates[CurrentSystem][i].Atoms[j].ReferenceVelocity.x,
        &Adsorbates[CurrentSystem][i].Atoms[j].ReferenceVelocity.y,&Adsorbates[CurrentSystem][i].Atoms[j].ReferenceVelocity.z)!=6) return EOF;
    }
  }
  for(i=0;i<NumberOfCationMolecules[CurrentSystem];i++)
  {
    for(j=0;j<Cations[CurrentSystem][i].NumberOfAtoms;j++)
    {
      if(fscanf(FilePtr,"%lf %lf %lf %lf %lf %lf\n",
        &Cations[CurrentSystem][i].Atoms[j].ReferencePosition.x,&Cations[CurrentSystem][i].Atoms[j].ReferencePosition.y,
        &Cations[CurrentSystem][i].Atoms[j].ReferencePosition.z,&Cations[CurrentSystem][i].Atoms[j].ReferenceVelocity.x,
        &Cations[CurrentSystem][i].Atoms[j].ReferenceVelocity.y,&Cations[CurrentSystem][i].Atoms[j].ReferenceVelocity.z)!=6) return EOF;
    }
  }
  if(Framework[CurrentSystem].FrameworkModel==FLEXIBLE)
  {
    for(l=0;l<Framework[CurrentSystem].NumberOfFrameworks;l++)
    {
      for(i=0;i<Framework[CurrentSystem].NumberOfAtoms[l];i++)
      {
        if(fscanf(FilePtr,"%lf %lf %lf %lf %lf %lf\n",
          &Framework[CurrentSystem].Atoms[l][i].ReferencePosition.x,
          &Framework[CurrentSystem].Atoms[l][i].ReferencePosition.y,
          &Framework[CurrentSystem].Atoms[l][i].ReferencePosition.z,
          &Framework[CurrentSystem].Atoms[l][i].ReferenceVelocity.x,
          &Framework[CurrentSystem].Atoms[l][i].ReferenceVelocity.y,
          &Framework[CurrentSystem].Atoms[l][i].ReferenceVelocity.z)!=6) return EOF;
      }
    }
  }
  return 0;
}

  // the unit-length barrier in fractional coordinates
void SetBarierNormal(void)
{
  VECTOR s;

  switch(FreeEnergyMappingType[CurrentSystem])
  {
    case A_MAPPING:
      s.x=1.0;
      s.y=0.0;
      s.z=0.0;
      break;
    case B_MAPPING:
      s.x=0.0;
      s.y=1.0;
      s.z=0.0;
      break;
    case C_MAPPING:
      s.x=0.0;
      s.y=0.0;
      s.z=1.0;
      break;
    case MAP_AB_DIAGONAL:
      s.x=M_SQRT1_2;
      s.y=-M_SQRT1_2;
      s.z=0.0;
      break;
    case MAP_AC_DIAGONAL:
      s.x=M_SQRT1_2;
      s.y=0.0;
      s.z=-M_SQRT1_2;
      break;
    case MAP_BC_DIAGONAL:
      s.x=0.0;
      s.y=M_SQRT1_2;
      s.z=-M_SQRT1_2;
      break;
    case MAP_O_AB_DIAGONAL:
      s.x=M_SQRT1_2;
      s.y=M_SQRT1_2;
      s.z=0.0;
      break;
    case MAP_O_AC_DIAGONAL:
      s.x=M_SQRT1_2;
      s.y=0.0;
      s.z=M_SQRT1_2;
      break;
    case MAP_O_BC_DIAGONAL:
      s.x=0.0;
      s.y=M_SQRT1_2;
      s.z=M_SQRT1_2;
      break;
    case MAP_A_BC_DIAGONAL:
      s.x=M_SQRT1_3;
      s.y=-M_SQRT1_3;
      s.z=-M_SQRT1_3;
      break;
    case MAP_B_AC_DIAGONAL:
      s.x=-M_SQRT1_3;
      s.y=M_SQRT1_3;
      s.z=-M_SQRT1_3;
      break;
    case MAP_C_AB_DIAGONAL:
      s.x=-M_SQRT1_3;
      s.y=-M_SQRT1_3;
      s.z=M_SQRT1_3;
      break;
    case MAP_O_ABC_DIAGONAL:
      s.x=-M_SQRT1_3;
      s.y=-M_SQRT1_3;
      s.z=-M_SQRT1_3;
      break;
    default:
      s.x=0.0;
      s.y=0.0;
      s.z=0.0;
      break;
  }

  BarrierNormal[CurrentSystem]=s;
}

void ReverseVelocities(void)
{
  int i,j,l,A,Type;

  for(i=0;i<NumberOfAdsorbateMolecules[CurrentSystem];i++)
  {
    Type=Adsorbates[CurrentSystem][i].Type;
    for(l=0;l<Components[Type].NumberOfGroups;l++)
    {
      if(Components[Type].Groups[l].Rigid)
      {
        Adsorbates[CurrentSystem][i].Groups[l].CenterOfMassVelocity.x=-Adsorbates[CurrentSystem][i].Groups[l].CenterOfMassVelocity.x;
        Adsorbates[CurrentSystem][i].Groups[l].CenterOfMassVelocity.y=-Adsorbates[CurrentSystem][i].Groups[l].CenterOfMassVelocity.y;
        Adsorbates[CurrentSystem][i].Groups[l].CenterOfMassVelocity.z=-Adsorbates[CurrentSystem][i].Groups[l].CenterOfMassVelocity.z;
        Adsorbates[CurrentSystem][i].Groups[l].AngularVelocity.x=-Adsorbates[CurrentSystem][i].Groups[l].AngularVelocity.x;
        Adsorbates[CurrentSystem][i].Groups[l].AngularVelocity.y=-Adsorbates[CurrentSystem][i].Groups[l].AngularVelocity.y;
        Adsorbates[CurrentSystem][i].Groups[l].AngularVelocity.z=-Adsorbates[CurrentSystem][i].Groups[l].AngularVelocity.z;
        Adsorbates[CurrentSystem][i].Groups[l].QuaternionMomentum=AngularVelocityToQuaternionMomentumAdsorbates(i,l);
      }
      else
      {
        for(j=0;j<Components[Type].Groups[l].NumberOfGroupAtoms;j++)
        {
          A=Components[Type].Groups[l].Atoms[j];
          Adsorbates[CurrentSystem][i].Atoms[A].Velocity.x=-Adsorbates[CurrentSystem][i].Atoms[A].Velocity.x;
          Adsorbates[CurrentSystem][i].Atoms[A].Velocity.y=-Adsorbates[CurrentSystem][i].Atoms[A].Velocity.y;
          Adsorbates[CurrentSystem][i].Atoms[A].Velocity.z=-Adsorbates[CurrentSystem][i].Atoms[A].Velocity.z;
        }
      }
    }
  }

  for(i=0;i<NumberOfCationMolecules[CurrentSystem];i++)
  {
    Type=Cations[CurrentSystem][i].Type;
    for(l=0;l<Components[Type].NumberOfGroups;l++)
    {
      if(Components[Type].Groups[l].Rigid)
      {
        Cations[CurrentSystem][i].Groups[l].CenterOfMassVelocity.x=-Cations[CurrentSystem][i].Groups[l].CenterOfMassVelocity.x;
        Cations[CurrentSystem][i].Groups[l].CenterOfMassVelocity.y=-Cations[CurrentSystem][i].Groups[l].CenterOfMassVelocity.y;
        Cations[CurrentSystem][i].Groups[l].CenterOfMassVelocity.z=-Cations[CurrentSystem][i].Groups[l].CenterOfMassVelocity.z;
        Cations[CurrentSystem][i].Groups[l].AngularVelocity.x=-Cations[CurrentSystem][i].Groups[l].AngularVelocity.x;
        Cations[CurrentSystem][i].Groups[l].AngularVelocity.y=-Cations[CurrentSystem][i].Groups[l].AngularVelocity.y;
        Cations[CurrentSystem][i].Groups[l].AngularVelocity.z=-Cations[CurrentSystem][i].Groups[l].AngularVelocity.z;
        Cations[CurrentSystem][i].Groups[l].QuaternionMomentum=AngularVelocityToQuaternionMomentumCations(i,l);
      }
      else
      {
        for(j=0;j<Components[Type].Groups[l].NumberOfGroupAtoms;j++)
        {
          A=Components[Type].Groups[l].Atoms[j];
          Cations[CurrentSystem][i].Atoms[A].Velocity.x=-Cations[CurrentSystem][i].Atoms[A].Velocity.x;
          Cations[CurrentSystem][i].Atoms[A].Velocity.y=-Cations[CurrentSystem][i].Atoms[A].Velocity.y;
          Cations[CurrentSystem][i].Atoms[A].Velocity.z=-Cations[CurrentSystem][i].Atoms[A].Velocity.z;
        }
      }
    }
  }

  if(Framework[CurrentSystem].FrameworkModel==FLEXIBLE)
  {
    for(l=0;l<Framework[CurrentSystem].NumberOfFrameworks;l++)
      for(i=0;i<Framework[CurrentSystem].NumberOfAtoms[l];i++)
      {
        Framework[CurrentSystem].Atoms[l][i].Velocity.x=-Framework[CurrentSystem].Atoms[l][i].Velocity.x;
        Framework[CurrentSystem].Atoms[l][i].Velocity.y=-Framework[CurrentSystem].Atoms[l][i].Velocity.y;
        Framework[CurrentSystem].Atoms[l][i].Velocity.z=-Framework[CurrentSystem].Atoms[l][i].Velocity.z;
      }
  }

  CreateCartesianVelocities();
}

void StorePositionsAndVelocities(void)
{
  int i,j,l,A,Type;

  for(i=0;i<NumberOfAdsorbateMolecules[CurrentSystem];i++)
  {
    Type=Adsorbates[CurrentSystem][i].Type;
    for(l=0;l<Components[Type].NumberOfGroups;l++)
    {
      if(Components[Type].Groups[l].Rigid)
      {
        Adsorbates[CurrentSystem][i].Groups[l].CenterOfMassReferenceVelocity=Adsorbates[CurrentSystem][i].Groups[l].CenterOfMassVelocity;
        Adsorbates[CurrentSystem][i].Groups[l].AngularReferenceVelocity=Adsorbates[CurrentSystem][i].Groups[l].AngularVelocity;
        Adsorbates[CurrentSystem][i].Groups[l].QuaternionReferenceMomentum=Adsorbates[CurrentSystem][i].Groups[l].QuaternionMomentum;
        Adsorbates[CurrentSystem][i].Groups[l].CenterOfMassReferencePosition=Adsorbates[CurrentSystem][i].Groups[l].CenterOfMassPosition;
      }
      else
      {
        for(j=0;j<Components[Type].Groups[l].NumberOfGroupAtoms;j++)
        {
          A=Components[Type].Groups[l].Atoms[j];
          Adsorbates[CurrentSystem][i].Atoms[A].ReferenceVelocity=Adsorbates[CurrentSystem][i].Atoms[A].Velocity;
          Adsorbates[CurrentSystem][i].Atoms[A].ReferencePosition=Adsorbates[CurrentSystem][i].Atoms[A].Position;
        }
      }
    }
  }

  for(i=0;i<NumberOfCationMolecules[CurrentSystem];i++)
  {
    Type=Cations[CurrentSystem][i].Type;
    for(l=0;l<Components[Type].NumberOfGroups;l++)
    {
      if(Components[Type].Groups[l].Rigid)
      {
        Cations[CurrentSystem][i].Groups[l].CenterOfMassReferenceVelocity=Cations[CurrentSystem][i].Groups[l].CenterOfMassVelocity;
        Cations[CurrentSystem][i].Groups[l].AngularReferenceVelocity=Cations[CurrentSystem][i].Groups[l].AngularVelocity;
        Cations[CurrentSystem][i].Groups[l].QuaternionReferenceMomentum=Cations[CurrentSystem][i].Groups[l].QuaternionMomentum;
        Cations[CurrentSystem][i].Groups[l].CenterOfMassReferencePosition=Cations[CurrentSystem][i].Groups[l].CenterOfMassPosition;
      }
      else
      {
        for(j=0;j<Components[Type].Groups[l].NumberOfGroupAtoms;j++)
        {
          A=Components[Type].Groups[l].Atoms[j];
          Cations[CurrentSystem][i].Atoms[A].ReferenceVelocity=Cations[CurrentSystem][i].Atoms[A].Velocity;
          Cations[CurrentSystem][i].Atoms[A].ReferencePosition=Cations[CurrentSystem][i].Atoms[A].Position;
        }
      }
    }
  }

  if(Framework[CurrentSystem].FrameworkModel==FLEXIBLE)
  {
    for(l=0;l<Framework[CurrentSystem].NumberOfFrameworks;l++)
      for(i=0;i<Framework[CurrentSystem].NumberOfAtoms[l];i++)
      {
        Framework[CurrentSystem].Atoms[l][i].ReferenceVelocity=Framework[CurrentSystem].Atoms[l][i].Velocity;
        Framework[CurrentSystem].Atoms[l][i].ReferencePosition=Framework[CurrentSystem].Atoms[l][i].Position;
      }
  }
}

// retrieve velocities and invert the directions
void RetrievePositionsAndVelocitiesAndInvertVelocities(void)
{
  int i,j,l,A,Type;

  for(i=0;i<NumberOfAdsorbateMolecules[CurrentSystem];i++)
  {
    Type=Adsorbates[CurrentSystem][i].Type;
    for(l=0;l<Components[Type].NumberOfGroups;l++)
    {
      if(Components[Type].Groups[l].Rigid)
      {
        Adsorbates[CurrentSystem][i].Groups[l].CenterOfMassVelocity=Adsorbates[CurrentSystem][i].Groups[l].CenterOfMassReferenceVelocity;
        Adsorbates[CurrentSystem][i].Groups[l].QuaternionMomentum=Adsorbates[CurrentSystem][i].Groups[l].QuaternionReferenceMomentum;
        Adsorbates[CurrentSystem][i].Groups[l].CenterOfMassPosition=Adsorbates[CurrentSystem][i].Groups[l].CenterOfMassReferencePosition;

        // the center-of-mass and quaternions are recomputed below from the atomic positions
        for(j=0;j<Components[Type].Groups[l].NumberOfGroupAtoms;j++)
        {
          A=Components[Type].Groups[l].Atoms[j];
          Adsorbates[CurrentSystem][i].Atoms[A].Position=Adsorbates[CurrentSystem][i].Atoms[A].ReferencePosition;
        }

        Adsorbates[CurrentSystem][i].Groups[l].CenterOfMassVelocity.x=-Adsorbates[CurrentSystem][i].Groups[l].CenterOfMassReferenceVelocity.x;
        Adsorbates[CurrentSystem][i].Groups[l].CenterOfMassVelocity.y=-Adsorbates[CurrentSystem][i].Groups[l].CenterOfMassReferenceVelocity.y;
        Adsorbates[CurrentSystem][i].Groups[l].CenterOfMassVelocity.z=-Adsorbates[CurrentSystem][i].Groups[l].CenterOfMassReferenceVelocity.z;
        Adsorbates[CurrentSystem][i].Groups[l].AngularVelocity.x=-Adsorbates[CurrentSystem][i].Groups[l].AngularReferenceVelocity.x;
        Adsorbates[CurrentSystem][i].Groups[l].AngularVelocity.y=-Adsorbates[CurrentSystem][i].Groups[l].AngularReferenceVelocity.y;
        Adsorbates[CurrentSystem][i].Groups[l].AngularVelocity.z=-Adsorbates[CurrentSystem][i].Groups[l].AngularReferenceVelocity.z;
        Adsorbates[CurrentSystem][i].Groups[l].QuaternionMomentum.r=-Adsorbates[CurrentSystem][i].Groups[l].QuaternionReferenceMomentum.r;
        Adsorbates[CurrentSystem][i].Groups[l].QuaternionMomentum.i=-Adsorbates[CurrentSystem][i].Groups[l].QuaternionReferenceMomentum.i;
        Adsorbates[CurrentSystem][i].Groups[l].QuaternionMomentum.j=-Adsorbates[CurrentSystem][i].Groups[l].QuaternionReferenceMomentum.j;
        Adsorbates[CurrentSystem][i].Groups[l].QuaternionMomentum.k=-Adsorbates[CurrentSystem][i].Groups[l].QuaternionReferenceMomentum.k;
      }
      else
      {
        for(j=0;j<Components[Type].Groups[l].NumberOfGroupAtoms;j++)
        {
          A=Components[Type].Groups[l].Atoms[j];
          Adsorbates[CurrentSystem][i].Atoms[A].Position=Adsorbates[CurrentSystem][i].Atoms[A].ReferencePosition;
          Adsorbates[CurrentSystem][i].Atoms[A].Velocity.x=-Adsorbates[CurrentSystem][i].Atoms[A].ReferenceVelocity.x;
          Adsorbates[CurrentSystem][i].Atoms[A].Velocity.y=-Adsorbates[CurrentSystem][i].Atoms[A].ReferenceVelocity.y;
          Adsorbates[CurrentSystem][i].Atoms[A].Velocity.z=-Adsorbates[CurrentSystem][i].Atoms[A].ReferenceVelocity.z;
        }
      }
    }
  }

  for(i=0;i<NumberOfCationMolecules[CurrentSystem];i++)
  {
    Type=Cations[CurrentSystem][i].Type;
    for(l=0;l<Components[Type].NumberOfGroups;l++)
    {
      if(Components[Type].Groups[l].Rigid)
      {
        Cations[CurrentSystem][i].Groups[l].CenterOfMassVelocity=Cations[CurrentSystem][i].Groups[l].CenterOfMassReferenceVelocity;
        Cations[CurrentSystem][i].Groups[l].QuaternionMomentum=Cations[CurrentSystem][i].Groups[l].QuaternionReferenceMomentum;
        Cations[CurrentSystem][i].Groups[l].CenterOfMassPosition=Cations[CurrentSystem][i].Groups[l].CenterOfMassReferencePosition;

        // the center-of-mass and quaternions are recomputed below from the atomic positions
        for(j=0;j<Components[Type].Groups[l].NumberOfGroupAtoms;j++)
        {
          A=Components[Type].Groups[l].Atoms[j];
          Cations[CurrentSystem][i].Atoms[A].Position=Cations[CurrentSystem][i].Atoms[A].ReferencePosition;
        }

        Cations[CurrentSystem][i].Groups[l].CenterOfMassVelocity.x=-Cations[CurrentSystem][i].Groups[l].CenterOfMassReferenceVelocity.x;
        Cations[CurrentSystem][i].Groups[l].CenterOfMassVelocity.y=-Cations[CurrentSystem][i].Groups[l].CenterOfMassReferenceVelocity.y;
        Cations[CurrentSystem][i].Groups[l].CenterOfMassVelocity.z=-Cations[CurrentSystem][i].Groups[l].CenterOfMassReferenceVelocity.z;
        Cations[CurrentSystem][i].Groups[l].AngularVelocity.x=-Cations[CurrentSystem][i].Groups[l].AngularReferenceVelocity.x;
        Cations[CurrentSystem][i].Groups[l].AngularVelocity.y=-Cations[CurrentSystem][i].Groups[l].AngularReferenceVelocity.y;
        Cations[CurrentSystem][i].Groups[l].AngularVelocity.z=-Cations[CurrentSystem][i].Groups[l].AngularReferenceVelocity.z;
        Cations[CurrentSystem][i].Groups[l].QuaternionMomentum.r=-Cations[CurrentSystem][i].Groups[l].QuaternionReferenceMomentum.r;
        Cations[CurrentSystem][i].Groups[l].QuaternionMomentum.i=-Cations[CurrentSystem][i].Groups[l].QuaternionReferenceMomentum.i;
        Cations[CurrentSystem][i].Groups[l].QuaternionMomentum.j=-Cations[CurrentSystem][i].Groups[l].QuaternionReferenceMomentum.j;
        Cations[CurrentSystem][i].Groups[l].QuaternionMomentum.k=-Cations[CurrentSystem][i].Groups[l].QuaternionReferenceMomentum.k;
      }
      else
      {
        for(j=0;j<Components[Type].Groups[l].NumberOfGroupAtoms;j++)
        {
          A=Components[Type].Groups[l].Atoms[j];
          Cations[CurrentSystem][i].Atoms[A].Position=Cations[CurrentSystem][i].Atoms[A].ReferencePosition;
          Cations[CurrentSystem][i].Atoms[A].Velocity.x=-Cations[CurrentSystem][i].Atoms[A].ReferenceVelocity.x;
          Cations[CurrentSystem][i].Atoms[A].Velocity.y=-Cations[CurrentSystem][i].Atoms[A].ReferenceVelocity.y;
          Cations[CurrentSystem][i].Atoms[A].Velocity.z=-Cations[CurrentSystem][i].Atoms[A].ReferenceVelocity.z;
        }
      }
    }
  }

  for(i=0;i<NumberOfAdsorbateMolecules[CurrentSystem];i++)
  {
    UpdateGroupCenterOfMassAdsorbate(i);
    ComputeQuaternionAdsorbate(i);
  }

  for(i=0;i<NumberOfCationMolecules[CurrentSystem];i++)
  {
    UpdateGroupCenterOfMassCation(i);
    ComputeQuaternionCation(i);
  }

  if(Framework[CurrentSystem].FrameworkModel==FLEXIBLE)
  {
    for(l=0;l<Framework[CurrentSystem].NumberOfFrameworks;l++)
      for(i=0;i<Framework[CurrentSystem].NumberOfAtoms[l];i++)
      {
        Framework[CurrentSystem].Atoms[l][i].Position=Framework[CurrentSystem].Atoms[l][i].ReferencePosition;
        Framework[CurrentSystem].Atoms[l][i].Velocity.x=-Framework[CurrentSystem].Atoms[l][i].ReferenceVelocity.x;
        Framework[CurrentSystem].Atoms[l][i].Velocity.y=-Framework[CurrentSystem].Atoms[l][i].ReferenceVelocity.y;
        Framework[CurrentSystem].Atoms[l][i].Velocity.z=-Framework[CurrentSystem].Atoms[l][i].ReferenceVelocity.z;
      }
  }
}

// the barrier position in the current box: in the isobaric ensembles the positions (and a rigid or flexible framework)
// are scaled with the box, and the barrier, fixed in fractional coordinates, has to move with it
static VECTOR CurrentBarrierPosition(void)
{
  REAL det;
  REAL_MATRIX3x3 InverseStartBox;
  VECTOR s,r;

  if(memcmp(&Box[CurrentSystem],&BarrierStartBox[CurrentSystem],sizeof(REAL_MATRIX3x3))==0) return BarrierPosition[CurrentSystem];

  Invert3x3Matrix(&BarrierStartBox[CurrentSystem],&InverseStartBox,&det);
  r=BarrierPosition[CurrentSystem];
  s.x=InverseStartBox.ax*r.x+InverseStartBox.bx*r.y+InverseStartBox.cx*r.z;
  s.y=InverseStartBox.ay*r.x+InverseStartBox.by*r.y+InverseStartBox.cy*r.z;
  s.z=InverseStartBox.az*r.x+InverseStartBox.bz*r.y+InverseStartBox.cz*r.z;
  r.x=Box[CurrentSystem].ax*s.x+Box[CurrentSystem].bx*s.y+Box[CurrentSystem].cx*s.z;
  r.y=Box[CurrentSystem].ay*s.x+Box[CurrentSystem].by*s.y+Box[CurrentSystem].cy*s.z;
  r.z=Box[CurrentSystem].az*s.x+Box[CurrentSystem].bz*s.y+Box[CurrentSystem].cz*s.z;
  return r;
}

// the conversion factor from the fractional reaction coordinate q=n.s (n: 'BarrierNormal', s: fractional position)
// to the Cartesian distance to the plane q=0: 1/|grad q|, with grad q=h^{-T} n
static REAL BarrierDistanceScale(void)
{
  VECTOR g,n;

  n=BarrierNormal[CurrentSystem];
  g.x=InverseUnitCellBox[CurrentSystem].ax*n.x+InverseUnitCellBox[CurrentSystem].ay*n.y+InverseUnitCellBox[CurrentSystem].az*n.z;
  g.y=InverseUnitCellBox[CurrentSystem].bx*n.x+InverseUnitCellBox[CurrentSystem].by*n.y+InverseUnitCellBox[CurrentSystem].bz*n.z;
  g.z=InverseUnitCellBox[CurrentSystem].cx*n.x+InverseUnitCellBox[CurrentSystem].cy*n.y+InverseUnitCellBox[CurrentSystem].cz*n.z;
  return 1.0/sqrt(SQR(g.x)+SQR(g.y)+SQR(g.z));
}

int BarrierRecrossing(void)
{
  int i,j,k,count[NumberOfSystems],index,*iterations;
  static FILE **FilePtr;
  FILE *FilePtrOut;
  VECTOR ra,rb,velA,Barrier;
  REAL DistanceAToPlaneABC,DistanceBToPlaneABC;
  REAL DistanceAToPlaneXYZ,DistanceBToPlaneXYZ;
  REAL U0=0.0,drift;
  int ReactionBead;
  char buffer[1024];
  REAL **Kt;
  REAL Qdot,*QdotAv;
  REAL TempStartA,TempStartB,TempEndA,TempEndB;
  REAL StoredLnVolumeVelocity=0.0;
  int stop,*Status;

  if (STREAM)
  {
    fprintf(stderr, "Streaming not implemented for BarrierRecrossing.");
    exit(0);
  }

  iterations=(int*)calloc(NumberOfSystems,sizeof(int));
  Status=(int*)calloc(NumberOfSystems,sizeof(int));
  QdotAv=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  FilePtr=(FILE**)calloc(NumberOfSystems,sizeof(FILE*));
  Kt=(REAL**)calloc(NumberOfSystems,sizeof(REAL*));
  for(i=0;i<NumberOfSystems;i++)
  {
    iterations[i]=(int)(MaxBarrierTime[i]/DeltaT);
    Kt[i]=(REAL*)calloc(iterations[i],sizeof(REAL));
  }

  ReactionBead=Components[0].StartingBead;

  // as for the production run of molecular dynamics: NVE, unless another ensemble is specified in the input
  for(i=0;i<NumberOfSystems;i++)
    Ensemble[i]=RunEnsemble[i];

  // core-shell frameworks: as in the production run of molecular dynamics ('MolecularDynamicsSimulation'), the shells move
  // freely with their own mass, so their (free) degrees of freedom are counted ('ComputeDegreesOfFreedom' excludes them);
  // this makes the temperature and the thermostat consistent with the kinetic energy, which includes the shells
  for(CurrentSystem=0;CurrentSystem<NumberOfSystems;CurrentSystem++)
  {
    if(Framework[CurrentSystem].FrameworkModel==FLEXIBLE)
    {
      int f1,nr_shell_free=0;

      for(f1=0;f1<Framework[CurrentSystem].NumberOfFrameworks;f1++)
      {
        if(Framework[CurrentSystem].FrameworkModels[f1]!=FLEXIBLE) continue;
        for(k=0;k<Framework[CurrentSystem].NumberOfAtoms[f1];k++)
          if(PseudoAtoms[Framework[CurrentSystem].Atoms[f1][k].Type].CoreShell==SHELL)
            nr_shell_free+=(Framework[CurrentSystem].Atoms[f1][k].Fixed.x?0:1)+(Framework[CurrentSystem].Atoms[f1][k].Fixed.y?0:1)+
                           (Framework[CurrentSystem].Atoms[f1][k].Fixed.z?0:1);
      }
      DegreesOfFreedom[CurrentSystem]+=nr_shell_free;
      DegreesOfFreedomTranslation[CurrentSystem]+=nr_shell_free;
      DegreesOfFreedomFramework[CurrentSystem]+=nr_shell_free;
    }
  }

  BarrierStartBox=(REAL_MATRIX3x3*)calloc(NumberOfSystems,sizeof(REAL_MATRIX3x3));
  for(i=0;i<NumberOfSystems;i++)
    BarrierStartBox[i]=Box[i];
  BarrierStartFrameworkPositions=(VECTOR***)calloc(NumberOfSystems,sizeof(VECTOR**));
  for(i=0;i<NumberOfSystems;i++)
  {
    BarrierStartFrameworkPositions[i]=(VECTOR**)calloc(Framework[i].NumberOfFrameworks>0?Framework[i].NumberOfFrameworks:1,sizeof(VECTOR*));
    for(j=0;j<Framework[i].NumberOfFrameworks;j++)
    {
      BarrierStartFrameworkPositions[i][j]=(VECTOR*)calloc(Framework[i].NumberOfAtoms[j]>0?Framework[i].NumberOfAtoms[j]:1,sizeof(VECTOR));
      for(k=0;k<Framework[i].NumberOfAtoms[j];k++)
        BarrierStartFrameworkPositions[i][j][k]=Framework[i].Atoms[j][k].Position;
    }
  }

  InitializeNoseHooverAllSystems();

  for(CurrentSystem=0;CurrentSystem<NumberOfSystems;CurrentSystem++)
  {
    SetBarierNormal();

    fprintf(OutputFilePtr[CurrentSystem],"barrier time is restricted to %lf [ps]\n",(double)((REAL)iterations[CurrentSystem]*DeltaT));
    fprintf(OutputFilePtr[CurrentSystem],"window: %lf %lf %lf\n",(double)BarrierPosition[CurrentSystem].x,
              (double)BarrierPosition[CurrentSystem].y,(double)BarrierPosition[CurrentSystem].z);
    fprintf(OutputFilePtr[CurrentSystem],"normal: %lf %lf %lf\n",(double)BarrierNormal[CurrentSystem].x,
              (double)BarrierNormal[CurrentSystem].y,(double)BarrierNormal[CurrentSystem].z);
    fprintf(OutputFilePtr[CurrentSystem],"angle: %lf %lf %lf\n",(double)BarrierAngle[CurrentSystem].x,
              (double)BarrierAngle[CurrentSystem].y,(double)BarrierAngle[CurrentSystem].z);

    sprintf(buffer,"dcTST_starting_configurations/System_%d/configurations.data",CurrentSystem);

    if(!(FilePtr[CurrentSystem]=fopen(buffer,"r")))
    {
      fprintf(stderr, "Error opening input-file 'configurations.data'\n");
      exit(1);
    }

    count[CurrentSystem]=0;
    QdotAv[CurrentSystem]=0.0;
    for(i=0;i<iterations[CurrentSystem];i++)
      Kt[CurrentSystem][i]=0.0;
  }

  for(;;)
  {
    // read the new configuration from files
    stop=TRUE;
    for(CurrentSystem=0;CurrentSystem<NumberOfSystems;CurrentSystem++)
    {
      Status[CurrentSystem]=ReadMoleculePosition(FilePtr[CurrentSystem]);
      stop&=(Status[CurrentSystem]==EOF);
    }

    // stop when all configurations from all files for all systems are read
    if(stop) break;

    // for all systems handle the read configuration
    for(CurrentSystem=0;CurrentSystem<NumberOfSystems;CurrentSystem++)
    {
      // continue as long as we can read configurations
      if(Status[CurrentSystem]!=EOF)
      {
        // the reaction bead is the starting bead of the component of the tagged molecule (the first adsorbate)
        ReactionBead=Components[Adsorbates[CurrentSystem][0].Type].StartingBead;

        // print the reaction position in Cartesian coordinates
        fprintf(OutputFilePtr[CurrentSystem],"New configuration: %g %g %g\n",
            Adsorbates[CurrentSystem][0].Atoms[ReactionBead].ReferencePosition.x,
            Adsorbates[CurrentSystem][0].Atoms[ReactionBead].ReferencePosition.y,
            Adsorbates[CurrentSystem][0].Atoms[ReactionBead].ReferencePosition.z);

        for(k=0;k<NumberOfVelocities[CurrentSystem];k++)
        {
          // start from the initial box (the positions of the configuration belong to it)
          RestoreBarrierStartBox();

          // store the positions of the adsorbates to the reference positions
          for(i=0;i<NumberOfAdsorbateMolecules[CurrentSystem];i++)
            for(j=0;j<Adsorbates[CurrentSystem][i].NumberOfAtoms;j++)
              Adsorbates[CurrentSystem][i].Atoms[j].Position=Adsorbates[CurrentSystem][i].Atoms[j].ReferencePosition;

          // store the positions of the cations to the reference positions
          for(i=0;i<NumberOfCationMolecules[CurrentSystem];i++)
            for(j=0;j<Cations[CurrentSystem][i].NumberOfAtoms;j++)
              Cations[CurrentSystem][i].Atoms[j].Position=Cations[CurrentSystem][i].Atoms[j].ReferencePosition;

          // for a flexible framework: store the positions of the frameworks to the reference positions
          if(Framework[CurrentSystem].FrameworkModel==FLEXIBLE)
          {
            for(CurrentFramework=0;CurrentFramework<Framework[CurrentSystem].NumberOfFrameworks;CurrentFramework++)
              for(i=0;i<Framework[CurrentSystem].NumberOfAtoms[CurrentFramework];i++)
                 Framework[CurrentSystem].Atoms[CurrentFramework][i].Position=
                   Framework[CurrentSystem].Atoms[CurrentFramework][i].ReferencePosition;
          }

          // determine the center-of-mass and the quaternions for the adsorbates
          for(i=0;i<NumberOfAdsorbateMolecules[CurrentSystem];i++)
          {
            UpdateGroupCenterOfMassAdsorbate(i);
            ComputeQuaternionAdsorbate(i);
          }

          // determine the center-of-mass and the quaternions for the cations
          for(i=0;i<NumberOfCationMolecules[CurrentSystem];i++)
          {
            UpdateGroupCenterOfMassCation(i);
            ComputeQuaternionCation(i);
          }

          // initialize the velocity (linear and angular velocity drawn from a Maxwell-Boltzmann distribution)
          InitializeAdsorbateVelocities();
          InitializeCationVelocities();
          if(Framework[CurrentSystem].FrameworkModel==FLEXIBLE)
          {
            InitializeFrameworkVelocities();

            // core-shell frameworks: 'InitializeFrameworkVelocities' gives a shell the velocity of its core (the adiabatic start
            // of the equilibration of molecular dynamics); recrossing has no equilibration and the shells move freely with their
            // own mass (their degrees of freedom are counted, see above), so the shell velocities are drawn from the
            // Maxwell-Boltzmann distribution as well (a canonical start for all counted degrees of freedom)
            {
              int f1,m;
              REAL ShellMass,sigma;

              for(f1=0;f1<Framework[CurrentSystem].NumberOfFrameworks;f1++)
              {
                if(Framework[CurrentSystem].FrameworkModels[f1]!=FLEXIBLE) continue;
                if(Framework[CurrentSystem].NumberOfCoreShells[f1]<=0) continue;
                for(m=0;m<Framework[CurrentSystem].NumberOfAtoms[f1];m++)
                {
                  if(PseudoAtoms[Framework[CurrentSystem].Atoms[f1][m].Type].CoreShell!=SHELL) continue;
                  ShellMass=PseudoAtoms[Framework[CurrentSystem].Atoms[f1][m].Type].Mass;
                  // massless shells are refused at start-up ('CheckForErrors'); guard the division anyway
                  sigma=(ShellMass>0.0)?sqrt(K_B*therm_baro_stats.ExternalTemperature[CurrentSystem]/ShellMass):0.0;
                  Framework[CurrentSystem].Atoms[f1][m].Velocity.x=Framework[CurrentSystem].Atoms[f1][m].Fixed.x?0.0:RandomGaussianNumber()*sigma;
                  Framework[CurrentSystem].Atoms[f1][m].Velocity.y=Framework[CurrentSystem].Atoms[f1][m].Fixed.y?0.0:RandomGaussianNumber()*sigma;
                  Framework[CurrentSystem].Atoms[f1][m].Velocity.z=Framework[CurrentSystem].Atoms[f1][m].Fixed.z?0.0:RandomGaussianNumber()*sigma;
                }
              }
            }
          }

          // for rigid units: create atomic velocities from com-velocity and quaternion-velocity
          CreateCartesianVelocities();

          // the initial velocities are only made consistent with the fixed bonds ('InitializeVelocityAdsorbate/Cation'):
          // remove the velocity components along all constraints (fixed bonds, bends, dihedrals, inversion bends and the
          // global constraints) with the second stage of RATTLE, as in 'MolecularDynamicsSimulation' (before the sign of
          // Qdot is tested and the velocities are stored)
          // (RATTLE in the isobaric ensembles is refused in 'CheckForErrors')
          {
            int c,constrained=FALSE;

            for(c=0;c<NumberOfComponents;c++)
              if((Components[c].NumberOfMolecules[CurrentSystem]>0)&&
                 ((Components[c].NumberOfConstraintBonds>0)||(Components[c].NumberOfConstraintBends>0)||
                  (Components[c].NumberOfConstraintInversionBends>0)||
                  (Components[c].NumberOfConstraintTorsions>0)||(Components[c].NumberOfConstraintImproperTorsions>0)))
                constrained=TRUE;
            if((NumberOfDistanceConstraints[CurrentSystem]>0)||(NumberOfAngleConstraints[CurrentSystem]>0)||
               (NumberOfDihedralConstraints[CurrentSystem]>0)||(NumberOfImproperDihedralConstraints[CurrentSystem]>0)||
               (NumberOfInversionBendConstraints[CurrentSystem]>0))
              constrained=TRUE;
            if(constrained)
              RattleStageTwo();
          }

          // compute initial forces
          InitializeForces();

          fprintf(OutputFilePtr[CurrentSystem],"Potential energy at start: %lf [K]\n",UTotal[CurrentSystem]*ENERGY_TO_KELVIN);

          // Force particle 1 to the "right" based on the atomic velocity of the reaction-bead
          velA=Adsorbates[CurrentSystem][0].Atoms[ReactionBead].Velocity;
          if(DotProduct(ConvertFromXYZtoABCUnitCell(velA),BarrierNormal[CurrentSystem])<=0.0)
            ReverseVelocities();

          StorePositionsAndVelocities();

          velA=Adsorbates[CurrentSystem][0].Atoms[ReactionBead].Velocity;
          Qdot=DotProduct(ConvertFromXYZtoABCUnitCell(velA),BarrierNormal[CurrentSystem]);
          QdotAv[CurrentSystem]+=fabs(Qdot);

          // Integrate A
          // ===========


          //InitializeForces();
          if(Ensemble[CurrentSystem]!=NVE)
          {
            // both trajectories (forward and backward) start with the same, clean thermostat state
            InitializeNoseHooverCurrentSystem();
            // the velocity of the volume is part of the initial momenta: draw it for trajectory A, and reverse it for trajectory B
            // (before the chain-forces are computed, they depend on the kinetic energy of the volume)
            if((Ensemble[CurrentSystem]==NPT)||(Ensemble[CurrentSystem]==NPH))
            {
              InitializeBoxVelocities();
              StoredLnVolumeVelocity=LnVolumeVelocity[CurrentSystem];
            }
            ResetNoseHooverStateCurrentSystem();
          }
          InitializeForces();
          TempStartA=2.0*UKinetic[CurrentSystem]/(K_B*DegreesOfFreedom[CurrentSystem]);

          drift=0.0;
          DistanceAToPlaneABC=0.0;
          DistanceAToPlaneXYZ=0.0;
          for(index=0;index<iterations[CurrentSystem];index++)
          {
            // compute the distance from the barrier
            Barrier=CurrentBarrierPosition();
            ra.x=Adsorbates[CurrentSystem][0].Atoms[ReactionBead].Position.x-Barrier.x;
            ra.y=Adsorbates[CurrentSystem][0].Atoms[ReactionBead].Position.y-Barrier.y;
            ra.z=Adsorbates[CurrentSystem][0].Atoms[ReactionBead].Position.z-Barrier.z;
            DistanceAToPlaneABC=DotProduct(ConvertFromXYZtoABCUnitCell(ra),BarrierNormal[CurrentSystem]);
            // the Cartesian distance to the plane: the fractional distance divided by the length of the Cartesian gradient
            // of the (fractional) reaction coordinate; it has the same sign as the reaction coordinate for any cell shape
            DistanceAToPlaneXYZ=DistanceAToPlaneABC*BarrierDistanceScale();


            // only two contributions, the other two cancel by construction
            if((index==0)||(DistanceAToPlaneXYZ>0.0))
              Kt[CurrentSystem][index]+=0.5*Qdot;
            else
              Kt[CurrentSystem][index]-=0.5*Qdot;

            // keep track of the drift in the energy during integration
            if(index==0)
              U0=ConservedEnergy[CurrentSystem];
            else
              drift+=fabs(ConservedEnergy[CurrentSystem]-U0)/((U0!=0.0)?fabs(U0):1.0);

            // integrate as long as the distance is within the specified barrier-distance
            // (trajectories are only limited by the time when the distance is not specified)
            if((MaxBarrierDistance[CurrentSystem]<=0.0)||(fabs(DistanceAToPlaneXYZ)<MaxBarrierDistance[CurrentSystem]))
              Integration();
          }

          if(Framework[CurrentSystem].FrameworkModel==FLEXIBLE)
            UKinetic[CurrentSystem]=GetFrameworkKineticEnergy()+GetAdsorbateKineticEnergy()+GetCationKineticEnergy();
          else
            UKinetic[CurrentSystem]=GetAdsorbateKineticEnergy()+GetCationKineticEnergy();

          TempEndA=2.0*UKinetic[CurrentSystem]/(K_B*DegreesOfFreedom[CurrentSystem]);

          fprintf(OutputFilePtr[CurrentSystem],"Energy Conservation trajectory A: %lf %lf drift: %lf distance to plane: %lf\n",
              (double)U0,(double)ConservedEnergy[CurrentSystem],(double)(drift/(REAL)iterations[CurrentSystem]),(double)DistanceAToPlaneXYZ);
          fflush(OutputFilePtr[CurrentSystem]);

          // Integrate B
          // ===========

          RetrievePositionsAndVelocitiesAndInvertVelocities();

          // trajectory B starts from the same box as trajectory A
          RestoreBarrierStartBox();

          if(Ensemble[CurrentSystem]!=NVE)
          {
            // both trajectories (forward and backward) start with the same, clean thermostat state
            InitializeNoseHooverCurrentSystem();
            // trajectory B is the time-reversal of trajectory A: the velocity of the volume is reversed as well
            if((Ensemble[CurrentSystem]==NPT)||(Ensemble[CurrentSystem]==NPH))
              LnVolumeVelocity[CurrentSystem]=-StoredLnVolumeVelocity;
            ResetNoseHooverStateCurrentSystem();
          }
          InitializeForces();
          TempStartB=2.0*UKinetic[CurrentSystem]/(K_B*DegreesOfFreedom[CurrentSystem]);

          drift=0.0;
          DistanceBToPlaneABC=0.0;
          DistanceBToPlaneXYZ=0.0;
          for(index=0;index<iterations[CurrentSystem];index++)
          {
            // compute the distance from the barrier
            Barrier=CurrentBarrierPosition();
            rb.x=Adsorbates[CurrentSystem][0].Atoms[ReactionBead].Position.x-Barrier.x;
            rb.y=Adsorbates[CurrentSystem][0].Atoms[ReactionBead].Position.y-Barrier.y;
            rb.z=Adsorbates[CurrentSystem][0].Atoms[ReactionBead].Position.z-Barrier.z;
            DistanceBToPlaneABC=DotProduct(ConvertFromXYZtoABCUnitCell(rb),BarrierNormal[CurrentSystem]);
            // the Cartesian distance to the plane: the fractional distance divided by the length of the Cartesian gradient
            // of the (fractional) reaction coordinate; it has the same sign as the reaction coordinate for any cell shape
            DistanceBToPlaneXYZ=DistanceBToPlaneABC*BarrierDistanceScale();


            // only two contributions, the other two cancel by construction
            if((index==0)||DistanceBToPlaneXYZ<=0.0)
              Kt[CurrentSystem][index]+=0.5*Qdot;
            else
              Kt[CurrentSystem][index]-=0.5*Qdot;

            // keep track of the drift in the energy during integration
            if(index==0)
              U0=ConservedEnergy[CurrentSystem];
            else
              drift+=fabs(ConservedEnergy[CurrentSystem]-U0)/((U0!=0.0)?fabs(U0):1.0);

            // integrate as long as the distance is within the specified barrier-distance
            // (trajectories are only limited by the time when the distance is not specified)
            if((MaxBarrierDistance[CurrentSystem]<=0.0)||(fabs(DistanceBToPlaneXYZ)<MaxBarrierDistance[CurrentSystem]))
              Integration();
          }

          if(Framework[CurrentSystem].FrameworkModel==FLEXIBLE)
            UKinetic[CurrentSystem]=GetFrameworkKineticEnergy()+GetAdsorbateKineticEnergy()+GetCationKineticEnergy();
          else
            UKinetic[CurrentSystem]=GetAdsorbateKineticEnergy()+GetCationKineticEnergy();

          TempEndB=2.0*UKinetic[CurrentSystem]/(K_B*DegreesOfFreedom[CurrentSystem]);

          fprintf(OutputFilePtr[CurrentSystem],"Energy Conservation trajectory B: %lf %lf drift: %lf distance to plane: %lf\n",
              (double)U0,(double)ConservedEnergy[CurrentSystem],(double)(drift/(REAL)iterations[CurrentSystem]),(double)DistanceBToPlaneXYZ);
          fflush(OutputFilePtr[CurrentSystem]);

          count[CurrentSystem]++;
        }
        fprintf(OutputFilePtr[CurrentSystem],"\n");

        // write output data to file
        mkdir("TransmissionCoefficient",S_IRWXU);
        sprintf(buffer,"TransmissionCoefficient/System_%d",CurrentSystem);
        mkdir(buffer,S_IRWXU);
        sprintf(buffer,"TransmissionCoefficient/System_%d/kt.data",CurrentSystem);
        FilePtrOut=fopen(buffer,"w");
        fprintf(FilePtrOut,"#iteration %d\n",count[CurrentSystem]);
        for(i=0;i<iterations[CurrentSystem];i++)
          fprintf(FilePtrOut,"%d %lf %lf\n",i,(double)((REAL)i*DeltaT),(double)(Kt[CurrentSystem][i]/(QdotAv[CurrentSystem])));
        fclose(FilePtrOut);
      }
    }
  }

  // close the reading files
  for(CurrentSystem=0;CurrentSystem<NumberOfSystems;CurrentSystem++)
    fclose(FilePtr[CurrentSystem]);
  return 0;
}

void AllocateRecrossingMemory(void)
{
  BarrierPosition=(VECTOR*)calloc(NumberOfSystems,sizeof(VECTOR));
  BarrierNormal=(VECTOR*)calloc(NumberOfSystems,sizeof(VECTOR));
  BarrierAngle=(VECTOR*)calloc(NumberOfSystems,sizeof(VECTOR));

  MaxBarrierDistance=(REAL*)calloc(NumberOfSystems,sizeof(REAL));
  MaxBarrierTime=(REAL*)calloc(NumberOfSystems,sizeof(REAL));

  NumberOfVelocities=(int*)calloc(NumberOfSystems,sizeof(int));
  PutMoleculeOnBarrier=(int*)calloc(NumberOfSystems,sizeof(int));
}

