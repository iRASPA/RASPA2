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
#include <math.h>
#include <string.h>
#include <sys/stat.h>
#include "constants.h"
#include "utils.h"
#include "simulation.h"
#include "potentials.h"
#include "output.h"
#include "molecule.h"
#include "framework.h"
#include "framework_energy.h"
#include "framework_force.h"
#include "grids.h"
#include "ewald.h"
#include "inter_energy.h"
#include "inter_force.h"
#include "inter_born.h"
#include "cbmc.h"
#include "mc_moves.h"
#include "spectra.h"


// Born-term contribution of a pair of atoms that are part of rigid groups: the strain acts on the centers-of-mass,
// 'drJI' is the corrected com-com distance vector
static void AddRigidContributionToBornTerm(REAL DDF,REAL DF,VECTOR dr,VECTOR drJI)
{
  REAL Sxx,Syy,Szz,Syz,Szx,Sxy;
  REAL Mxx,Myy,Mzz,Myz,Mzx,Mxy;

  // With dr -> dr+eps.drJI (the strain acts on the centers-of-mass) the second derivative with respect to strain is
  //   C_abcd = DDF S_ab S_cd + (DF/4) (delta_ac M_bd + delta_bc M_ad + delta_ad M_bc + delta_bd M_ac)
  //   S_ab = (dr_a drJI_b + dr_b drJI_a)/2,   M_ab = drJI_a drJI_b + S_ab
  // which has the symmetry C_abcd = C_bacd = C_abdc = C_cdab that is assumed in 'FillInRemainingTermsInBornTerm'
  // (for drJI=dr it reduces to 'AddContributionToBornTerm').
  Sxx=dr.x*drJI.x;
  Syy=dr.y*drJI.y;
  Szz=dr.z*drJI.z;
  Syz=0.5*(dr.y*drJI.z+dr.z*drJI.y);
  Szx=0.5*(dr.z*drJI.x+dr.x*drJI.z);
  Sxy=0.5*(dr.x*drJI.y+dr.y*drJI.x);

  Mxx=drJI.x*drJI.x+Sxx;
  Myy=drJI.y*drJI.y+Syy;
  Mzz=drJI.z*drJI.z+Szz;
  Myz=drJI.y*drJI.z+Syz;
  Mzx=drJI.z*drJI.x+Szx;
  Mxy=drJI.x*drJI.y+Sxy;

  BornTerm[CurrentSystem].xxxx+=DDF*Sxx*Sxx+DF*Mxx;
  BornTerm[CurrentSystem].xxyy+=DDF*Sxx*Syy;
  BornTerm[CurrentSystem].xxzz+=DDF*Sxx*Szz;
  BornTerm[CurrentSystem].xxyz+=DDF*Sxx*Syz;
  BornTerm[CurrentSystem].xxzx+=DDF*Sxx*Szx+0.5*DF*Mzx;
  BornTerm[CurrentSystem].xxxy+=DDF*Sxx*Sxy+0.5*DF*Mxy;

  BornTerm[CurrentSystem].yyyy+=DDF*Syy*Syy+DF*Myy;
  BornTerm[CurrentSystem].yyzz+=DDF*Syy*Szz;
  BornTerm[CurrentSystem].yyyz+=DDF*Syy*Syz+0.5*DF*Myz;
  BornTerm[CurrentSystem].yyzx+=DDF*Syy*Szx;
  BornTerm[CurrentSystem].yyxy+=DDF*Syy*Sxy+0.5*DF*Mxy;

  BornTerm[CurrentSystem].zzzz+=DDF*Szz*Szz+DF*Mzz;
  BornTerm[CurrentSystem].zzyz+=DDF*Szz*Syz+0.5*DF*Myz;
  BornTerm[CurrentSystem].zzzx+=DDF*Szz*Szx+0.5*DF*Mzx;
  BornTerm[CurrentSystem].zzxy+=DDF*Szz*Sxy;

  BornTerm[CurrentSystem].yzyz+=DDF*Syz*Syz+0.25*DF*(Myy+Mzz);
  BornTerm[CurrentSystem].yzzx+=DDF*Syz*Szx+0.25*DF*Mxy;
  BornTerm[CurrentSystem].yzxy+=DDF*Syz*Sxy+0.25*DF*Mzx;

  BornTerm[CurrentSystem].zxzx+=DDF*Szx*Szx+0.25*DF*(Mzz+Mxx);
  BornTerm[CurrentSystem].zxxy+=DDF*Szx*Sxy+0.25*DF*Myz;

  BornTerm[CurrentSystem].xyxy+=DDF*Sxy*Sxy+0.25*DF*(Mxx+Myy);
}

void ComputeInterVDWBornTerm(void)
{
  int I,J,i,j,ig,jg,ia,ja;
  int typeA,typeB;
  int TypeMolA,TypeMolB;
  REAL rr;
  REAL energy;
  VECTOR posA,posB,dr;
  VECTOR comA,comB;
  REAL DF,DDF;
  int RigidI,RigidJ;
  int ncell,NumberOfCells;
  VECTOR drJI,f;
  REAL scalingA,scalingB;

  if(OmitInterMolecularInteractions) return;

  // replica cells (as in the replica force routines): the pairs of a molecule with the images of molecules of the same
  // type in the other cells are visited twice (I-J and J-I), these count with a factor 1/2
  NumberOfCells=UseReplicas[CurrentSystem]?TotalNumberOfReplicaCells[CurrentSystem]:1;

  // first loop over adsorbate molecules
  for(I=0;I<NumberOfAdsorbateMolecules[CurrentSystem];I++)
  {
    TypeMolA=Adsorbates[CurrentSystem][I].Type;
    for(ig=0;ig<Components[TypeMolA].NumberOfGroups;ig++)
    {
      RigidI=Components[TypeMolA].Groups[ig].Rigid;
      for(ia=0;ia<Components[TypeMolA].Groups[ig].NumberOfGroupAtoms;ia++)
      {
        i=Components[TypeMolA].Groups[ig].Atoms[ia];

        if(RigidI)
          comA=Adsorbates[CurrentSystem][I].Groups[ig].CenterOfMassPosition;
        else
          comA=Adsorbates[CurrentSystem][I].Atoms[i].Position;

        typeA=Adsorbates[CurrentSystem][I].Atoms[i].Type;
        posA=Adsorbates[CurrentSystem][I].Atoms[i].Position;
        scalingA=Adsorbates[CurrentSystem][I].Atoms[i].CFVDWScalingParameter;

        if(!OmitAdsorbateAdsorbateVDWInteractions)
        {
          // second loop over adsorbates
          for(ncell=0;ncell<NumberOfCells;ncell++)
          for(J=(ncell==0)?I+1:0;J<NumberOfAdsorbateMolecules[CurrentSystem];J++)
          {
            TypeMolB=Adsorbates[CurrentSystem][J].Type;
            for(jg=0;jg<Components[TypeMolB].NumberOfGroups;jg++)
            {
              RigidJ=Components[TypeMolB].Groups[jg].Rigid;
              for(ja=0;ja<Components[TypeMolB].Groups[jg].NumberOfGroupAtoms;ja++)
              {
                j=Components[TypeMolB].Groups[jg].Atoms[ja];

                if(RigidJ)
                  comB=Adsorbates[CurrentSystem][J].Groups[jg].CenterOfMassPosition;
                else
                  comB=Adsorbates[CurrentSystem][J].Atoms[j].Position;

                typeB=Adsorbates[CurrentSystem][J].Atoms[j].Type;
                posB=Adsorbates[CurrentSystem][J].Atoms[j].Position;
                scalingB=Adsorbates[CurrentSystem][J].Atoms[j].CFVDWScalingParameter;

                dr.x=posA.x-(posB.x+ReplicaShift[ncell].x);
                dr.y=posA.y-(posB.y+ReplicaShift[ncell].y);
                dr.z=posA.z-(posB.z+ReplicaShift[ncell].z);
                dr=UseReplicas[CurrentSystem]?ApplyReplicaBoundaryCondition(dr):ApplyBoundaryCondition(dr);
                rr=SQR(dr.x)+SQR(dr.y)+SQR(dr.z);

                if(rr<CutOffVDWSquared)
                {
                  PotentialSecondDerivative(typeA,typeB,rr,&energy,&DF,&DDF,scalingA*scalingB);

                  if(ncell>0)
                  {
                    energy*=0.5;
                    DF*=0.5;
                    DDF*=0.5;
                  }

                  // add contribution to the energy
                  UAdsorbateAdsorbateVDW[CurrentSystem]+=energy;

                  f.x=DF*dr.x;
                  f.y=DF*dr.y;
                  f.z=DF*dr.z;

                  // add contribution to the first derivatives
                  Adsorbates[CurrentSystem][I].Atoms[i].Force.x-=f.x;
                  Adsorbates[CurrentSystem][I].Atoms[i].Force.y-=f.y;
                  Adsorbates[CurrentSystem][I].Atoms[i].Force.z-=f.z;

                  Adsorbates[CurrentSystem][J].Atoms[j].Force.x+=f.x;
                  Adsorbates[CurrentSystem][J].Atoms[j].Force.y+=f.y;
                  Adsorbates[CurrentSystem][J].Atoms[j].Force.z+=f.z;

                  // add contribution to the strain derivative tensor
                  StrainDerivativeTensor[CurrentSystem].ax+=f.x*dr.x;
                  StrainDerivativeTensor[CurrentSystem].bx+=f.y*dr.x;
                  StrainDerivativeTensor[CurrentSystem].cx+=f.z*dr.x;

                  StrainDerivativeTensor[CurrentSystem].ay+=f.x*dr.y;
                  StrainDerivativeTensor[CurrentSystem].by+=f.y*dr.y;
                  StrainDerivativeTensor[CurrentSystem].cy+=f.z*dr.y;

                  StrainDerivativeTensor[CurrentSystem].az+=f.x*dr.z;
                  StrainDerivativeTensor[CurrentSystem].bz+=f.y*dr.z;
                  StrainDerivativeTensor[CurrentSystem].cz+=f.z*dr.z;

                  VECTOR dJI;

                  dJI.x=(posB.x-comB.x)-(posA.x-comA.x);
                  dJI.y=(posB.y-comB.y)-(posA.y-comA.y);
                  dJI.z=(posB.z-comB.z)-(posA.z-comA.z);

                  // the corrected com-com distance vector
                  drJI.x=dr.x+(posB.x-comB.x)-(posA.x-comA.x);
                  drJI.y=dr.y+(posB.y-comB.y)-(posA.y-comA.y);
                  drJI.z=dr.z+(posB.z-comB.z)-(posA.z-comA.z);

                  // add the contributions to the Born-term

                  AddRigidContributionToBornTerm(DDF,DF,dr,drJI);

                }
              }
            }
          }
        }

        // second loop over cations
        if(!OmitAdsorbateCationVDWInteractions)
        {
          for(ncell=0;ncell<NumberOfCells;ncell++)
          for(J=0;J<NumberOfCationMolecules[CurrentSystem];J++)
          {
            TypeMolB=Cations[CurrentSystem][J].Type;
            for(jg=0;jg<Components[TypeMolB].NumberOfGroups;jg++)
            {
              RigidJ=Components[TypeMolB].Groups[jg].Rigid;
              for(ja=0;ja<Components[TypeMolB].Groups[jg].NumberOfGroupAtoms;ja++)
              {
                j=Components[TypeMolB].Groups[jg].Atoms[ja];

                if(RigidJ)
                  comB=Cations[CurrentSystem][J].Groups[jg].CenterOfMassPosition;
                else
                  comB=Cations[CurrentSystem][J].Atoms[j].Position;

                typeB=Cations[CurrentSystem][J].Atoms[j].Type;
                posB=Cations[CurrentSystem][J].Atoms[j].Position;
                scalingB=Cations[CurrentSystem][J].Atoms[j].CFVDWScalingParameter;

                dr.x=posA.x-(posB.x+ReplicaShift[ncell].x);
                dr.y=posA.y-(posB.y+ReplicaShift[ncell].y);
                dr.z=posA.z-(posB.z+ReplicaShift[ncell].z);
                dr=UseReplicas[CurrentSystem]?ApplyReplicaBoundaryCondition(dr):ApplyBoundaryCondition(dr);
                rr=SQR(dr.x)+SQR(dr.y)+SQR(dr.z);

                if(rr<CutOffVDWSquared)
                {
                  PotentialSecondDerivative(typeA,typeB,rr,&energy,&DF,&DDF,scalingA*scalingB);

                  // add contribution to the energy
                  UAdsorbateCationVDW[CurrentSystem]+=energy;

                  f.x=DF*dr.x;
                  f.y=DF*dr.y;
                  f.z=DF*dr.z;

                  // add contribution to the first derivatives
                  Adsorbates[CurrentSystem][I].Atoms[i].Force.x-=f.x;
                  Adsorbates[CurrentSystem][I].Atoms[i].Force.y-=f.y;
                  Adsorbates[CurrentSystem][I].Atoms[i].Force.z-=f.z;

                  Cations[CurrentSystem][J].Atoms[j].Force.x+=f.x;
                  Cations[CurrentSystem][J].Atoms[j].Force.y+=f.y;
                  Cations[CurrentSystem][J].Atoms[j].Force.z+=f.z;

                  // add contribution to the strain derivative tensor
                  StrainDerivativeTensor[CurrentSystem].ax+=f.x*dr.x;
                  StrainDerivativeTensor[CurrentSystem].bx+=f.y*dr.x;
                  StrainDerivativeTensor[CurrentSystem].cx+=f.z*dr.x;

                  StrainDerivativeTensor[CurrentSystem].ay+=f.x*dr.y;
                  StrainDerivativeTensor[CurrentSystem].by+=f.y*dr.y;
                  StrainDerivativeTensor[CurrentSystem].cy+=f.z*dr.y;

                  StrainDerivativeTensor[CurrentSystem].az+=f.x*dr.z;
                  StrainDerivativeTensor[CurrentSystem].bz+=f.y*dr.z;
                  StrainDerivativeTensor[CurrentSystem].cz+=f.z*dr.z;

                  VECTOR dJI;

                  dJI.x=(posB.x-comB.x)-(posA.x-comA.x);
                  dJI.y=(posB.y-comB.y)-(posA.y-comA.y);
                  dJI.z=(posB.z-comB.z)-(posA.z-comA.z);

                  // the corrected com-com distance vector
                  drJI.x=dr.x+(posB.x-comB.x)-(posA.x-comA.x);
                  drJI.y=dr.y+(posB.y-comB.y)-(posA.y-comA.y);
                  drJI.z=dr.z+(posB.z-comB.z)-(posA.z-comA.z);

                  // add the contributions to the Born-term
                  AddRigidContributionToBornTerm(DDF,DF,dr,drJI);

                }
              }
            }
          }
        }
      }
    }
  }

  if(!OmitCationCationVDWInteractions)
  {
    // first loop over cation molecules
    for(I=0;I<NumberOfCationMolecules[CurrentSystem];I++)
    {
      TypeMolA=Cations[CurrentSystem][I].Type;
      for(ig=0;ig<Components[TypeMolA].NumberOfGroups;ig++)
      {
        RigidI=Components[TypeMolA].Groups[ig].Rigid;
        for(ia=0;ia<Components[TypeMolA].Groups[ig].NumberOfGroupAtoms;ia++)
        {
          i=Components[TypeMolA].Groups[ig].Atoms[ia];

          if(RigidI)
            comA=Cations[CurrentSystem][I].Groups[ig].CenterOfMassPosition;
          else
            comA=Cations[CurrentSystem][I].Atoms[i].Position;

          typeA=Cations[CurrentSystem][I].Atoms[i].Type;
          posA=Cations[CurrentSystem][I].Atoms[i].Position;
          scalingA=Cations[CurrentSystem][I].Atoms[i].CFVDWScalingParameter;

          // second loop over cation
          for(ncell=0;ncell<NumberOfCells;ncell++)
          for(J=(ncell==0)?I+1:0;J<NumberOfCationMolecules[CurrentSystem];J++)
          {
            TypeMolB=Cations[CurrentSystem][J].Type;
            for(jg=0;jg<Components[TypeMolB].NumberOfGroups;jg++)
            {
              RigidJ=Components[TypeMolB].Groups[jg].Rigid;
              for(ja=0;ja<Components[TypeMolB].Groups[jg].NumberOfGroupAtoms;ja++)
              {
                j=Components[TypeMolB].Groups[jg].Atoms[ja];

                if(RigidJ)
                  comB=Cations[CurrentSystem][J].Groups[jg].CenterOfMassPosition;
                else
                  comB=Cations[CurrentSystem][J].Atoms[j].Position;

                typeB=Cations[CurrentSystem][J].Atoms[j].Type;
                posB=Cations[CurrentSystem][J].Atoms[j].Position;

                dr.x=posA.x-(posB.x+ReplicaShift[ncell].x);
                dr.y=posA.y-(posB.y+ReplicaShift[ncell].y);
                dr.z=posA.z-(posB.z+ReplicaShift[ncell].z);
                dr=UseReplicas[CurrentSystem]?ApplyReplicaBoundaryCondition(dr):ApplyBoundaryCondition(dr);
                rr=SQR(dr.x)+SQR(dr.y)+SQR(dr.z);

                if(rr<CutOffVDWSquared)
                {
                  scalingB=Cations[CurrentSystem][J].Atoms[j].CFVDWScalingParameter;

                  PotentialSecondDerivative(typeA,typeB,rr,&energy,&DF,&DDF,scalingA*scalingB);

                  if(ncell>0)
                  {
                    energy*=0.5;
                    DF*=0.5;
                    DDF*=0.5;
                  }

                  // add contribution to the energy
                  UCationCationVDW[CurrentSystem]+=energy;

                  f.x=DF*dr.x;
                  f.y=DF*dr.y;
                  f.z=DF*dr.z;

                  // add contribution to the first derivatives
                  Cations[CurrentSystem][I].Atoms[i].Force.x-=f.x;
                  Cations[CurrentSystem][I].Atoms[i].Force.y-=f.y;
                  Cations[CurrentSystem][I].Atoms[i].Force.z-=f.z;

                  Cations[CurrentSystem][J].Atoms[j].Force.x+=f.x;
                  Cations[CurrentSystem][J].Atoms[j].Force.y+=f.y;
                  Cations[CurrentSystem][J].Atoms[j].Force.z+=f.z;

                  // add contribution to the strain derivative tensor
                  StrainDerivativeTensor[CurrentSystem].ax+=f.x*dr.x;
                  StrainDerivativeTensor[CurrentSystem].bx+=f.y*dr.x;
                  StrainDerivativeTensor[CurrentSystem].cx+=f.z*dr.x;

                  StrainDerivativeTensor[CurrentSystem].ay+=f.x*dr.y;
                  StrainDerivativeTensor[CurrentSystem].by+=f.y*dr.y;
                  StrainDerivativeTensor[CurrentSystem].cy+=f.z*dr.y;

                  StrainDerivativeTensor[CurrentSystem].az+=f.x*dr.z;
                  StrainDerivativeTensor[CurrentSystem].bz+=f.y*dr.z;
                  StrainDerivativeTensor[CurrentSystem].cz+=f.z*dr.z;

                  VECTOR dJI;

                  dJI.x=(posB.x-comB.x)-(posA.x-comA.x);
                  dJI.y=(posB.y-comB.y)-(posA.y-comA.y);
                  dJI.z=(posB.z-comB.z)-(posA.z-comA.z);

                  // the corrected com-com distance vector
                  drJI.x=dr.x+(posB.x-comB.x)-(posA.x-comA.x);
                  drJI.y=dr.y+(posB.y-comB.y)-(posA.y-comA.y);
                  drJI.z=dr.z+(posB.z-comB.z)-(posA.z-comA.z);

                  // add the contributions to the Born-term
                  AddRigidContributionToBornTerm(DDF,DF,dr,drJI);
                }
              }
            }
          }
        }
      }
    }
  }
}


void ComputeInterChargeChargeBornTerm(void)
{
  int I,J,i,j,ig,jg,ia,ja;
  int typeA,typeB;
  int TypeMolA,TypeMolB;
  REAL rr,energy;
  REAL chargeA,chargeB;
  VECTOR posA,posB,dr;
  VECTOR comA,comB;
  REAL DF,DDF;
  int RigidI,RigidJ;
  int ncell,NumberOfCells;
  VECTOR drJI,f;

  if(ChargeMethod==NONE) return;
  if(OmitInterMolecularInteractions) return;

  // replica cells (as in the replica force routines): the pairs of a molecule with the images of molecules of the same
  // type in the other cells are visited twice (I-J and J-I), these count with a factor 1/2
  NumberOfCells=UseReplicas[CurrentSystem]?TotalNumberOfReplicaCells[CurrentSystem]:1;

  // first loop over adsorbate molecules
  for(I=0;I<NumberOfAdsorbateMolecules[CurrentSystem];I++)
  {
    TypeMolA=Adsorbates[CurrentSystem][I].Type;
    for(ig=0;ig<Components[TypeMolA].NumberOfGroups;ig++)
    {
      RigidI=Components[TypeMolA].Groups[ig].Rigid;
      for(ia=0;ia<Components[TypeMolA].Groups[ig].NumberOfGroupAtoms;ia++)
      {
        i=Components[TypeMolA].Groups[ig].Atoms[ia];

        if(RigidI)
          comA=Adsorbates[CurrentSystem][I].Groups[ig].CenterOfMassPosition;
        else
          comA=Adsorbates[CurrentSystem][I].Atoms[i].Position;

        typeA=Adsorbates[CurrentSystem][I].Atoms[i].Type;
        chargeA=Adsorbates[CurrentSystem][I].Atoms[i].CFChargeScalingParameter*Adsorbates[CurrentSystem][I].Atoms[i].Charge;
        posA=Adsorbates[CurrentSystem][I].Atoms[i].Position;

        if(!OmitAdsorbateAdsorbateCoulombInteractions)
        {
          // second loop over adsorbates
          for(ncell=0;ncell<NumberOfCells;ncell++)
          for(J=(ncell==0)?I+1:0;J<NumberOfAdsorbateMolecules[CurrentSystem];J++)
          {
            TypeMolB=Adsorbates[CurrentSystem][J].Type;
            for(jg=0;jg<Components[TypeMolB].NumberOfGroups;jg++)
            {
              RigidJ=Components[TypeMolB].Groups[jg].Rigid;
              for(ja=0;ja<Components[TypeMolB].Groups[jg].NumberOfGroupAtoms;ja++)
              {
                j=Components[TypeMolB].Groups[jg].Atoms[ja];

                if(RigidJ)
                  comB=Adsorbates[CurrentSystem][J].Groups[jg].CenterOfMassPosition;
                else
                  comB=Adsorbates[CurrentSystem][J].Atoms[j].Position;

                typeB=Adsorbates[CurrentSystem][J].Atoms[j].Type;
                chargeB=Adsorbates[CurrentSystem][J].Atoms[j].CFChargeScalingParameter*Adsorbates[CurrentSystem][J].Atoms[j].Charge;
                posB=Adsorbates[CurrentSystem][J].Atoms[j].Position;

                dr.x=posA.x-(posB.x+ReplicaShift[ncell].x);
                dr.y=posA.y-(posB.y+ReplicaShift[ncell].y);
                dr.z=posA.z-(posB.z+ReplicaShift[ncell].z);
                dr=UseReplicas[CurrentSystem]?ApplyReplicaBoundaryCondition(dr):ApplyBoundaryCondition(dr);
                rr=SQR(dr.x)+SQR(dr.y)+SQR(dr.z);

                if(rr<CutOffChargeChargeSquared[CurrentSystem])
                {
                  PotentialSecondDerivativeCoulombic(chargeA,chargeB,rr,&energy,&DF,&DDF);

                  if(ncell>0)
                  {
                    energy*=0.5;
                    DF*=0.5;
                    DDF*=0.5;
                  }

                  UAdsorbateAdsorbateChargeChargeReal[CurrentSystem]+=energy;

                  f.x=DF*dr.x;
                  f.y=DF*dr.y;
                  f.z=DF*dr.z;

                  // add contribution to the first derivatives
                  Adsorbates[CurrentSystem][I].Atoms[i].Force.x-=f.x;
                  Adsorbates[CurrentSystem][I].Atoms[i].Force.y-=f.y;
                  Adsorbates[CurrentSystem][I].Atoms[i].Force.z-=f.z;

                  Adsorbates[CurrentSystem][J].Atoms[j].Force.x+=f.x;
                  Adsorbates[CurrentSystem][J].Atoms[j].Force.y+=f.y;
                  Adsorbates[CurrentSystem][J].Atoms[j].Force.z+=f.z;

                  // add contribution to the strain derivative tensor
                  StrainDerivativeTensor[CurrentSystem].ax+=f.x*dr.x;
                  StrainDerivativeTensor[CurrentSystem].bx+=f.y*dr.x;
                  StrainDerivativeTensor[CurrentSystem].cx+=f.z*dr.x;

                  StrainDerivativeTensor[CurrentSystem].ay+=f.x*dr.y;
                  StrainDerivativeTensor[CurrentSystem].by+=f.y*dr.y;
                  StrainDerivativeTensor[CurrentSystem].cy+=f.z*dr.y;

                  StrainDerivativeTensor[CurrentSystem].az+=f.x*dr.z;
                  StrainDerivativeTensor[CurrentSystem].bz+=f.y*dr.z;
                  StrainDerivativeTensor[CurrentSystem].cz+=f.z*dr.z;

                  VECTOR dJI;

                  dJI.x=(posB.x-comB.x)-(posA.x-comA.x);
                  dJI.y=(posB.y-comB.y)-(posA.y-comA.y);
                  dJI.z=(posB.z-comB.z)-(posA.z-comA.z);

                  // the corrected com-com distance vector
                  drJI.x=dr.x+(posB.x-comB.x)-(posA.x-comA.x);
                  drJI.y=dr.y+(posB.y-comB.y)-(posA.y-comA.y);
                  drJI.z=dr.z+(posB.z-comB.z)-(posA.z-comA.z);

                  // add the contributions to the Born-term
                  AddRigidContributionToBornTerm(DDF,DF,dr,drJI);

                }
              }
            }
          }
        }

        // second loop over cations
        if(!OmitAdsorbateCationCoulombInteractions)
        {
          for(ncell=0;ncell<NumberOfCells;ncell++)
          for(J=0;J<NumberOfCationMolecules[CurrentSystem];J++)
          {
            TypeMolB=Cations[CurrentSystem][J].Type;
            for(jg=0;jg<Components[TypeMolB].NumberOfGroups;jg++)
            {
              RigidJ=Components[TypeMolB].Groups[jg].Rigid;
              for(ja=0;ja<Components[TypeMolB].Groups[jg].NumberOfGroupAtoms;ja++)
              {
                j=Components[TypeMolB].Groups[jg].Atoms[ja];

                if(RigidJ)
                  comB=Cations[CurrentSystem][J].Groups[jg].CenterOfMassPosition;
                else
                  comB=Cations[CurrentSystem][J].Atoms[j].Position;

                typeB=Cations[CurrentSystem][J].Atoms[j].Type;
                chargeB=Cations[CurrentSystem][J].Atoms[j].CFChargeScalingParameter*Cations[CurrentSystem][J].Atoms[j].Charge;
                posB=Cations[CurrentSystem][J].Atoms[j].Position;

                dr.x=posA.x-(posB.x+ReplicaShift[ncell].x);
                dr.y=posA.y-(posB.y+ReplicaShift[ncell].y);
                dr.z=posA.z-(posB.z+ReplicaShift[ncell].z);
                dr=UseReplicas[CurrentSystem]?ApplyReplicaBoundaryCondition(dr):ApplyBoundaryCondition(dr);
                rr=SQR(dr.x)+SQR(dr.y)+SQR(dr.z);

                if(rr<CutOffChargeChargeSquared[CurrentSystem])
                {
                  PotentialSecondDerivativeCoulombic(chargeA,chargeB,rr,&energy,&DF,&DDF);

                  UAdsorbateCationChargeChargeReal[CurrentSystem]+=energy;

                  f.x=DF*dr.x;
                  f.y=DF*dr.y;
                  f.z=DF*dr.z;

                  // add contribution to the first derivatives
                  Adsorbates[CurrentSystem][I].Atoms[i].Force.x-=f.x;
                  Adsorbates[CurrentSystem][I].Atoms[i].Force.y-=f.y;
                  Adsorbates[CurrentSystem][I].Atoms[i].Force.z-=f.z;

                  Cations[CurrentSystem][J].Atoms[j].Force.x+=f.x;
                  Cations[CurrentSystem][J].Atoms[j].Force.y+=f.y;
                  Cations[CurrentSystem][J].Atoms[j].Force.z+=f.z;

                  // add contribution to the strain derivative tensor
                  StrainDerivativeTensor[CurrentSystem].ax+=f.x*dr.x;
                  StrainDerivativeTensor[CurrentSystem].bx+=f.y*dr.x;
                  StrainDerivativeTensor[CurrentSystem].cx+=f.z*dr.x;

                  StrainDerivativeTensor[CurrentSystem].ay+=f.x*dr.y;
                  StrainDerivativeTensor[CurrentSystem].by+=f.y*dr.y;
                  StrainDerivativeTensor[CurrentSystem].cy+=f.z*dr.y;

                  StrainDerivativeTensor[CurrentSystem].az+=f.x*dr.z;
                  StrainDerivativeTensor[CurrentSystem].bz+=f.y*dr.z;
                  StrainDerivativeTensor[CurrentSystem].cz+=f.z*dr.z;

                  VECTOR dJI;

                  dJI.x=(posB.x-comB.x)-(posA.x-comA.x);
                  dJI.y=(posB.y-comB.y)-(posA.y-comA.y);
                  dJI.z=(posB.z-comB.z)-(posA.z-comA.z);

                  // the corrected com-com distance vector
                  drJI.x=dr.x+(posB.x-comB.x)-(posA.x-comA.x);
                  drJI.y=dr.y+(posB.y-comB.y)-(posA.y-comA.y);
                  drJI.z=dr.z+(posB.z-comB.z)-(posA.z-comA.z);

                  // add the contributions to the Born-term
                  AddRigidContributionToBornTerm(DDF,DF,dr,drJI);

                }
              }
            }
          }
        }
      }
    }
  }

  if(!OmitCationCationCoulombInteractions)
  {
    // first loop over cation molecules
    for(I=0;I<NumberOfCationMolecules[CurrentSystem];I++)
    {
      TypeMolA=Cations[CurrentSystem][I].Type;
      for(ig=0;ig<Components[TypeMolA].NumberOfGroups;ig++)
      {
        RigidI=Components[TypeMolA].Groups[ig].Rigid;
        for(ia=0;ia<Components[TypeMolA].Groups[ig].NumberOfGroupAtoms;ia++)
        {
          i=Components[TypeMolA].Groups[ig].Atoms[ia];

          if(RigidI)
            comA=Cations[CurrentSystem][I].Groups[ig].CenterOfMassPosition;
          else
            comA=Cations[CurrentSystem][I].Atoms[i].Position;

          typeA=Cations[CurrentSystem][I].Atoms[i].Type;
          chargeA=Cations[CurrentSystem][I].Atoms[i].CFChargeScalingParameter*Cations[CurrentSystem][I].Atoms[i].Charge;
          posA=Cations[CurrentSystem][I].Atoms[i].Position;

          // second loop over cation
          for(ncell=0;ncell<NumberOfCells;ncell++)
          for(J=(ncell==0)?I+1:0;J<NumberOfCationMolecules[CurrentSystem];J++)
          {
            TypeMolB=Cations[CurrentSystem][J].Type;
            for(jg=0;jg<Components[TypeMolB].NumberOfGroups;jg++)
            {
              RigidJ=Components[TypeMolB].Groups[jg].Rigid;
              for(ja=0;ja<Components[TypeMolB].Groups[jg].NumberOfGroupAtoms;ja++)
              {
                j=Components[TypeMolB].Groups[jg].Atoms[ja];

                if(RigidJ)
                  comB=Cations[CurrentSystem][J].Groups[jg].CenterOfMassPosition;
                else
                  comB=Cations[CurrentSystem][J].Atoms[j].Position;

                typeB=Cations[CurrentSystem][J].Atoms[j].Type;
                chargeB=Cations[CurrentSystem][J].Atoms[j].CFChargeScalingParameter*Cations[CurrentSystem][J].Atoms[j].Charge;
                posB=Cations[CurrentSystem][J].Atoms[j].Position;

                dr.x=posA.x-(posB.x+ReplicaShift[ncell].x);
                dr.y=posA.y-(posB.y+ReplicaShift[ncell].y);
                dr.z=posA.z-(posB.z+ReplicaShift[ncell].z);
                dr=UseReplicas[CurrentSystem]?ApplyReplicaBoundaryCondition(dr):ApplyBoundaryCondition(dr);
                rr=SQR(dr.x)+SQR(dr.y)+SQR(dr.z);

                if(rr<CutOffChargeChargeSquared[CurrentSystem])
                {
                  PotentialSecondDerivativeCoulombic(chargeA,chargeB,rr,&energy,&DF,&DDF);

                  if(ncell>0)
                  {
                    energy*=0.5;
                    DF*=0.5;
                    DDF*=0.5;
                  }

                  // add contribution to the energy
                  UCationCationChargeChargeReal[CurrentSystem]+=energy;

                  f.x=DF*dr.x;
                  f.y=DF*dr.y;
                  f.z=DF*dr.z;

                  // add contribution to the first derivatives
                  Cations[CurrentSystem][I].Atoms[i].Force.x-=f.x;
                  Cations[CurrentSystem][I].Atoms[i].Force.y-=f.y;
                  Cations[CurrentSystem][I].Atoms[i].Force.z-=f.z;

                  Cations[CurrentSystem][J].Atoms[j].Force.x+=f.x;
                  Cations[CurrentSystem][J].Atoms[j].Force.y+=f.y;
                  Cations[CurrentSystem][J].Atoms[j].Force.z+=f.z;

                  // add contribution to the strain derivative tensor
                  StrainDerivativeTensor[CurrentSystem].ax+=f.x*dr.x;
                  StrainDerivativeTensor[CurrentSystem].bx+=f.y*dr.x;
                  StrainDerivativeTensor[CurrentSystem].cx+=f.z*dr.x;

                  StrainDerivativeTensor[CurrentSystem].ay+=f.x*dr.y;
                  StrainDerivativeTensor[CurrentSystem].by+=f.y*dr.y;
                  StrainDerivativeTensor[CurrentSystem].cy+=f.z*dr.y;

                  StrainDerivativeTensor[CurrentSystem].az+=f.x*dr.z;
                  StrainDerivativeTensor[CurrentSystem].bz+=f.y*dr.z;
                  StrainDerivativeTensor[CurrentSystem].cz+=f.z*dr.z;

                  VECTOR dJI;

                  dJI.x=(posB.x-comB.x)-(posA.x-comA.x);
                  dJI.y=(posB.y-comB.y)-(posA.y-comA.y);
                  dJI.z=(posB.z-comB.z)-(posA.z-comA.z);

                  // the corrected com-com distance vector
                  drJI.x=dr.x+(posB.x-comB.x)-(posA.x-comA.x);
                  drJI.y=dr.y+(posB.y-comB.y)-(posA.y-comA.y);
                  drJI.z=dr.z+(posB.z-comB.z)-(posA.z-comA.z);

                  // add the contributions to the Born-term
                  AddRigidContributionToBornTerm(DDF,DF,dr,drJI);
                }
              }
            }
          }
        }
      }
    }
  }

  // Wolf's method: self-term per molecule (position independent, no contribution to the derivatives),
  // as in 'CalculateTotalInterChargeChargeCoulombForce'
  for(I=0;I<NumberOfAdsorbateMolecules[CurrentSystem];I++)
    UAdsorbateAdsorbateChargeChargeReal[CurrentSystem]+=CalculateInterChargeChargeWolfSelfEnergyAdsorbate(I);
  for(I=0;I<NumberOfCationMolecules[CurrentSystem];I++)
    UCationCationChargeChargeReal[CurrentSystem]+=CalculateInterChargeChargeWolfSelfEnergyCation(I);
}


