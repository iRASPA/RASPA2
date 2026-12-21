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

#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "constants.h"
#include "simulation.h"
#include "molecule.h"
#include "utils.h"
#include "potentials.h"
#include "framework.h"
#include "ewald.h"
#include "strain_derivatives.h"

STRAIN_HD HDConstant(REAL c)
{
  STRAIN_HD r;
  memset(&r,0,sizeof(STRAIN_HD));
  r.v=c;
  return r;
}

STRAIN_HD HDAdd(STRAIN_HD a,STRAIN_HD b)
{
  int p,q;
  a.v+=b.v;
  for(p=0;p<9;p++)
  {
    a.g[p]+=b.g[p];
    for(q=0;q<9;q++) a.h[p][q]+=b.h[p][q];
  }
  return a;
}

STRAIN_HD HDScale(STRAIN_HD a,REAL c)
{
  int p,q;
  a.v*=c;
  for(p=0;p<9;p++)
  {
    a.g[p]*=c;
    for(q=0;q<9;q++) a.h[p][q]*=c;
  }
  return a;
}

STRAIN_HD HDMul(STRAIN_HD a,STRAIN_HD b)
{
  int p,q;
  STRAIN_HD r;
  r.v=a.v*b.v;
  for(p=0;p<9;p++)
  {
    r.g[p]=a.v*b.g[p]+b.v*a.g[p];
    for(q=0;q<9;q++)
      r.h[p][q]=a.v*b.h[p][q]+b.v*a.h[p][q]+a.g[p]*b.g[q]+b.g[p]*a.g[q];
  }
  return r;
}

// f(a) with f0=f(a.v), f1=f'(a.v), f2=f''(a.v)
STRAIN_HD HDFunction(STRAIN_HD a,REAL f0,REAL f1,REAL f2)
{
  int p,q;
  STRAIN_HD r;
  r.v=f0;
  for(p=0;p<9;p++)
  {
    r.g[p]=f1*a.g[p];
    for(q=0;q<9;q++)
      r.h[p][q]=f1*a.h[p][q]+f2*a.g[p]*a.g[q];
  }
  return r;
}

STRAIN_HD HDInverse(STRAIN_HD a)
{
  REAL x=a.v;
  return HDFunction(a,1.0/x,-1.0/(x*x),2.0/(x*x*x));
}

STRAIN_HD HDInverseSqrt(STRAIN_HD a)
{
  REAL x=a.v,s=sqrt(x);
  return HDFunction(a,1.0/s,-0.5/(x*s),0.75/(x*x*s));
}

// the vector X(eps)=h.XS+XO (XS is strained, XO is not), with h=1+eps
void HDStrainedVector(VECTOR XS,VECTOR XO,STRAIN_HD x[3])
{
  int m,b;
  REAL xs[3]={XS.x,XS.y,XS.z};
  REAL xo[3]={XO.x,XO.y,XO.z};

  for(m=0;m<3;m++)
  {
    x[m]=HDConstant(xs[m]+xo[m]);
    for(b=0;b<3;b++)
      x[m].g[3*m+b]=xs[b];
  }
}

STRAIN_HD HDDot(STRAIN_HD a[3],STRAIN_HD b[3])
{
  return HDAdd(HDAdd(HDMul(a[0],b[0]),HDMul(a[1],b[1])),HDMul(a[2],b[2]));
}

// adds the Born term of an energy U(eps): the part symmetric in (ab) and in (cd), plus the stress-term of the
// Born-term convention used in RASPA (as in 'AddContributionToBornTerm' and 'AddRigidContributionToBornTerm')
void HDAddToBornTerm(STRAIN_HD U)
{
  int a,b,c,d;
  REAL sym[3][3],C[3][3][3][3];

  for(a=0;a<3;a++)
    for(b=0;b<3;b++)
      sym[a][b]=0.5*(U.g[3*a+b]+U.g[3*b+a]);
  for(a=0;a<3;a++) for(b=0;b<3;b++) for(c=0;c<3;c++) for(d=0;d<3;d++)
    C[a][b][c][d]=0.25*(U.h[3*a+b][3*c+d]+U.h[3*b+a][3*c+d]+U.h[3*a+b][3*d+c]+U.h[3*b+a][3*d+c])+
                  0.25*(((a==c)?sym[b][d]:0.0)+((b==c)?sym[a][d]:0.0)+((a==d)?sym[b][c]:0.0)+((b==d)?sym[a][c]:0.0));

  BornTerm[CurrentSystem].xxxx+=C[0][0][0][0];
  BornTerm[CurrentSystem].xxyy+=C[0][0][1][1];
  BornTerm[CurrentSystem].xxzz+=C[0][0][2][2];
  BornTerm[CurrentSystem].xxyz+=C[0][0][1][2];
  BornTerm[CurrentSystem].xxzx+=C[0][0][2][0];
  BornTerm[CurrentSystem].xxxy+=C[0][0][0][1];
  BornTerm[CurrentSystem].yyyy+=C[1][1][1][1];
  BornTerm[CurrentSystem].yyzz+=C[1][1][2][2];
  BornTerm[CurrentSystem].yyyz+=C[1][1][1][2];
  BornTerm[CurrentSystem].yyzx+=C[1][1][2][0];
  BornTerm[CurrentSystem].yyxy+=C[1][1][0][1];
  BornTerm[CurrentSystem].zzzz+=C[2][2][2][2];
  BornTerm[CurrentSystem].zzyz+=C[2][2][1][2];
  BornTerm[CurrentSystem].zzzx+=C[2][2][2][0];
  BornTerm[CurrentSystem].zzxy+=C[2][2][0][1];
  BornTerm[CurrentSystem].yzyz+=C[1][2][1][2];
  BornTerm[CurrentSystem].yzzx+=C[1][2][2][0];
  BornTerm[CurrentSystem].yzxy+=C[1][2][0][1];
  BornTerm[CurrentSystem].zxzx+=C[2][0][2][0];
  BornTerm[CurrentSystem].zxxy+=C[2][0][0][1];
  BornTerm[CurrentSystem].xyxy+=C[0][1][0][1];
}

// the strained part 'R' (center-of-mass of a rigid group, or the position of a flexible atom) and the rigid offset 'o'
// (position minus center-of-mass, zero for a flexible atom) of atom 'a' of a molecule
void StrainedPartAndOffset(int Type,GROUP *Groups,ATOM *Atoms,int a,VECTOR *R,VECTOR *o)
{
  int g=Components[Type].group[a];
  VECTOR pos=Atoms[a].Position;

  if(Components[Type].Groups[g].Rigid)
  {
    *R=Groups[g].CenterOfMassPosition;
    o->x=pos.x-R->x; o->y=pos.y-R->y; o->z=pos.z-R->z;
  }
  else
  {
    *R=pos;
    o->x=o->y=o->z=0.0;
  }
}

int AtomInRigidGroup(int Type,int a)
{
  return Components[Type].Groups[Components[Type].group[a]].Rigid;
}

// the vector posA-posB of a molecule as a function of strain
void MoleculeVectorStrain(int Type,GROUP *Groups,ATOM *Atoms,int A,int B,STRAIN_HD x[3])
{
  VECTOR RA,RB,oA,oB,XS,XO;

  StrainedPartAndOffset(Type,Groups,Atoms,A,&RA,&oA);
  StrainedPartAndOffset(Type,Groups,Atoms,B,&RB,&oB);
  XS.x=RA.x-RB.x; XS.y=RA.y-RB.y; XS.z=RA.z-RB.z;
  XO.x=oA.x-oB.x; XO.y=oA.y-oB.y; XO.z=oA.z-oB.z;
  HDStrainedVector(XS,XO,x);
}

// Born term of a pair potential U(r) of atoms A and B of a molecule (DF=U'/r, DDF=(U'/r)'/r);
// along the strain path of rigid groups when one of the atoms is part of a rigid group
void AddPairBornTermMolecule(int Type,GROUP *Groups,ATOM *Atoms,int A,int B,REAL DDF,REAL DF,VECTOR dr)
{
  STRAIN_HD x[3];

  if(!(AtomInRigidGroup(Type,A)||AtomInRigidGroup(Type,B)))
  {
    AddContributionToBornTerm(DDF,DF,dr);
    return;
  }
  // U as a function of rr=r^2: dU/drr=DF/2, d2U/drr2=DDF/4
  MoleculeVectorStrain(Type,Groups,Atoms,A,B,x);
  HDAddToBornTerm(HDFunction(HDDot(x,x),0.0,0.5*DF,0.25*DDF));
}

// Born term of a bend potential U(cos(theta)) (DF=dU/dcos, DDF=d2U/dcos2), theta the angle A-B-C
void AddBendBornTermMolecule(int Type,GROUP *Groups,ATOM *Atoms,int A,int B,int C,REAL DDF,REAL DF)
{
  STRAIN_HD u[3],v[3],CosTheta;

  MoleculeVectorStrain(Type,Groups,Atoms,A,B,u);
  MoleculeVectorStrain(Type,Groups,Atoms,C,B,v);
  CosTheta=HDMul(HDDot(u,v),HDInverseSqrt(HDMul(HDDot(u,u),HDDot(v,v))));
  HDAddToBornTerm(HDFunction(CosTheta,0.0,DF,DDF));
}

// Born term of a (improper) torsion potential U(cos(phi)) (DF=dU/dcos, DDF=d2U/dcos2), phi the dihedral A-B-C-D
// in the convention of the torsion routines: cos(phi)=dr.ds with dr, ds the parts of Rab and Rdc perpendicular to Rcb
void AddTorsionBornTermMolecule(int Type,GROUP *Groups,ATOM *Atoms,int A,int B,int C,int D,REAL DDF,REAL DF)
{
  STRAIN_HD ab[3],cb[3],dc[3],e2,p,q,inv_e2,num,dr2,ds2,CosPhi;

  MoleculeVectorStrain(Type,Groups,Atoms,A,B,ab);
  MoleculeVectorStrain(Type,Groups,Atoms,C,B,cb);
  MoleculeVectorStrain(Type,Groups,Atoms,D,C,dc);
  e2=HDDot(cb,cb);
  inv_e2=HDInverse(e2);
  p=HDDot(ab,cb);
  q=HDDot(dc,cb);
  num=HDAdd(HDDot(ab,dc),HDScale(HDMul(HDMul(p,q),inv_e2),-1.0));
  dr2=HDAdd(HDDot(ab,ab),HDScale(HDMul(HDMul(p,p),inv_e2),-1.0));
  ds2=HDAdd(HDDot(dc,dc),HDScale(HDMul(HDMul(q,q),inv_e2),-1.0));
  // the dihedral is undefined for a linear bend angle: no contribution
  if((dr2.v<1.0e-14*HDDot(ab,ab).v)||(ds2.v<1.0e-14*HDDot(dc,dc).v)) return;
  CosPhi=HDMul(num,HDInverseSqrt(HDMul(dr2,ds2)));
  HDAddToBornTerm(HDFunction(CosPhi,0.0,DF,DDF));
}

STRAIN_CONTEXT MoleculeStrainContext(int Type,GROUP *Groups,ATOM *Atoms)
{
  STRAIN_CONTEXT c;
  c.framework=FALSE; c.f1=0; c.Type=Type; c.Groups=Groups; c.Atoms=Atoms;
  return c;
}

STRAIN_CONTEXT FrameworkStrainContext(int f1)
{
  STRAIN_CONTEXT c;
  c.framework=TRUE; c.f1=f1; c.Type=0; c.Groups=NULL; c.Atoms=Framework[CurrentSystem].Atoms[f1];
  return c;
}

// the vector posA-posB as a function of strain
void StrainVector(STRAIN_CONTEXT *ctx,int A,int B,STRAIN_HD x[3])
{
  VECTOR dr,zero={0.0,0.0,0.0};

  if(ctx->framework)
  {
    dr.x=ctx->Atoms[A].Position.x-ctx->Atoms[B].Position.x;
    dr.y=ctx->Atoms[A].Position.y-ctx->Atoms[B].Position.y;
    dr.z=ctx->Atoms[A].Position.z-ctx->Atoms[B].Position.z;
    dr=ApplyBoundaryCondition(dr);
    HDStrainedVector(dr,zero,x);
  }
  else
    MoleculeVectorStrain(ctx->Type,ctx->Groups,ctx->Atoms,A,B,x);
}

static STRAIN_HD HDSqrt(STRAIN_HD a)
{
  REAL s=sqrt(a.v);
  return HDFunction(a,s,0.5/s,-0.25/(a.v*s));
}

static STRAIN_HD HDLength(STRAIN_HD x[3])
{
  return HDSqrt(HDDot(x,x));
}

// acos(c) (with the same guard of sin as in the force routines)
static STRAIN_HD HDAcos(STRAIN_HD c)
{
  REAL x=MIN2(1.0,MAX2(-1.0,c.v));
  REAL s=MAX2((REAL)1.0e-8,sqrt(1.0-x*x));
  return HDFunction(c,acos(x),-1.0/s,-x/(s*s*s));
}

static STRAIN_HD HDExp(STRAIN_HD a)
{
  REAL e=exp(a.v);
  return HDFunction(a,e,e,e);
}

static STRAIN_HD HDPower(STRAIN_HD a,REAL n)
{
  return HDFunction(a,pow(a.v,n),n*pow(a.v,n-1.0),n*(n-1.0)*pow(a.v,n-2.0));
}

static STRAIN_HD HDCos(STRAIN_HD a)
{
  return HDFunction(a,cos(a.v),-sin(a.v),-cos(a.v));
}

static STRAIN_HD HDAddConstant(STRAIN_HD a,REAL c)
{
  a.v+=c;
  return a;
}

// the smoothing function of 'utils.c' (Smoothing, SmoothingDerivative) as a function of strain
static STRAIN_HD HDSmoothing(STRAIN_HD theta)
{
  REAL on=170.0*DEG2RAD,off=180.0*DEG2RAD;
  REAL t=theta.v;

  if(t<on) return HDConstant(1.0);
  return HDFunction(theta,SQR(off-t)*(off+2.0*t-3.0*on)/CUBE(off-on),6.0*(off-t)*(on-t)/CUBE(off-on),6.0*(2.0*t-off-on)/CUBE(off-on));
}

// the angle between the vectors u and v
static STRAIN_HD HDAngle(STRAIN_HD u[3],STRAIN_HD v[3])
{
  return HDAcos(HDMul(HDDot(u,v),HDInverseSqrt(HDMul(HDDot(u,u),HDDot(v,v)))));
}

// cos(phi) of the dihedral A-B-C-D in the convention of the torsion routines (ab=A-B, cb=C-B, dc=D-C)
static STRAIN_HD HDCosDihedral(STRAIN_HD ab[3],STRAIN_HD cb[3],STRAIN_HD dc[3],int *defined)
{
  STRAIN_HD e2,p,q,inv_e2,num,dr2,ds2;

  e2=HDDot(cb,cb);
  inv_e2=HDInverse(e2);
  p=HDDot(ab,cb);
  q=HDDot(dc,cb);
  num=HDAdd(HDDot(ab,dc),HDScale(HDMul(HDMul(p,q),inv_e2),-1.0));
  dr2=HDAdd(HDDot(ab,ab),HDScale(HDMul(HDMul(p,p),inv_e2),-1.0));
  ds2=HDAdd(HDDot(dc,dc),HDScale(HDMul(HDMul(q,q),inv_e2),-1.0));
  // the dihedral is undefined for a linear bend angle (as in the energy routines): no contribution
  if((dr2.v<1.0e-14*HDDot(ab,ab).v)||(ds2.v<1.0e-14*HDDot(dc,dc).v)) { *defined=FALSE; return HDConstant(0.0); }
  *defined=TRUE;
  return HDMul(num,HDInverseSqrt(HDMul(dr2,ds2)));
}

static STRAIN_HD HDCross(STRAIN_HD a[3],STRAIN_HD b[3],int k)
{
  int i=(k+1)%3,j=(k+2)%3;
  return HDAdd(HDMul(a[i],b[j]),HDScale(HDMul(a[j],b[i]),-1.0));
}

void AddInversionBendBornTerm(STRAIN_CONTEXT *ctx,int type,REAL *parms,int A,int B,int C,int D)
{
  STRAIN_HD Rab[3],Rbc[3],Rbd[3],Rcd[3],Rad[3],w[3],c,e,s2,SinChi,CosChi,Chi,U,t,t2,poly;
  REAL x;
  int k;

  StrainVector(ctx,A,B,Rab);
  StrainVector(ctx,C,B,Rbc);
  StrainVector(ctx,D,B,Rbd);
  StrainVector(ctx,D,C,Rcd);
  StrainVector(ctx,D,A,Rad);

  switch(type)
  {
    case HARMONIC_INVERSION:
    case HARMONIC_COSINE_INVERSION:
    case PLANAR_INVERSION:
      c=HDAdd(HDMul(HDDot(Rbc,Rbc),HDDot(Rbd,Rbd)),HDScale(HDMul(HDDot(Rbc,Rbd),HDDot(Rbc,Rbd)),-1.0));
      break;
    default:
      c=HDAdd(HDMul(HDDot(Rcd,Rcd),HDDot(Rad,Rad)),HDScale(HDMul(HDDot(Rad,Rcd),HDDot(Rad,Rcd)),-1.0));
      break;
  }
  // e=Rab.(Rbd x Rbc), sin(chi)=e/sqrt(c rab^2), cos(chi)=sqrt(1-sin^2(chi)) (chi in [0,pi/2] as in the energy routines)
  // chi itself is computed as |asin(sin(chi))|, which is smooth at the planar geometry (acos(cos(chi)) is not)
  for(k=0;k<3;k++) w[k]=HDCross(Rbd,Rbc,k);
  e=HDDot(Rab,w);
  SinChi=HDMul(e,HDInverseSqrt(HDMul(c,HDDot(Rab,Rab))));
  x=MIN2(1.0-1.0e-14,SinChi.v*SinChi.v);
  s2=HDMul(SinChi,SinChi);
  CosChi=HDFunction(s2,sqrt(1.0-x),-0.5/sqrt(1.0-x),-0.25/((1.0-x)*sqrt(1.0-x)));
  {
    REAL sv=MAX2(-1.0+1.0e-14,MIN2(1.0-1.0e-14,SinChi.v));
    REAL q=sqrt(1.0-sv*sv);
    Chi=HDScale(HDFunction(SinChi,asin(sv),1.0/q,sv/(q*q*q)),(sv<0.0)?-1.0:1.0);
  }

  switch(type)
  {
    case HARMONIC_INVERSION:
    case HARMONIC_INVERSION2:
      t=HDAddConstant(Chi,-parms[1]);
      U=HDScale(HDMul(t,t),0.5*parms[0]);
      break;
    case HARMONIC_COSINE_INVERSION:
    case HARMONIC_COSINE_INVERSION2:
      t=HDAddConstant(CosChi,-parms[1]);
      U=HDScale(HDMul(t,t),0.5*parms[0]);
      break;
    case PLANAR_INVERSION:
    case PLANAR_INVERSION2:
      U=HDScale(HDAddConstant(HDScale(CosChi,-1.0),1.0),parms[0]);
      break;
    case MM3_INVERSION:
      t=HDScale(HDAddConstant(Chi,-parms[1]),RAD2DEG);
      t2=HDMul(t,t);
      // 1-0.014 t+5.6e-5 t^2-7e-7 t^3+2.2e-8 t^4
      poly=HDAddConstant(HDMul(t,HDAddConstant(HDMul(t,HDAddConstant(HDMul(t,HDAddConstant(HDScale(t,2.2e-8),-7.0e-7)),5.6e-5)),-0.014)),1.0);
      U=HDScale(HDMul(t2,poly),parms[0]);
      break;
    default:
      return;
  }
  HDAddToBornTerm(U);
}

void AddBondBondBornTerm(STRAIN_CONTEXT *ctx,int type,REAL *parms,int A,int B,int C)
{
  STRAIN_HD Rab[3],Rcb[3],U;

  StrainVector(ctx,A,B,Rab);
  StrainVector(ctx,C,B,Rcb);
  switch(type)
  {
    case CVFF_BOND_BOND_CROSS:
    case CFF_BOND_BOND_CROSS:
      U=HDScale(HDMul(HDAddConstant(HDLength(Rab),-parms[1]),HDAddConstant(HDLength(Rcb),-parms[2])),parms[0]);
      break;
    default:
      return;
  }
  HDAddToBornTerm(U);
}

void AddBondBendBornTerm(STRAIN_CONTEXT *ctx,int type,REAL *parms,int A,int B,int C)
{
  STRAIN_HD Rab[3],Rcb[3],rab,rbc,theta,U,t,screen,r8;

  StrainVector(ctx,A,B,Rab);
  StrainVector(ctx,C,B,Rcb);
  rab=HDLength(Rab);
  rbc=HDLength(Rcb);
  theta=HDAngle(Rab,Rcb);
  switch(type)
  {
    case CVFF_BOND_BEND_CROSS:
    case CFF_BOND_BEND_CROSS:
      U=HDMul(HDAddConstant(theta,-parms[0]),HDAdd(HDScale(HDAddConstant(rab,-parms[2]),parms[1]),HDScale(HDAddConstant(rbc,-parms[4]),parms[3])));
      break;
    case MM3_BOND_BEND_CROSS:
      U=HDScale(HDMul(HDAddConstant(HDAdd(rab,rbc),-parms[1]-parms[2]),HDAddConstant(theta,-parms[3])),parms[0]*RAD2DEG);
      break;
    case TRUNCATED_HARMONIC:
      t=HDAddConstant(theta,-parms[1]);
      r8=HDAdd(HDPower(rab,8.0),HDPower(rbc,8.0));
      screen=HDExp(HDScale(r8,-1.0/pow(parms[2],8)));
      U=HDScale(HDMul(HDMul(t,t),screen),0.5*parms[0]);
      break;
    case SCREENED_HARMONIC:
      t=HDAddConstant(theta,-parms[1]);
      screen=HDExp(HDAdd(HDScale(rab,-1.0/parms[2]),HDScale(rbc,-1.0/parms[3])));
      U=HDScale(HDMul(HDMul(t,t),screen),0.5*parms[0]);
      break;
    case SCREENED_VESSAL:
      t=HDAddConstant(theta,-M_PI);
      t=HDAddConstant(HDScale(HDMul(t,t),-1.0),SQR(parms[1]-M_PI));
      screen=HDExp(HDAdd(HDScale(rab,-1.0/parms[2]),HDScale(rbc,-1.0/parms[3])));
      U=HDScale(HDMul(HDMul(t,t),screen),parms[0]/(8.0*SQR(parms[1]-M_PI)));
      break;
    case TRUNCATED_VESSAL:
      {
        STRAIN_HD a1,a2,term1,term2;
        a1=HDAddConstant(theta,-parms[1]);
        a2=HDAddConstant(theta,parms[1]-2.0*M_PI);
        term1=HDMul(HDPower(theta,parms[2]),HDMul(HDMul(a1,a1),HDMul(a2,a2)));
        term2=HDScale(HDMul(a1,a1),-0.5*parms[2]*pow((REAL)M_PI,parms[2]-1.0)*pow(M_PI-parms[1],(REAL)3.0));
        r8=HDAdd(HDPower(rab,8.0),HDPower(rbc,8.0));
        screen=HDExp(HDScale(r8,-1.0/pow(parms[3],8)));
        U=HDScale(HDMul(HDAdd(term1,term2),screen),parms[0]);
      }
      break;
    default:
      return;
  }
  HDAddToBornTerm(U);
}

void AddBendBendBornTerm(STRAIN_CONTEXT *ctx,int type,REAL *parms,int A,int B,int C,int D)
{
  STRAIN_HD Rab[3],Rcb[3],Rdb[3],theta1,theta2,U;

  StrainVector(ctx,A,B,Rab);
  StrainVector(ctx,C,B,Rcb);
  StrainVector(ctx,D,B,Rdb);
  theta1=HDAngle(Rab,Rcb);
  theta2=HDAngle(Rab,Rdb);
  switch(type)
  {
    case CVFF_BEND_BEND_CROSS:
    case CFF_BEND_BEND_CROSS:
      U=HDScale(HDMul(HDAddConstant(theta1,-parms[1]),HDAddConstant(theta2,-parms[2])),parms[0]);
      break;
    case MM3_BEND_BEND_CROSS:
      U=HDScale(HDMul(HDAddConstant(theta1,-parms[1]),HDAddConstant(theta2,-parms[2])),-parms[0]*SQR(RAD2DEG));
      break;
    default:
      return;
  }
  HDAddToBornTerm(U);
}

void AddBondTorsionBornTerm(STRAIN_CONTEXT *ctx,int type,REAL *parms,int A,int B,int C,int D)
{
  STRAIN_HD ab[3],cb[3],dc[3],CosPhi,CosPhi2,rbc,f,U;
  int defined;

  StrainVector(ctx,A,B,ab);
  StrainVector(ctx,C,B,cb);
  StrainVector(ctx,D,C,dc);
  CosPhi=HDCosDihedral(ab,cb,dc,&defined);
  if(!defined) return;
  CosPhi2=HDMul(CosPhi,CosPhi);
  rbc=HDLength(cb);
  switch(type)
  {
    case MM3_BOND_TORSION_CROSS:
      // (1/2)(r-p_3)[p_0(1+cos(phi))+p_1 2cos^2(phi)+p_2(1+4cos^3(phi)-3cos(phi))]
      f=HDAdd(HDAdd(HDScale(HDAddConstant(CosPhi,1.0),parms[0]),HDScale(CosPhi2,2.0*parms[1])),
              HDScale(HDAddConstant(HDAdd(HDScale(HDMul(CosPhi2,CosPhi),4.0),HDScale(CosPhi,-3.0)),1.0),parms[2]));
      U=HDScale(HDMul(HDAddConstant(rbc,-parms[3]),f),0.5);
      break;
    default:
      return;
  }
  HDAddToBornTerm(U);
}

void AddBendTorsionBornTerm(STRAIN_CONTEXT *ctx,int type,REAL *parms,int A,int B,int C,int D)
{
  STRAIN_HD ab[3],cb[3],dc[3],bc[3],CosPhi,CosPhi2,CosPhi3,theta1,theta2,S1,S2,f,U;
  int k,defined;

  StrainVector(ctx,A,B,ab);
  StrainVector(ctx,C,B,cb);
  StrainVector(ctx,D,C,dc);
  for(k=0;k<3;k++) bc[k]=HDScale(cb[k],-1.0);
  CosPhi=HDCosDihedral(ab,cb,dc,&defined);
  if(!defined) return;
  CosPhi2=HDMul(CosPhi,CosPhi);
  CosPhi3=HDMul(CosPhi2,CosPhi);
  theta1=HDAngle(ab,cb);   // angle A-B-C
  theta2=HDAngle(dc,bc);   // angle B-C-D
  S1=HDSmoothing(theta1);
  S2=HDSmoothing(theta2);

  switch(type)
  {
    case CVFF_BEND_TORSION_CROSS:
    case CFF_BEND_TORSION_CROSS:
      U=HDScale(HDMul(HDMul(HDAddConstant(theta1,-parms[1]),HDAddConstant(theta2,-parms[2])),CosPhi),parms[0]);
      break;
    case SMOOTHED_DIHEDRAL:
      {
        // the sign of phi as in the energy routine
        VECTOR Dab,Dbc,Dcd,Pb,Pc;
        REAL sign;
        STRAIN_HD Phi;

        Dab.x=ab[0].v; Dab.y=ab[1].v; Dab.z=ab[2].v;
        Dbc.x=cb[0].v; Dbc.y=cb[1].v; Dbc.z=cb[2].v;
        Dcd.x=dc[0].v; Dcd.y=dc[1].v; Dcd.z=dc[2].v;
        Pb.x=Dab.z*Dbc.y-Dab.y*Dbc.z; Pb.y=Dab.x*Dbc.z-Dab.z*Dbc.x; Pb.z=Dab.y*Dbc.x-Dab.x*Dbc.y;
        Pc.x=Dbc.y*Dcd.z-Dbc.z*Dcd.y; Pc.y=Dbc.z*Dcd.x-Dbc.x*Dcd.z; Pc.z=Dbc.x*Dcd.y-Dbc.y*Dcd.x;
        sign=(Dbc.x*(Pc.z*Pb.y-Pc.y*Pb.z)+Dbc.y*(Pb.z*Pc.x-Pb.x*Pc.z)+Dbc.z*(Pc.y*Pb.x-Pc.x*Pb.y));
        {
          // (a negative multiplicity gives the same energy: cos(-n phi-p_2)=cos(n phi+p_2)=cos(p_2)cos(n phi) for sin(p_2)=0,
          // as in 'CVFFDihedralNearPlanar' of the force and Hessian routines)
          int n=(int)rint(fabs(parms[1]));
          if((fabs(fabs(parms[1])-(REAL)n)<1.0e-8)&&(fabs(sin(parms[2]))<1.0e-8))
          {
            // integer multiplicity, phase 0 or 180 degrees: cos(n phi-p_2)=cos(p_2) T_n(cos(phi)) (Chebyshev),
            // smooth at the planar geometry where acos is singular
            STRAIN_HD T0=HDConstant(1.0),T1=CosPhi,T2;
            int l;
            if(n==0) T1=T0;
            for(l=2;l<=n;l++)
            {
              T2=HDAdd(HDScale(HDMul(CosPhi,T1),2.0),HDScale(T0,-1.0));
              T0=T1; T1=T2;
            }
            f=HDScale(HDAddConstant(HDScale(T1,cos(parms[2])),1.0),parms[0]);
          }
          else
          {
            Phi=HDScale(HDAcos(CosPhi),(sign<0.0)?-1.0:1.0);
            f=HDScale(HDAddConstant(HDCos(HDAddConstant(HDScale(Phi,parms[1]),-parms[2])),1.0),parms[0]);
          }
        }
        U=HDMul(HDMul(f,S1),S2);
      }
      break;
    case SMOOTHED_THREE_COSINE_DIHEDRAL:
    case NICHOLAS_DIHEDRAL:
      // (1/2)p_0(1+cos)+p_1(1-cos^2)+(1/2)p_2(1-3cos+4cos^3)
      f=HDAdd(HDAdd(HDScale(HDAddConstant(CosPhi,1.0),0.5*parms[0]),HDScale(HDAddConstant(HDScale(CosPhi2,-1.0),1.0),parms[1])),
              HDScale(HDAddConstant(HDAdd(HDScale(CosPhi,-3.0),HDScale(CosPhi3,4.0)),1.0),0.5*parms[2]));
      U=(type==NICHOLAS_DIHEDRAL)?HDMul(f,S1):HDMul(HDMul(f,S1),S2);
      break;
    case SMOOTHED_CFF_DIHEDRAL:
      // p_0(1-cos)+2p_1(1-cos^2)+p_2(1+3cos-4cos^3)
      f=HDAdd(HDAdd(HDScale(HDAddConstant(HDScale(CosPhi,-1.0),1.0),parms[0]),HDScale(HDAddConstant(HDScale(CosPhi2,-1.0),1.0),2.0*parms[1])),
              HDScale(HDAddConstant(HDAdd(HDScale(CosPhi,3.0),HDScale(CosPhi3,-4.0)),1.0),parms[2]));
      U=HDMul(HDMul(f,S1),S2);
      break;
    case SMOOTHED_CFF_DIHEDRAL2:
      // p_0(1+cos)+p_2+cos(-3p_2+2cos(p_1+2p_2 cos))
      f=HDAdd(HDAdd(HDScale(HDAddConstant(CosPhi,1.0),parms[0]),HDConstant(parms[2])),
              HDAdd(HDScale(CosPhi,-3.0*parms[2]),HDAdd(HDScale(CosPhi2,2.0*parms[1]),HDScale(CosPhi3,4.0*parms[2]))));
      U=HDMul(HDMul(f,S1),S2);
      break;
    case SMOOTHED_CFF_BEND_TORSION_CROSS:
      U=HDScale(HDMul(HDMul(HDMul(HDAddConstant(theta1,-parms[1]),HDAddConstant(theta2,-parms[2])),CosPhi),HDMul(S1,S2)),parms[0]);
      break;
    default:
      return;
  }
  HDAddToBornTerm(U);
}

// the Born term of the inversion bends and the cross terms (bond-bond, bond-bend, bend-bend, bond-torsion,
// bend-torsion) of the adsorbates, cations and flexible frameworks (energy, forces and strain derivative of these terms
// are computed by the force routines)
static void InversionBendAndCrossTermBornTermsMolecule(int Type,GROUP *Groups,ATOM *Atoms)
{
  int i;
  STRAIN_CONTEXT ctx=MoleculeStrainContext(Type,Groups,Atoms);
  COMPONENT *c=&Components[Type];

  for(i=0;i<c->NumberOfInversionBends;i++)
    AddInversionBendBornTerm(&ctx,c->InversionBendType[i],c->InversionBendArguments[i],
                             c->InversionBends[i].A,c->InversionBends[i].B,c->InversionBends[i].C,c->InversionBends[i].D);
  for(i=0;i<c->NumberOfBondBonds;i++)
    AddBondBondBornTerm(&ctx,c->BondBondType[i],c->BondBondArguments[i],c->BondBonds[i].A,c->BondBonds[i].B,c->BondBonds[i].C);
  for(i=0;i<c->NumberOfBondBends;i++)
    AddBondBendBornTerm(&ctx,c->BondBendType[i],c->BondBendArguments[i],c->BondBends[i].A,c->BondBends[i].B,c->BondBends[i].C);
  for(i=0;i<c->NumberOfBendBends;i++)
    AddBendBendBornTerm(&ctx,c->BendBendType[i],c->BendBendArguments[i],c->BendBends[i].A,c->BendBends[i].B,c->BendBends[i].C,c->BendBends[i].D);
  for(i=0;i<c->NumberOfBondTorsions;i++)
    AddBondTorsionBornTerm(&ctx,c->BondTorsionType[i],c->BondTorsionArguments[i],
                           c->BondTorsions[i].A,c->BondTorsions[i].B,c->BondTorsions[i].C,c->BondTorsions[i].D);
  for(i=0;i<c->NumberOfBendTorsions;i++)
    AddBendTorsionBornTerm(&ctx,c->BendTorsionType[i],c->BendTorsionArguments[i],
                           c->BendTorsions[i].A,c->BendTorsions[i].B,c->BendTorsions[i].C,c->BendTorsions[i].D);
}

void CalculateInversionBendAndCrossTermBornTerms(void)
{
  int i,m,f1;
  STRAIN_CONTEXT ctx;
  FRAMEWORK_COMPONENT *F=&Framework[CurrentSystem];

  for(m=0;m<NumberOfAdsorbateMolecules[CurrentSystem];m++)
    InversionBendAndCrossTermBornTermsMolecule(Adsorbates[CurrentSystem][m].Type,Adsorbates[CurrentSystem][m].Groups,Adsorbates[CurrentSystem][m].Atoms);
  for(m=0;m<NumberOfCationMolecules[CurrentSystem];m++)
    InversionBendAndCrossTermBornTermsMolecule(Cations[CurrentSystem][m].Type,Cations[CurrentSystem][m].Groups,Cations[CurrentSystem][m].Atoms);

  if(F->FrameworkModel!=FLEXIBLE) return;
  for(f1=0;f1<F->NumberOfFrameworks;f1++)
  {
    if(F->FrameworkModels[f1]!=FLEXIBLE) continue;
    ctx=FrameworkStrainContext(f1);
    for(i=0;i<F->NumberOfInversionBends[f1];i++)
      AddInversionBendBornTerm(&ctx,F->InversionBendType[f1][i],F->InversionBendArguments[f1][i],
                               F->InversionBends[f1][i].A,F->InversionBends[f1][i].B,F->InversionBends[f1][i].C,F->InversionBends[f1][i].D);
    for(i=0;i<F->NumberOfBondBonds[f1];i++)
      AddBondBondBornTerm(&ctx,F->BondBondType[f1][i],F->BondBondArguments[f1][i],F->BondBonds[f1][i].A,F->BondBonds[f1][i].B,F->BondBonds[f1][i].C);
    for(i=0;i<F->NumberOfBondBends[f1];i++)
      AddBondBendBornTerm(&ctx,F->BondBendType[f1][i],F->BondBendArguments[f1][i],F->BondBends[f1][i].A,F->BondBends[f1][i].B,F->BondBends[f1][i].C);
    for(i=0;i<F->NumberOfBendBends[f1];i++)
      AddBendBendBornTerm(&ctx,F->BendBendType[f1][i],F->BendBendArguments[f1][i],
                          F->BendBends[f1][i].A,F->BendBends[f1][i].B,F->BendBends[f1][i].C,F->BendBends[f1][i].D);
    for(i=0;i<F->NumberOfBondTorsions[f1];i++)
      AddBondTorsionBornTerm(&ctx,F->BondTorsionType[f1][i],F->BondTorsionArguments[f1][i],
                             F->BondTorsions[f1][i].A,F->BondTorsions[f1][i].B,F->BondTorsions[f1][i].C,F->BondTorsions[f1][i].D);
    for(i=0;i<F->NumberOfBendTorsions[f1];i++)
      AddBendTorsionBornTerm(&ctx,F->BendTorsionType[f1][i],F->BendTorsionArguments[f1][i],
                             F->BendTorsions[f1][i].A,F->BendTorsions[f1][i].B,F->BendTorsions[f1][i].C,F->BendTorsions[f1][i].D);
  }
}

// the offset of an atom of an adsorbate (IsCation=FALSE) or cation (IsCation=TRUE) molecule 'm' with respect to the
// center-of-mass of its rigid group (zero for a flexible atom); the unstrained part of a position
VECTOR AtomRigidOffset(int IsCation,int m,int a)
{
  VECTOR R,o;

  if(IsCation)
    StrainedPartAndOffset(Cations[CurrentSystem][m].Type,Cations[CurrentSystem][m].Groups,Cations[CurrentSystem][m].Atoms,a,&R,&o);
  else
    StrainedPartAndOffset(Adsorbates[CurrentSystem][m].Type,Adsorbates[CurrentSystem][m].Groups,Adsorbates[CurrentSystem][m].Atoms,a,&R,&o);
  return o;
}

// the real-space functions Bt1(rr), Bt2(rr) of the bond-dipole interactions (as in 'PotentialGradientChargeBondDipole'
// and 'PotentialGradientBondDipoleBondDipole'), with dBt_n/drr=-Bt_(n+1)/2
static int ForcePlainCoulomb=FALSE;  // the intra-molecular bond-dipole interactions use 1/r for all charge-methods

static void HDRealSpaceBondDipoleFunctions(STRAIN_HD rr,STRAIN_HD *Bt1,STRAIN_HD *Bt2)
{
  REAL x=rr.v,r=sqrt(x),B[5];
  int n;

  switch(ForcePlainCoulomb?TRUNCATED_COULOMB:ChargeMethod)
  {
    case TRUNCATED_COULOMB:
    case SHIFTED_COULOMB:
    case SMOOTHED_COULOMB:
      B[0]=1.0/r;
      for(n=1;n<5;n++) B[n]=(2.0*n-1.0)*B[n-1]/x;
      break;
    case EWALD:
      {
        REAL alpha=Alpha[CurrentSystem];
        REAL e=exp(-SQR(alpha)*x);
        REAL g=e/(alpha*sqrt(M_PI));
        B[0]=erfc(alpha*r)/r;
        for(n=1;n<5;n++)
        {
          g*=2.0*SQR(alpha);
          B[n]=((2.0*n-1.0)*B[n-1]+g)/x;
        }
      }
      break;
    default:
      for(n=0;n<5;n++) B[n]=0.0;
      break;
  }
  *Bt1=HDFunction(rr,B[1],-0.5*B[2],0.25*B[3]);
  *Bt2=HDFunction(rr,B[2],-0.5*B[3],0.25*B[4]);
}

// the switching function of the smoothed Coulomb method (factors[0..5], polynomial in r) as a function of rr
static STRAIN_HD HDSwitching(STRAIN_HD rr,REAL *factors,REAL switch_squared)
{
  REAL x=rr.v,r=sqrt(x),S,dS,d2S;

  if(ForcePlainCoulomb||(ChargeMethod!=SMOOTHED_COULOMB)||(x<=switch_squared)) return HDConstant(1.0);
  S=((((factors[5]*r+factors[4])*r+factors[3])*r+factors[2])*r+factors[1])*r+factors[0];
  dS=(((5.0*factors[5]*r+4.0*factors[4])*r+3.0*factors[3])*r+2.0*factors[2])*r+factors[1];
  d2S=((20.0*factors[5]*r+12.0*factors[4])*r+6.0*factors[3])*r+2.0*factors[2];
  // as a function of x=r^2: dS/dx=dS/(2r), d2S/dx2=(d2S-dS/r)/(4x)
  return HDFunction(rr,S,0.5*dS/r,0.25*(d2S-dS/r)/x);
}

// the bond vector u (from the dipole vector, its length and magnitude) and its unstrained part
static int HDBondVector(REAL magnitude,REAL length,VECTOR dipole,VECTOR uO,STRAIN_HD u[3])
{
  VECTOR uv,uS;

  if(magnitude==0.0) return FALSE;
  uv.x=dipole.x*length/magnitude; uv.y=dipole.y*length/magnitude; uv.z=dipole.z*length/magnitude;
  uS.x=uv.x-uO.x; uS.y=uv.y-uO.y; uS.z=uv.z-uO.z;
  HDStrainedVector(uS,uO,u);
  return TRUE;
}

static void HDPairVector(VECTOR dr,VECTOR drO,STRAIN_HD x[3])
{
  VECTOR drS;

  drS.x=dr.x-drO.x; drS.y=dr.y-drO.y; drS.z=dr.z-drO.z;
  HDStrainedVector(drS,drO,x);
}

// Born term of a real-space charge-bonddipole pair with energy weight*C*Bt1*q*(mu.dr)*S(r); 'dr' the vector from the
// charge to the midpoint of the bond-dipole as used in the force routine (periodic image included), 'drO' and 'uO' the
// unstrained (rigid) parts of dr and of the bond vector
void AddChargeBondDipolePairBornTerm(REAL charge,REAL magnitude,REAL length,VECTOR dipole,VECTOR dr,VECTOR drO,VECTOR uO,REAL weight)
{
  STRAIN_HD x[3],u[3],mu[3],rr,Bt1,Bt2,inv_length,S;
  int k;

  if(!HDBondVector(magnitude,length,dipole,uO,u)) return;
  HDPairVector(dr,drO,x);
  inv_length=HDInverseSqrt(HDDot(u,u));
  for(k=0;k<3;k++) mu[k]=HDScale(HDMul(u[k],inv_length),magnitude);
  rr=HDDot(x,x);
  HDRealSpaceBondDipoleFunctions(rr,&Bt1,&Bt2);
  S=HDSwitching(rr,SwitchingChargeBondDipoleFactors5,CutOffChargeBondDipoleSwitchSquared);
  HDAddToBornTerm(HDScale(HDMul(HDMul(Bt1,HDDot(mu,x)),S),weight*COULOMBIC_CONVERSION_FACTOR*charge));
}

// Born term of a real-space bonddipole-bonddipole pair with energy weight*C*(Bt1 (muA.muB)-Bt2 (muA.dr)(muB.dr))*S(r)
void AddBondDipoleBondDipolePairBornTerm(REAL magnitudeA,REAL lengthA,VECTOR dipoleA,VECTOR uAO,
                                         REAL magnitudeB,REAL lengthB,VECTOR dipoleB,VECTOR uBO,
                                         VECTOR dr,VECTOR drO,REAL weight)
{
  STRAIN_HD x[3],uA[3],uB[3],muA[3],muB[3],rr,Bt1,Bt2,invA,invB,S,U;
  int k;

  if(!HDBondVector(magnitudeA,lengthA,dipoleA,uAO,uA)) return;
  if(!HDBondVector(magnitudeB,lengthB,dipoleB,uBO,uB)) return;
  HDPairVector(dr,drO,x);
  invA=HDInverseSqrt(HDDot(uA,uA));
  invB=HDInverseSqrt(HDDot(uB,uB));
  for(k=0;k<3;k++)
  {
    muA[k]=HDScale(HDMul(uA[k],invA),magnitudeA);
    muB[k]=HDScale(HDMul(uB[k],invB),magnitudeB);
  }
  rr=HDDot(x,x);
  HDRealSpaceBondDipoleFunctions(rr,&Bt1,&Bt2);
  S=HDSwitching(rr,SwitchingBondDipoleBondDipoleFactors5,CutOffBondDipoleBondDipoleSwitchSquared);
  U=HDAdd(HDMul(Bt1,HDDot(muA,muB)),HDScale(HDMul(Bt2,HDMul(HDDot(muA,x),HDDot(muB,x))),-1.0));
  HDAddToBornTerm(HDScale(HDMul(U,S),weight*COULOMBIC_CONVERSION_FACTOR));
}

// the same for the intra-molecular pairs (plain Coulomb 1/r, no switching, as in 'internal_force.c')
void AddChargeBondDipolePairBornTermCoulomb(REAL charge,REAL magnitude,REAL length,VECTOR dipole,VECTOR dr,VECTOR drO,VECTOR uO,REAL weight)
{
  ForcePlainCoulomb=TRUE;
  AddChargeBondDipolePairBornTerm(charge,magnitude,length,dipole,dr,drO,uO,weight);
  ForcePlainCoulomb=FALSE;
}

void AddBondDipoleBondDipolePairBornTermCoulomb(REAL magnitudeA,REAL lengthA,VECTOR dipoleA,VECTOR uAO,
                                                REAL magnitudeB,REAL lengthB,VECTOR dipoleB,VECTOR uBO,
                                                VECTOR dr,VECTOR drO,REAL weight)
{
  ForcePlainCoulomb=TRUE;
  AddBondDipoleBondDipolePairBornTerm(magnitudeA,lengthA,dipoleA,uAO,magnitudeB,lengthB,dipoleB,uBO,dr,drO,weight);
  ForcePlainCoulomb=FALSE;
}
