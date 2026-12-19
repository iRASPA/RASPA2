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
  CosPhi=HDMul(num,HDInverseSqrt(HDMul(dr2,ds2)));
  HDAddToBornTerm(HDFunction(CosPhi,0.0,DF,DDF));
}
