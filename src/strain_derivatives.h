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

#ifndef STRAIN_DERIVATIVES_H
#define STRAIN_DERIVATIVES_H

#include "utils.h"
#include "molecule.h"

// A value with its exact first and second derivatives with respect to the 9 elements of the strain (index p=3a+b),
// with the box h=1+eps. Used for Born terms (second strain derivatives) along the strain path of molecules with
// rigid groups: the center-of-mass of a rigid group is strained, the offsets of its atoms are not.
typedef struct
{
  REAL v;
  REAL g[9];
  REAL h[9][9];
} STRAIN_HD;

STRAIN_HD HDConstant(REAL c);
STRAIN_HD HDAdd(STRAIN_HD a,STRAIN_HD b);
STRAIN_HD HDScale(STRAIN_HD a,REAL c);
STRAIN_HD HDMul(STRAIN_HD a,STRAIN_HD b);
STRAIN_HD HDFunction(STRAIN_HD a,REAL f0,REAL f1,REAL f2);
STRAIN_HD HDInverse(STRAIN_HD a);
STRAIN_HD HDInverseSqrt(STRAIN_HD a);
void HDStrainedVector(VECTOR XS,VECTOR XO,STRAIN_HD x[3]);
STRAIN_HD HDDot(STRAIN_HD a[3],STRAIN_HD b[3]);
void HDAddToBornTerm(STRAIN_HD U);

void StrainedPartAndOffset(int Type,GROUP *Groups,ATOM *Atoms,int a,VECTOR *R,VECTOR *o);
int AtomInRigidGroup(int Type,int a);
void MoleculeVectorStrain(int Type,GROUP *Groups,ATOM *Atoms,int A,int B,STRAIN_HD x[3]);

// the source of the vectors between atoms: a molecule (rigid groups: strained centers-of-mass, unstrained offsets)
// or a (flexible) framework (all atoms strained, minimum-image vectors)
typedef struct
{
  int framework;
  int f1;
  int Type;
  GROUP *Groups;
  ATOM *Atoms;
} STRAIN_CONTEXT;

STRAIN_CONTEXT MoleculeStrainContext(int Type,GROUP *Groups,ATOM *Atoms);
STRAIN_CONTEXT FrameworkStrainContext(int f1);
void StrainVector(STRAIN_CONTEXT *ctx,int A,int B,STRAIN_HD x[3]);

void AddInversionBendBornTerm(STRAIN_CONTEXT *ctx,int type,REAL *parms,int A,int B,int C,int D);
void AddBondBondBornTerm(STRAIN_CONTEXT *ctx,int type,REAL *parms,int A,int B,int C);
void AddBondBendBornTerm(STRAIN_CONTEXT *ctx,int type,REAL *parms,int A,int B,int C);
void AddBendBendBornTerm(STRAIN_CONTEXT *ctx,int type,REAL *parms,int A,int B,int C,int D);
void AddBondTorsionBornTerm(STRAIN_CONTEXT *ctx,int type,REAL *parms,int A,int B,int C,int D);
void AddBendTorsionBornTerm(STRAIN_CONTEXT *ctx,int type,REAL *parms,int A,int B,int C,int D);

void AddPairBornTermMolecule(int Type,GROUP *Groups,ATOM *Atoms,int A,int B,REAL DDF,REAL DF,VECTOR dr);
void AddBendBornTermMolecule(int Type,GROUP *Groups,ATOM *Atoms,int A,int B,int C,REAL DDF,REAL DF);
void AddTorsionBornTermMolecule(int Type,GROUP *Groups,ATOM *Atoms,int A,int B,int C,int D,REAL DDF,REAL DF);

void CalculateInversionBendAndCrossTermBornTerms(void);

VECTOR AtomRigidOffset(int IsCation,int m,int a);
void AddChargeBondDipolePairBornTerm(REAL charge,REAL magnitude,REAL length,VECTOR dipole,VECTOR dr,VECTOR drO,VECTOR uO,REAL weight);
void AddBondDipoleBondDipolePairBornTerm(REAL magnitudeA,REAL lengthA,VECTOR dipoleA,VECTOR uAO,
                                         REAL magnitudeB,REAL lengthB,VECTOR dipoleB,VECTOR uBO,
                                         VECTOR dr,VECTOR drO,REAL weight);
void AddChargeBondDipolePairBornTermCoulomb(REAL charge,REAL magnitude,REAL length,VECTOR dipole,VECTOR dr,VECTOR drO,VECTOR uO,REAL weight);
void AddBondDipoleBondDipolePairBornTermCoulomb(REAL magnitudeA,REAL lengthA,VECTOR dipoleA,VECTOR uAO,
                                                REAL magnitudeB,REAL lengthB,VECTOR dipoleB,VECTOR uBO,
                                                VECTOR dr,VECTOR drO,REAL weight);

#endif
