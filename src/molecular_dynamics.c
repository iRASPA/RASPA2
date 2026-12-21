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
#include <string.h>
#include <math.h>
#include <time.h>
#include "integration.h"
#include "simulation.h"
#include "molecule.h"
#include "framework_energy.h"
#include "framework.h"
#include "molecule.h"
#include "input.h"
#include "output.h"
#include "mc_moves.h"
#include "statistics.h"
#include "potentials.h"
#include "cbmc.h"
#include "grids.h"
#include "movies.h"
#include "spectra.h"
#include "sample.h"
#include "thermo_baro_stats.h"
#include "recrossing.h"
#include "molecular_dynamics.h"
#include "rigid.h"
#include "minimization.h"
#include "equations_of_state.h"

void MolecularDynamicsSimulation(void)
{
  int i,j,k;
  int SelectedSystem;
  int NumberOfMoleculesBeforeSwap;
  REAL ran;

  // molecules inserted during the dynamics (MuVT, MuPT, MuPTPR) start with the velocities in 'NewVelocity' (zero):
  // remove the velocities that are left from reading the restart-file (those of the last molecule read), which
  // do not belong to the inserted molecule and do not satisfy its velocity constraints (RATTLE)
  for(i=0;i<NumberOfSystems;i++)
    for(j=0;j<MaxNumberOfBeads;j++)
      NewVelocity[i][j].x=NewVelocity[i][j].y=NewVelocity[i][j].z=0.0;

  // for a crash-recovery we skip the initialization and jump to the
  // position right after the crash-file was written in the production run
  if(ContinueAfterCrash)
  {
    if(SimulationStage==POSITION_INITIALIZATION) goto ContinueAfterCrashLabel1;
    else if(SimulationStage==VELOCITY_EQUILIBRATION) goto ContinueAfterCrashLabel2;
    else goto ContinueAfterCrashLabel3;
  }

  // compute gas properties
  // here the pressure is converted to fugacities
  ComputeGasPropertiesForAllSystems();

  // open output-file
  OpenOutputFile();

  // print all the pre-simulations data
  PrintPreSimulationStatus();

  // allocate memory
  SampleRadialDistributionFunction(ALLOCATE);
  SampleProjectedLengthsDistributionFunction(ALLOCATE);
  SampleProjectedAnglesDistributionFunction(ALLOCATE);
  SampleNumberOfMoleculesHistogram(ALLOCATE);
  SamplePositionHistogram(ALLOCATE);
  SampleFreeEnergyProfile(ALLOCATE);
  SampleEndToEndDistanceHistogram(ALLOCATE);
  SampleEnergyHistogram(ALLOCATE);
  SampleFrameworkSpacingHistogram(ALLOCATE);
  SampleResidenceTimes(ALLOCATE);
  SampleDistanceHistogram(ALLOCATE);
  SampleBendAngleHistogram(ALLOCATE);
  SampleDihedralAngleHistogram(ALLOCATE);
  SampleAngleBetweenPlanesHistogram(ALLOCATE);
  SampleMoleculePropertyHistogram(ALLOCATE);
  SampleInfraRedSpectra(ALLOCATE);
  SampleMeanSquaredDisplacementOrderN(ALLOCATE);
  SampleVelocityAutoCorrelationFunctionOrderN(ALLOCATE);
  SampleRotationalVelocityAutoCorrelationFunctionOrderN(ALLOCATE);
  SampleMolecularOrientationAutoCorrelationFunctionOrderN(ALLOCATE);
  SampleBondOrientationAutoCorrelationFunctionOrderN(ALLOCATE);
  SampleMeanSquaredDisplacement(ALLOCATE);
  SampleVelocityAutoCorrelationFunction(ALLOCATE);
  SampleDensityProfile3DVTKGrid(ALLOCATE);
  SampleCOMDensityProfile3DVTKGrid(ALLOCATE);
  SampleCationAndAdsorptionSites(ALLOCATE);
  SampleDcTSTConfigurationFiles(ALLOCATE);
  SamplePDBMovies(ALLOCATE,-1);


  // initialize
  InitializesEnergiesAllSystems();
  InitializeSmallMCStatisticsAllSystems();
  InitializeMCMovesStatisticsAllSystems();

  // compute initial energy
  CalculateTotalEnergyAllSystems();

  for(CurrentSystem=0;CurrentSystem<NumberOfSystems;CurrentSystem++)
  {
    PrintRestartFile();
  }

  // Monte-Carlo initializing period to achieve a rapid equilibration of the positions
  SimulationStage=POSITION_INITIALIZATION;
  for(CurrentCycle=0;CurrentCycle<NumberOfInitializationCycles;CurrentCycle++)
  {
    if((CurrentCycle%PrintEvery)==0)
      for(CurrentSystem=0;CurrentSystem<NumberOfSystems;CurrentSystem++)
        PrintIntervalStatusInit(CurrentCycle,NumberOfInitializationCycles,OutputFilePtr[CurrentSystem]);

    for(j=0;j<NumberOfSystems*NumberOfComponents;j++)
    {
      // choose a random system
      SelectedSystem=(int)(RandomNumber()*(REAL)NumberOfSystems);

      for(k=0;k<MAX2(MinimumInnerCycles,NumberOfAdsorbateMolecules[SelectedSystem]);k++)
      {
        // set the selected system (a move involving two systems can leave 'CurrentSystem' changed, see 'monte_carlo.c')
        CurrentSystem=SelectedSystem;

        // choose a random component
        CurrentComponent=(int)(RandomNumber()*(REAL)NumberOfComponents);

        // choose any of the MC moves randomly with the selected probability
        ran=RandomNumber();

        if(ran<Components[CurrentComponent].ProbabilityTranslationMove)
          TranslationMove();
        else if(ran<Components[CurrentComponent].ProbabilityRandomTranslationMove)
          RandomTranslationMove();
        else if(ran<Components[CurrentComponent].ProbabilityRotationMove)
          RotationMove();
        else if(ran<Components[CurrentComponent].ProbabilityRandomRotationMove)
          RandomRotationMove();
        else if(ran<Components[CurrentComponent].ProbabilityPartialReinsertionMove)
          PartialReinsertionMove();
        else if(ran<Components[CurrentComponent].ProbabilityReinsertionMove)
          ReinsertionMove();
        else if(ran<Components[CurrentComponent].ProbabilityReinsertionInPlaceMove)
          ReinsertionInPlaceMove();
        else if(ran<Components[CurrentComponent].ProbabilityReinsertionInPlaneMove)
          ReinsertionInPlaneMove();
        else if(ran<Components[CurrentComponent].ProbabilityIdentityChangeMove)
          IdentityChangeMove();
        else if(ran<Components[CurrentComponent].ProbabilitySwapMove)
        {
          if(RandomNumber()<0.5) SwapAddMove();
          else SwapRemoveMove();
        }
        else if(ran<Components[CurrentComponent].ProbabilityCFSwapLambdaMove)
          CFSwapLambaMove();
        else if(ran<Components[CurrentComponent].ProbabilityCBCFSwapLambdaMove)
          CBCFSwapLambaMove();
        else if(ran<Components[CurrentComponent].ProbabilityWidomMove)
          ;
        else if(ran<Components[CurrentComponent].ProbabilityCFWidomLambdaMove)
          CFWidomLambaMove();
        else if(ran<Components[CurrentComponent].ProbabilityGibbsWidomMove)
          ;
        else if(ran<Components[CurrentComponent].ProbabilitySurfaceAreaMove)
          ;
        else if(ran<Components[CurrentComponent].ProbabilityGibbsChangeMove)
          GibbsParticleTransferMove();
        else if(ran<Components[CurrentComponent].ProbabilityGibbsIdentityChangeMove)
          GibbsIdentityChangeMove();
        else if(ran<Components[CurrentComponent].ProbabilityCFGibbsChangeMove)
          CFGibbsParticleTransferMove();
        else if(ran<Components[CurrentComponent].ProbabilityCBCFGibbsChangeMove)
          CBCFGibbsParticleTransferMove();
        else if(ran<Components[CurrentComponent].ProbabilityExchangeFractionalParticleMove)
          ExchangeFractionalParticleMove();
        else if(ran<Components[CurrentComponent].ProbabilityCFGibbsSwapFractionalMoleculeToOtherBoxMove)
          CFGibbsSwapFractionalMoleculeToOtherBoxMove();
        else if(ran<Components[CurrentComponent].ProbabilityCFGibbsLambdaChangeMove)
          CFGibbsLambdaChangeMove();
        else if(ran<Components[CurrentComponent].ProbabilityCFGibbsFractionalToIntegerMove)
          CFGibbsFractionalToIntegerMove();
        else if(ran<Components[CurrentComponent].ProbabilityParallelTemperingMove)
          ParallelTemperingMove();
        else if(ran<Components[CurrentComponent].ProbabilityHyperParallelTemperingMove)
          HyperParallelTemperingMove();
        else if(ran<Components[CurrentComponent].ProbabilityParallelMolFractionMove)
          ParallelMolFractionMove();
        else if(ran<Components[CurrentComponent].ProbabilityChiralInversionMove)
          ChiralInversionMove();
        else if(ran<Components[CurrentComponent].ProbabilityHybridNVEMove)
          HybridNVEMove();
        else if(ran<Components[CurrentComponent].ProbabilityWidomOsmostatCalculationMove)
          ; // the alchemical and osmostat moves are only done in the production run
        else if(ran<Components[CurrentComponent].ProbabilityHybridNPHMove)
          HybridNPHMove();
        else if(ran<Components[CurrentComponent].ProbabilityHybridNPHPRMove)
          HybridNPHPRMove();
        else if(ran<Components[CurrentComponent].ProbabilityVolumeChangeMove)
          VolumeMove();
        else if(ran<Components[CurrentComponent].ProbabilityBoxShapeChangeMove)
          BoxShapeChangeMove();
        else if(ran<Components[CurrentComponent].ProbabilityGibbsVolumeChangeMove)
          GibbsVolumeMove();
        else if(ran<Components[CurrentComponent].ProbabilityFrameworkChangeMove)
          FrameworkChangeMove();
        else if(ran<Components[CurrentComponent].ProbabilityFrameworkShiftMove)
          FrameworkShiftMove();
        else if(ran<Components[CurrentComponent].ProbabilityCFCRXMCLambdaChangeMove)
          CFCRXMCLambdaChangeMove();
      }
    }

    if(CurrentCycle%PrintEvery==0)
    {
      for(CurrentSystem=0;CurrentSystem<NumberOfSystems;CurrentSystem++)
      {
        OptimizeVolumeChangeAcceptence();
        OptimizeTranslationAcceptence();
        if(Framework[CurrentSystem].FrameworkModel==FLEXIBLE)
        {
          OptimizeFrameworkChangeAcceptence();
          OptimizeFrameworkShiftAcceptence();
        }
        RescaleMaximumRotationAnglesSmallMC();
      }
    }

    if((CurrentCycle>0)&&(WriteBinaryRestartFileEvery>0)&&(CurrentCycle%WriteBinaryRestartFileEvery==0))
      WriteBinaryRestartFiles();

    ContinueAfterCrashLabel1:;
  }

  // initialize
  InitializesEnergiesAllSystems();
  InitializeSmallMCStatisticsAllSystems();
  InitializeMCMovesStatisticsAllSystems();

  SimulationStage=VELOCITY_SCALING;

  // framework atoms: the fixed directions and the atoms of rigid frameworks do not move. Their velocities can be nonzero when
  // read from a restart-file (e.g. a restart of a flexible framework with atoms that are fixed now, or used for a rigid framework):
  // 'InitializeFrameworkVelocities' only handles flexible frameworks, and only when the velocities are reinitialized
  // (per framework: a system can have a mix of rigid and flexible frameworks)
  for(CurrentSystem=0;CurrentSystem<NumberOfSystems;CurrentSystem++)
  {
    int f1;

    for(f1=0;f1<Framework[CurrentSystem].NumberOfFrameworks;f1++)
      for(i=0;i<Framework[CurrentSystem].NumberOfAtoms[f1];i++)
      {
        if((Framework[CurrentSystem].FrameworkModels[f1]!=FLEXIBLE)||(Framework[CurrentSystem].Atoms[f1][i].Fixed.x))
          Framework[CurrentSystem].Atoms[f1][i].Velocity.x=0.0;
        if((Framework[CurrentSystem].FrameworkModels[f1]!=FLEXIBLE)||(Framework[CurrentSystem].Atoms[f1][i].Fixed.y))
          Framework[CurrentSystem].Atoms[f1][i].Velocity.y=0.0;
        if((Framework[CurrentSystem].FrameworkModels[f1]!=FLEXIBLE)||(Framework[CurrentSystem].Atoms[f1][i].Fixed.z))
          Framework[CurrentSystem].Atoms[f1][i].Velocity.z=0.0;
      }
  }
  CurrentSystem=0;

  if(ReinitializeVelocities)
  {
    for(CurrentSystem=0;CurrentSystem<NumberOfSystems;CurrentSystem++)
    {
      // the quaternion-momenta of rigid units are created from the angular velocities and the quaternions:
      // make sure the quaternions correspond to the current atomic positions (they can be out-of-date after the MC initialization)
      for(i=0;i<NumberOfAdsorbateMolecules[CurrentSystem];i++)
        ComputeQuaternionAdsorbate(i);
      for(i=0;i<NumberOfCationMolecules[CurrentSystem];i++)
        ComputeQuaternionCation(i);

      InitializeAdsorbateVelocities();
      InitializeCationVelocities();
      if(Framework[CurrentSystem].FrameworkModel==FLEXIBLE)
        InitializeFrameworkVelocities();

      RemoveVelocityDrift();
      //AdjustSystemAngularRotationToZero();

      // the initial velocities are only made consistent with the fixed bonds ('InitializeVelocityAdsorbate/Cation'):
      // remove the velocity components along the other constraints (fixed bends, dihedrals, inversion bends and
      // the global constraints) with the second stage of RATTLE (the constraint forces conserve the total momentum)
      for(i=0;i<NumberOfComponents;i++)
        if((Components[i].NumberOfMolecules[CurrentSystem]>0)&&
           ((Components[i].NumberOfConstraintBends>0)||(Components[i].NumberOfConstraintInversionBends>0)||
            (Components[i].NumberOfConstraintTorsions>0)||(Components[i].NumberOfConstraintImproperTorsions>0))) break;
      // also for fixed bonds with fixed atoms: the removal of the velocity-drift only changes the velocities of
      // the free atoms, which changes the relative velocity along a fixed bond between a free and a fixed atom
      if(i==NumberOfComponents)
      {
        int FixedAtomInConstrainedMolecule=FALSE;
        for(j=0;j<NumberOfAdsorbateMolecules[CurrentSystem];j++)
          if(Components[Adsorbates[CurrentSystem][j].Type].NumberOfConstraintBonds>0)
            for(k=0;k<Adsorbates[CurrentSystem][j].NumberOfAtoms;k++)
              if(Adsorbates[CurrentSystem][j].Atoms[k].Fixed.x||Adsorbates[CurrentSystem][j].Atoms[k].Fixed.y||
                 Adsorbates[CurrentSystem][j].Atoms[k].Fixed.z) FixedAtomInConstrainedMolecule=TRUE;
        for(j=0;j<NumberOfCationMolecules[CurrentSystem];j++)
          if(Components[Cations[CurrentSystem][j].Type].NumberOfConstraintBonds>0)
            for(k=0;k<Cations[CurrentSystem][j].NumberOfAtoms;k++)
              if(Cations[CurrentSystem][j].Atoms[k].Fixed.x||Cations[CurrentSystem][j].Atoms[k].Fixed.y||
                 Cations[CurrentSystem][j].Atoms[k].Fixed.z) FixedAtomInConstrainedMolecule=TRUE;
        if(FixedAtomInConstrainedMolecule) i=0;
      }
      if((i<NumberOfComponents)||(NumberOfDistanceConstraints[CurrentSystem]>0)||(NumberOfAngleConstraints[CurrentSystem]>0)||
         (NumberOfDihedralConstraints[CurrentSystem]>0)||(NumberOfImproperDihedralConstraints[CurrentSystem]>0)||
         (NumberOfInversionBendConstraints[CurrentSystem]>0))
        RattleStageTwo();
    }
  }
  else if(VelocitiesReadFromRestartFile)
  {
    // the restart-file contains the atomic velocities only: the center-of-mass velocities, angular velocities and quaternion-momenta
    // of the rigid units still have the random values of the insertion of the molecules. Reconstruct them from the atomic
    // velocities (with up-to-date quaternions), otherwise 'CreateCartesianVelocities' replaces the restarted atomic velocities.
    for(CurrentSystem=0;CurrentSystem<NumberOfSystems;CurrentSystem++)
    {
      // the fixed directions of the flexible atoms do not move (the restart-file can contain velocities of atoms
      // that are fixed in this run; their velocity is used in the velocity-constraints of RATTLE)
      for(i=0;i<NumberOfAdsorbateMolecules[CurrentSystem];i++)
        for(k=0;k<Adsorbates[CurrentSystem][i].NumberOfAtoms;k++)
          if(!Components[Adsorbates[CurrentSystem][i].Type].Groups[Components[Adsorbates[CurrentSystem][i].Type].group[k]].Rigid)
          {
            if(Adsorbates[CurrentSystem][i].Atoms[k].Fixed.x) Adsorbates[CurrentSystem][i].Atoms[k].Velocity.x=0.0;
            if(Adsorbates[CurrentSystem][i].Atoms[k].Fixed.y) Adsorbates[CurrentSystem][i].Atoms[k].Velocity.y=0.0;
            if(Adsorbates[CurrentSystem][i].Atoms[k].Fixed.z) Adsorbates[CurrentSystem][i].Atoms[k].Velocity.z=0.0;
          }
      for(i=0;i<NumberOfCationMolecules[CurrentSystem];i++)
        for(k=0;k<Cations[CurrentSystem][i].NumberOfAtoms;k++)
          if(!Components[Cations[CurrentSystem][i].Type].Groups[Components[Cations[CurrentSystem][i].Type].group[k]].Rigid)
          {
            if(Cations[CurrentSystem][i].Atoms[k].Fixed.x) Cations[CurrentSystem][i].Atoms[k].Velocity.x=0.0;
            if(Cations[CurrentSystem][i].Atoms[k].Fixed.y) Cations[CurrentSystem][i].Atoms[k].Velocity.y=0.0;
            if(Cations[CurrentSystem][i].Atoms[k].Fixed.z) Cations[CurrentSystem][i].Atoms[k].Velocity.z=0.0;
          }

      for(i=0;i<NumberOfAdsorbateMolecules[CurrentSystem];i++)
        ComputeQuaternionAdsorbate(i);
      for(i=0;i<NumberOfCationMolecules[CurrentSystem];i++)
        ComputeQuaternionCation(i);

      ComputeMolecularVelocitiesAndPositions();
      ComputeAngularVelocities();

      // the fixed directions of the center of mass and a fixed orientation do not move
      for(i=0;i<NumberOfAdsorbateMolecules[CurrentSystem];i++)
        for(j=0;j<Components[Adsorbates[CurrentSystem][i].Type].NumberOfGroups;j++)
          if(Components[Adsorbates[CurrentSystem][i].Type].Groups[j].Rigid)
          {
            if(Adsorbates[CurrentSystem][i].Groups[j].FixedCenterOfMass.x) Adsorbates[CurrentSystem][i].Groups[j].CenterOfMassVelocity.x=0.0;
            if(Adsorbates[CurrentSystem][i].Groups[j].FixedCenterOfMass.y) Adsorbates[CurrentSystem][i].Groups[j].CenterOfMassVelocity.y=0.0;
            if(Adsorbates[CurrentSystem][i].Groups[j].FixedCenterOfMass.z) Adsorbates[CurrentSystem][i].Groups[j].CenterOfMassVelocity.z=0.0;
            if(Adsorbates[CurrentSystem][i].Groups[j].FixedOrientation.x&&Adsorbates[CurrentSystem][i].Groups[j].FixedOrientation.y&&
               Adsorbates[CurrentSystem][i].Groups[j].FixedOrientation.z)
              Adsorbates[CurrentSystem][i].Groups[j].AngularVelocity.x=Adsorbates[CurrentSystem][i].Groups[j].AngularVelocity.y=
                Adsorbates[CurrentSystem][i].Groups[j].AngularVelocity.z=0.0;
          }
      for(i=0;i<NumberOfCationMolecules[CurrentSystem];i++)
        for(j=0;j<Components[Cations[CurrentSystem][i].Type].NumberOfGroups;j++)
          if(Components[Cations[CurrentSystem][i].Type].Groups[j].Rigid)
          {
            if(Cations[CurrentSystem][i].Groups[j].FixedCenterOfMass.x) Cations[CurrentSystem][i].Groups[j].CenterOfMassVelocity.x=0.0;
            if(Cations[CurrentSystem][i].Groups[j].FixedCenterOfMass.y) Cations[CurrentSystem][i].Groups[j].CenterOfMassVelocity.y=0.0;
            if(Cations[CurrentSystem][i].Groups[j].FixedCenterOfMass.z) Cations[CurrentSystem][i].Groups[j].CenterOfMassVelocity.z=0.0;
            if(Cations[CurrentSystem][i].Groups[j].FixedOrientation.x&&Cations[CurrentSystem][i].Groups[j].FixedOrientation.y&&
               Cations[CurrentSystem][i].Groups[j].FixedOrientation.z)
              Cations[CurrentSystem][i].Groups[j].AngularVelocity.x=Cations[CurrentSystem][i].Groups[j].AngularVelocity.y=
                Cations[CurrentSystem][i].Groups[j].AngularVelocity.z=0.0;
          }

      ComputeQuaternionMomenta();
    }
    CurrentSystem=0;
  }

  // set the current ensemble to the initialization ensemble
  // (before the thermo/barostats and the forces are initialized: the degrees of freedom and masses of the barostat,
  //  the box-velocities, the symmetry of the strain-derivative and the conserved energy all depend on the ensemble)
  for(CurrentSystem=0;CurrentSystem<NumberOfSystems;CurrentSystem++)
    Ensemble[CurrentSystem]=InitEnsemble[CurrentSystem];
  CurrentSystem=0;

  // the intra-molecular constraints (fixed bonds, bends, etc.) are enforced by RATTLE, which is only available for the
  // NVE-, NVT- and MuVT-ensemble. In the isobaric ensembles the positions and velocities are coupled to the cell and the
  // constraints would silently be ignored (a fixed bond has no potential energy: the molecule would fall apart).
  for(CurrentSystem=0;CurrentSystem<NumberOfSystems;CurrentSystem++)
  {
    for(j=0;j<2;j++)
    {
      k=(j==0)?InitEnsemble[CurrentSystem]:RunEnsemble[CurrentSystem];
      if((k==NPT)||(k==NPH)||(k==MuPT)||(k==NPTPR)||(k==NPHPR)||(k==MuPTPR))
      {
        for(i=0;i<NumberOfComponents;i++)
        {
          // in the grand-canonical ensembles (MuPT, MuPTPR) molecules can be inserted: also when none are present yet
          if(((Components[i].NumberOfMolecules[CurrentSystem]>0)||(k==MuPT)||(k==MuPTPR))&&
             ((Components[i].NumberOfConstraintBonds>0)||(Components[i].NumberOfConstraintBends>0)||
              (Components[i].NumberOfConstraintInversionBends>0)||(Components[i].NumberOfConstraintTorsions>0)||
              (Components[i].NumberOfConstraintImproperTorsions>0)))
          {
            fprintf(stderr,"ERROR: component %d (%s) has fixed bonds/bends/dihedrals (RATTLE constraints), these are not\n"
                           "       available in molecular dynamics for the isobaric ensembles (system %d); use NVE, NVT or MuVT\n",
                           i,Components[i].Name,CurrentSystem);
            exit(1);
          }
        }
        // the global constraints (distance, angle, dihedral, etc.) are enforced by the same RATTLE routines
        if((NumberOfDistanceConstraints[CurrentSystem]>0)||(NumberOfAngleConstraints[CurrentSystem]>0)||
           (NumberOfDihedralConstraints[CurrentSystem]>0)||(NumberOfImproperDihedralConstraints[CurrentSystem]>0)||
           (NumberOfInversionBendConstraints[CurrentSystem]>0))
        {
          fprintf(stderr,"ERROR: system %d has distance/angle/dihedral constraints (RATTLE constraints), these are not\n"
                         "       available in molecular dynamics for the isobaric ensembles; use NVE, NVT or MuVT\n",CurrentSystem);
          exit(1);
        }
        // no 'break': the initialization- and the run-ensemble are both checked (e.g. NPT followed by MuPT)
      }
    }
  }
  CurrentSystem=0;

  // an external stress tensor is only used in the minimization: the barostats of molecular dynamics apply the
  // external (isotropic) pressure only, the stress would silently be ignored
  if(therm_baro_stats.UseExternalStress)
  {
    for(CurrentSystem=0;CurrentSystem<NumberOfSystems;CurrentSystem++)
    {
      for(j=0;j<2;j++)
      {
        k=(j==0)?InitEnsemble[CurrentSystem]:RunEnsemble[CurrentSystem];
        if((k==NPT)||(k==NPH)||(k==MuPT)||(k==NPTPR)||(k==NPHPR)||(k==MuPTPR))
        {
          fprintf(stderr,"ERROR: 'ExternalStress' is not available in molecular dynamics (system %d): the barostats only apply\n"
                         "       the external pressure ('ExternalPressure'); the external stress is used in the minimization only\n",CurrentSystem);
          exit(1);
        }
      }
    }
    CurrentSystem=0;
  }

  //InitializeNoseHooverCurrentSystem();
  InitializeNoseHooverAllSystems();

  // compute initial energy
  InitializeForcesAllSystems();

  // Molecular-Dynamics initializing period to remove excessive kinetic energy due to
  // poor equilibration of the positions (use with caution)
  // Velocity-scaling scales the velocities at each time step to the desired temperature
/*
  for(CurrentCycle=0;CurrentCycle<NumberOfVelocityScalingCycles;CurrentCycle++)
  {
    for(CurrentSystem=0;CurrentSystem<NumberOfSystems;CurrentSystem++)
    {
      // scake the velocity to the exact temperature
      AdjustVelocitiesToTemperature();

      // regularly output system status and restart files
      if(CurrentCycle%PrintEvery==0)
      {
        PrintIntervalStatusEquilibration(CurrentCycle,NumberOfEquilibrationCycles,OutputFilePtr[CurrentSystem]);
        PrintRestartFile();
      }
      // evolve the system a full time-step
      Integration();
    }
  }
*/

  InitializesEnergyAveragesAllSystems();

  for(CurrentSystem=0;CurrentSystem<NumberOfSystems;CurrentSystem++)
  {
    ReferenceEnergy[CurrentSystem]=ConservedEnergy[CurrentSystem];
    Drift[CurrentSystem]=0.0;
  }

  // Molecular-Dynamics initializing period to achieve a rapid equilibration of the velocities
  SimulationStage=VELOCITY_EQUILIBRATION;
  for(CurrentCycle=0;CurrentCycle<NumberOfEquilibrationCycles;CurrentCycle++)
  {
    for(CurrentSystem=0;CurrentSystem<NumberOfSystems;CurrentSystem++)
    {
      // regularly output system status and restart files
      if(CurrentCycle%PrintEvery==0)
      {
        PrintIntervalStatusEquilibration(CurrentCycle,NumberOfEquilibrationCycles,OutputFilePtr[CurrentSystem]);
        PrintRestartFile();
      }

      // particle insertion/deletion move for the osmotic-ensemble(MuPT), anisotropic osmotic-ensemble (MuPTPR) and MuVT ensemble
      if(((Ensemble[CurrentSystem]==MuPT)||(Ensemble[CurrentSystem]==MuPTPR)||(Ensemble[CurrentSystem]==MuVT))&&(NumberOfComponents>0))
      {
        CurrentComponent=(int)(RandomNumber()*NumberOfComponents);
        if((CurrentCycle%(Components[CurrentComponent].SwapEvery)==0)&&
           (Components[CurrentComponent].FractionOfSwapMove>0.0))
        {
          NumberOfMoleculesBeforeSwap=NumberOfAdsorbateMolecules[CurrentSystem]+NumberOfCationMolecules[CurrentSystem];

          if(RandomNumber()<0.5) SwapAddMove();
          else SwapRemoveMove();

          // an accepted insertion/deletion changes the forces (and stress) on all the atoms:
          // recompute them before the next integration step (the new molecule has no forces yet)
          if(NumberOfAdsorbateMolecules[CurrentSystem]+NumberOfCationMolecules[CurrentSystem]!=NumberOfMoleculesBeforeSwap)
            CalculateForce();

          // the velocities of an inserted molecule are only made consistent with its fixed bonds ('InitializeVelocityAdsorbate/Cation'):
          // remove the velocity components along its other constraints (fixed bends, dihedrals, inversion bends) with RATTLE
          if((NumberOfAdsorbateMolecules[CurrentSystem]+NumberOfCationMolecules[CurrentSystem]>NumberOfMoleculesBeforeSwap)&&
             ((Components[CurrentComponent].NumberOfConstraintBends>0)||(Components[CurrentComponent].NumberOfConstraintInversionBends>0)||
              (Components[CurrentComponent].NumberOfConstraintTorsions>0)||(Components[CurrentComponent].NumberOfConstraintImproperTorsions>0)))
            RattleStageTwo();
        }
      }

      // evolve the system a full time-step
      Integration();

      // prevent heating of the core-shells during the equilibration (adiabatic start)
      AdjustCoreShellVelocities();

      // update the current energy-drift
      // (the absolute drift is used when the reference energy is zero, e.g. for an empty system)
      if(ReferenceEnergy[CurrentSystem]!=0.0)
        Drift[CurrentSystem]+=fabs((ConservedEnergy[CurrentSystem]-ReferenceEnergy[CurrentSystem])/ReferenceEnergy[CurrentSystem]);
      else
        Drift[CurrentSystem]+=fabs(ConservedEnergy[CurrentSystem]-ReferenceEnergy[CurrentSystem]);
    }

    if((CurrentCycle>0)&&(WriteBinaryRestartFileEvery>0)&&(CurrentCycle%WriteBinaryRestartFileEvery==0))
      WriteBinaryRestartFiles();

    ContinueAfterCrashLabel2:;
  }


  // initialize sampling-routines at the start of the production run
  for(CurrentSystem=0;CurrentSystem<NumberOfSystems;CurrentSystem++)
  {
    int nr_core_shells=0;

    // core-shell frameworks: the relative core-shell motion is kept cold during the equilibration only (adiabatic start);
    // in the production run the shells move freely with their own mass, so from here on their (free) degrees of freedom
    // are counted (temperature and thermostat consistent with the kinetic energy, which includes the shells)
    if(Framework[CurrentSystem].FrameworkModel==FLEXIBLE)
    {
      int f1,k,nr_shell_free=0;

      for(f1=0;f1<Framework[CurrentSystem].NumberOfFrameworks;f1++)
      {
        nr_core_shells+=Framework[CurrentSystem].NumberOfCoreShells[f1];
        if(Framework[CurrentSystem].FrameworkModels[f1]!=FLEXIBLE) continue;
        for(k=0;k<Framework[CurrentSystem].NumberOfAtoms[f1];k++)
          if(PseudoAtoms[Framework[CurrentSystem].Atoms[f1][k].Type].CoreShell==SHELL)
            nr_shell_free+=(Framework[CurrentSystem].Atoms[f1][k].Fixed.x?0:1)+(Framework[CurrentSystem].Atoms[f1][k].Fixed.y?0:1)+
                           (Framework[CurrentSystem].Atoms[f1][k].Fixed.z?0:1);
      }
      if(nr_shell_free>0)
      {
        DegreesOfFreedom[CurrentSystem]+=nr_shell_free;
        DegreesOfFreedomTranslation[CurrentSystem]+=nr_shell_free;
        DegreesOfFreedomFramework[CurrentSystem]+=nr_shell_free;
        UpdateNoseHooverDegreesOfFreedomCurrentSystem();
      }
    }

    if(Ensemble[CurrentSystem]!=RunEnsemble[CurrentSystem])
    {
      Ensemble[CurrentSystem]=RunEnsemble[CurrentSystem];

      // the ensemble changed: the thermo/barostat settings and the conserved energy depend on the ensemble
      SwitchEnsembleNoseHooverCurrentSystem();

      // the strain-derivative (and hence the stress used by the barostat) depends on the ensemble:
      // it is only symmetrized when the cell is not of the upper-triangular type
      CalculateForce();

      ComputeKineticEnergySystem();
      ComputeNoseHooverEnergySystem();
      ConservedEnergy[CurrentSystem]=UTotal[CurrentSystem]+UKinetic[CurrentSystem]+UNoseHoover[CurrentSystem];
    }
    else if(nr_core_shells>0)
    {
      // core-shells: 'AdjustCoreShellVelocities' (after the last equilibration step) changed the kinetic energy, and the
      // change of the degrees of freedom changes the thermostat energy: recompute the conserved energy before using it as reference
      ComputeKineticEnergySystem();
      ComputeNoseHooverEnergySystem();
      ConservedEnergy[CurrentSystem]=UTotal[CurrentSystem]+UKinetic[CurrentSystem]+UNoseHoover[CurrentSystem];
    }

    ReferenceEnergy[CurrentSystem]=ConservedEnergy[CurrentSystem];
    Drift[CurrentSystem]=0.0;

    SampleRadialDistributionFunction(INITIALIZE);
    SampleProjectedLengthsDistributionFunction(INITIALIZE);
    SampleProjectedAnglesDistributionFunction(INITIALIZE);
    SampleNumberOfMoleculesHistogram(INITIALIZE);
    SamplePositionHistogram(INITIALIZE);
    SampleFreeEnergyProfile(INITIALIZE);
    SampleEndToEndDistanceHistogram(INITIALIZE);
    SampleEnergyHistogram(INITIALIZE);
    SampleFrameworkSpacingHistogram(INITIALIZE);
    SampleResidenceTimes(INITIALIZE);
    SampleDistanceHistogram(INITIALIZE);
    SampleBendAngleHistogram(INITIALIZE);
    SampleDihedralAngleHistogram(INITIALIZE);
    SampleAngleBetweenPlanesHistogram(INITIALIZE);
    SampleMoleculePropertyHistogram(INITIALIZE);
    SampleInfraRedSpectra(INITIALIZE);
    SampleMeanSquaredDisplacementOrderN(INITIALIZE);
    SampleVelocityAutoCorrelationFunctionOrderN(INITIALIZE);
    SampleRotationalVelocityAutoCorrelationFunctionOrderN(INITIALIZE);
    SampleMolecularOrientationAutoCorrelationFunctionOrderN(INITIALIZE);
    SampleBondOrientationAutoCorrelationFunctionOrderN(INITIALIZE);
    SampleMeanSquaredDisplacement(INITIALIZE);
    SampleVelocityAutoCorrelationFunction(INITIALIZE);
    SampleDensityProfile3DVTKGrid(INITIALIZE);
    SampleCOMDensityProfile3DVTKGrid(INITIALIZE);
    SampleCationAndAdsorptionSites(INITIALIZE);
    SampleDcTSTConfigurationFiles(INITIALIZE);
    SamplePDBMovies(INITIALIZE,-1);
  }

  // Molecular-Dynamics production run
  // loop over the amount of production cycles (MD integration steps)
  SimulationStage=PRODUCTION;
  for(CurrentCycle=0;CurrentCycle<NumberOfCycles;CurrentCycle++)
  {
    // detect erroneous chirality changes
    for(CurrentSystem=0;CurrentSystem<NumberOfSystems;CurrentSystem++)
      CheckChiralityMolecules();

    // loop over all the systems and handle one by one
    for(CurrentSystem=0;CurrentSystem<NumberOfSystems;CurrentSystem++)
    {
      // update all the average energies
      UpdateEnergyAveragesCurrentSystem();

      if(CurrentCycle%PrintPropertiesEvery==0)
        PrintPropertyStatus(CurrentCycle,NumberOfCycles,OutputFilePtr[CurrentSystem]);

      if(CurrentCycle%PrintEvery==0)
      {
        PrintIntervalStatusProduction(CurrentCycle,NumberOfCycles,OutputFilePtr[CurrentSystem]);
        PrintRestartFile();
      }

      // particle insertion/deletion move for the osmotic-ensemble(MuPT), anisotropic osmotic-ensemble (MuPTPR) and MuVT ensemble
      if(((Ensemble[CurrentSystem]==MuPT)||(Ensemble[CurrentSystem]==MuPTPR)||(Ensemble[CurrentSystem]==MuVT))&&(NumberOfComponents>0))
      {
        CurrentComponent=(int)(RandomNumber()*NumberOfComponents);
        if((CurrentCycle%(Components[CurrentComponent].SwapEvery)==0)&&
           (Components[CurrentComponent].FractionOfSwapMove>0.0))
        {
          NumberOfMoleculesBeforeSwap=NumberOfAdsorbateMolecules[CurrentSystem]+NumberOfCationMolecules[CurrentSystem];

          if(RandomNumber()<0.5) SwapAddMove();
          else SwapRemoveMove();

          // an accepted insertion/deletion changes the forces (and stress) on all the atoms:
          // recompute them before the next integration step (the new molecule has no forces yet)
          if(NumberOfAdsorbateMolecules[CurrentSystem]+NumberOfCationMolecules[CurrentSystem]!=NumberOfMoleculesBeforeSwap)
            CalculateForce();

          // the velocities of an inserted molecule are only made consistent with its fixed bonds ('InitializeVelocityAdsorbate/Cation'):
          // remove the velocity components along its other constraints (fixed bends, dihedrals, inversion bends) with RATTLE
          if((NumberOfAdsorbateMolecules[CurrentSystem]+NumberOfCationMolecules[CurrentSystem]>NumberOfMoleculesBeforeSwap)&&
             ((Components[CurrentComponent].NumberOfConstraintBends>0)||(Components[CurrentComponent].NumberOfConstraintInversionBends>0)||
              (Components[CurrentComponent].NumberOfConstraintTorsions>0)||(Components[CurrentComponent].NumberOfConstraintImproperTorsions>0)))
            RattleStageTwo();
        }
      }

      for(CurrentComponent=0;CurrentComponent<NumberOfComponents;CurrentComponent++)
      {
        if(Components[CurrentComponent].FractionOfWidomMove>0.0)
          WidomMove();
      }

      // evolve the system a full time step
      Integration();

      // update the current energy-drift
      // (the absolute drift is used when the reference energy is zero, e.g. for an empty system)
      if(ReferenceEnergy[CurrentSystem]!=0.0)
        Drift[CurrentSystem]+=fabs((ConservedEnergy[CurrentSystem]-ReferenceEnergy[CurrentSystem])/
              ReferenceEnergy[CurrentSystem]);
      else
        Drift[CurrentSystem]+=fabs(ConservedEnergy[CurrentSystem]-ReferenceEnergy[CurrentSystem]);

      if(Drift[CurrentSystem]/(CurrentCycle+1.0)>1e2)
      {
        //only proceed if the ensemble is not MuVT, MuPT or MuPTPR
        if(!((Ensemble[CurrentSystem]==MuPT)||(Ensemble[CurrentSystem]==MuPTPR)||(Ensemble[CurrentSystem]==MuVT)))
        {
          fprintf(OutputFilePtr[CurrentSystem],"\n\nERROR: unstable integration (energy drift %g > 1e2, simulation stopped)\n\n",Drift[CurrentSystem]/(CurrentCycle+1.0));
          fprintf(OutputFilePtr[CurrentSystem],"Check that: 1) all interaction are defined properly\n");
          fprintf(OutputFilePtr[CurrentSystem],"            2) the time step is not too large\n");
          fprintf(OutputFilePtr[CurrentSystem],"            3) the system is equilibrated\n\n");
          fflush(OutputFilePtr[CurrentSystem]);
          exit(1);
        }
      }
    }

    for(CurrentSystem=0;CurrentSystem<NumberOfSystems;CurrentSystem++)
    {
      SampleRadialDistributionFunction(SAMPLE);
      SampleProjectedLengthsDistributionFunction(SAMPLE);
      SampleProjectedAnglesDistributionFunction(SAMPLE);
      SampleNumberOfMoleculesHistogram(SAMPLE);
      SamplePositionHistogram(SAMPLE);
      SampleFreeEnergyProfile(SAMPLE);
      SampleEndToEndDistanceHistogram(SAMPLE);
      SampleEnergyHistogram(SAMPLE);
      SampleFrameworkSpacingHistogram(SAMPLE);
      SampleResidenceTimes(SAMPLE);
      SampleDistanceHistogram(SAMPLE);
      SampleBendAngleHistogram(SAMPLE);
      SampleDihedralAngleHistogram(SAMPLE);
      SampleAngleBetweenPlanesHistogram(SAMPLE);
      SampleMoleculePropertyHistogram(SAMPLE);
      SampleInfraRedSpectra(SAMPLE);
      SampleMeanSquaredDisplacementOrderN(SAMPLE);
      SampleVelocityAutoCorrelationFunctionOrderN(SAMPLE);
      SampleRotationalVelocityAutoCorrelationFunctionOrderN(SAMPLE);
      SampleMolecularOrientationAutoCorrelationFunctionOrderN(SAMPLE);
      SampleBondOrientationAutoCorrelationFunctionOrderN(SAMPLE);
      SampleMeanSquaredDisplacement(SAMPLE);
      SampleVelocityAutoCorrelationFunction(SAMPLE);
      SampleDensityProfile3DVTKGrid(SAMPLE);
      SampleCOMDensityProfile3DVTKGrid(SAMPLE);
      SampleCationAndAdsorptionSites(SAMPLE);
      SampleDcTSTConfigurationFiles(SAMPLE);
      SamplePDBMovies(SAMPLE,-1);
    }

    if((CurrentCycle>0)&&(WriteBinaryRestartFileEvery>0)&&(CurrentCycle%WriteBinaryRestartFileEvery==0))
      WriteBinaryRestartFiles();

    ContinueAfterCrashLabel3:;

    for(CurrentSystem=0;CurrentSystem<NumberOfSystems;CurrentSystem++)
    {
      // regulary output sampling function
      SampleRadialDistributionFunction(PRINT);
      SampleProjectedLengthsDistributionFunction(PRINT);
      SampleProjectedAnglesDistributionFunction(PRINT);
      SampleNumberOfMoleculesHistogram(PRINT);
      SamplePositionHistogram(PRINT);
      SampleFreeEnergyProfile(PRINT);
      SampleEndToEndDistanceHistogram(PRINT);
      SampleEnergyHistogram(PRINT);
      SampleFrameworkSpacingHistogram(PRINT);
      SampleResidenceTimes(PRINT);
      SampleDistanceHistogram(PRINT);
      SampleBendAngleHistogram(PRINT);
      SampleDihedralAngleHistogram(PRINT);
      SampleAngleBetweenPlanesHistogram(PRINT);
      SampleMoleculePropertyHistogram(PRINT);
      SampleInfraRedSpectra(PRINT);
      SampleMeanSquaredDisplacementOrderN(PRINT);
      SampleVelocityAutoCorrelationFunctionOrderN(PRINT);
      SampleRotationalVelocityAutoCorrelationFunctionOrderN(PRINT);
      SampleMolecularOrientationAutoCorrelationFunctionOrderN(PRINT);
      SampleBondOrientationAutoCorrelationFunctionOrderN(PRINT);
      SampleMeanSquaredDisplacement(PRINT);
      SampleVelocityAutoCorrelationFunction(PRINT);
      SampleDensityProfile3DVTKGrid(PRINT);
      SampleCOMDensityProfile3DVTKGrid(PRINT);
      SampleCationAndAdsorptionSites(PRINT);
      SampleDcTSTConfigurationFiles(PRINT);
      if(Movies[CurrentSystem]&&(CurrentCycle%WriteMoviesEvery[CurrentSystem]==0))
        SamplePDBMovies(PRINT,-1);
    }
  }

  if(WriteBinaryRestartFileEvery>0)
    WriteBinaryRestartFiles();

  // output the sampled properties of the final state (as for Monte Carlo)
  for(CurrentSystem=0;CurrentSystem<NumberOfSystems;CurrentSystem++)
  {
    SampleRadialDistributionFunction(PRINT);
    SampleProjectedLengthsDistributionFunction(PRINT);
    SampleProjectedAnglesDistributionFunction(PRINT);
    SampleNumberOfMoleculesHistogram(PRINT);
    SamplePositionHistogram(PRINT);
    SampleFreeEnergyProfile(PRINT);
    SampleEndToEndDistanceHistogram(PRINT);
    SampleEnergyHistogram(PRINT);
    SampleFrameworkSpacingHistogram(PRINT);
    SampleResidenceTimes(PRINT);
    SampleDistanceHistogram(PRINT);
    SampleBendAngleHistogram(PRINT);
    SampleDihedralAngleHistogram(PRINT);
    SampleAngleBetweenPlanesHistogram(PRINT);
    SampleMoleculePropertyHistogram(PRINT);
    SampleInfraRedSpectra(PRINT);
    SampleMeanSquaredDisplacementOrderN(PRINT);
    SampleVelocityAutoCorrelationFunctionOrderN(PRINT);
    SampleRotationalVelocityAutoCorrelationFunctionOrderN(PRINT);
    SampleMolecularOrientationAutoCorrelationFunctionOrderN(PRINT);
    SampleBondOrientationAutoCorrelationFunctionOrderN(PRINT);
    SampleMeanSquaredDisplacement(PRINT);
    SampleVelocityAutoCorrelationFunction(PRINT);
    SampleDensityProfile3DVTKGrid(PRINT);
    SampleCOMDensityProfile3DVTKGrid(PRINT);
    SampleCationAndAdsorptionSites(PRINT);
    SampleDcTSTConfigurationFiles(PRINT);
  }

  // finalize and clean up
  // (each 'FINALIZE' frees the data of all the systems: call them once, not in a loop over the systems)
  SampleRadialDistributionFunction(FINALIZE);
  SampleProjectedLengthsDistributionFunction(FINALIZE);
  SampleProjectedAnglesDistributionFunction(FINALIZE);
  SampleNumberOfMoleculesHistogram(FINALIZE);
  SamplePositionHistogram(FINALIZE);
  SampleFreeEnergyProfile(FINALIZE);
  SampleEndToEndDistanceHistogram(FINALIZE);
  SampleEnergyHistogram(FINALIZE);
  SampleFrameworkSpacingHistogram(FINALIZE);
  SampleResidenceTimes(FINALIZE);
  SampleDistanceHistogram(FINALIZE);
  SampleBendAngleHistogram(FINALIZE);
  SampleDihedralAngleHistogram(FINALIZE);
  SampleAngleBetweenPlanesHistogram(FINALIZE);
  SampleMoleculePropertyHistogram(FINALIZE);
  SampleInfraRedSpectra(FINALIZE);
  SampleMeanSquaredDisplacementOrderN(FINALIZE);
  SampleVelocityAutoCorrelationFunctionOrderN(FINALIZE);
  SampleRotationalVelocityAutoCorrelationFunctionOrderN(FINALIZE);
  SampleMolecularOrientationAutoCorrelationFunctionOrderN(FINALIZE);
  SampleBondOrientationAutoCorrelationFunctionOrderN(FINALIZE);
  SampleMeanSquaredDisplacement(FINALIZE);
  SampleVelocityAutoCorrelationFunction(FINALIZE);
  SampleDensityProfile3DVTKGrid(FINALIZE);
  SampleCOMDensityProfile3DVTKGrid(FINALIZE);
  SampleCationAndAdsorptionSites(FINALIZE);
  SampleDcTSTConfigurationFiles(FINALIZE);
  SamplePDBMovies(FINALIZE,-1);

  // print post-status
  PrintPostSimulationStatus();
  CloseOutputFile();
}
