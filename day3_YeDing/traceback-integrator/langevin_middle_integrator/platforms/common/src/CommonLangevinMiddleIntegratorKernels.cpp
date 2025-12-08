/* -------------------------------------------------------------------------- *
 *                                   OpenMM                                   *
 * -------------------------------------------------------------------------- *
 * This is part of the OpenMM molecular simulation toolkit originating from   *
 * Simbios, the NIH National Center for Physics-Based Simulation of           *
 * Biological Structures at Stanford, funded under the NIH Roadmap for        *
 * Medical Research, grant U54 GM072970. See https://simtk.org.               *
 *                                                                            *
 * Portions copyright (c) 2008-2023 Stanford University and the Authors.      *
 * Authors: Peter Eastman                                                     *
 * Contributors:                                                              *
 *                                                                            *
 * This program is free software: you can redistribute it and/or modify       *
 * it under the terms of the GNU Lesser General Public License as published   *
 * by the Free Software Foundation, either version 3 of the License, or       *
 * (at your option) any later version.                                        *
 *                                                                            *
 * This program is distributed in the hope that it will be useful,            *
 * but WITHOUT ANY WARRANTY; without even the implied warranty of             *
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the              *
 * GNU Lesser General Public License for more details.                        *
 *                                                                            *
 * You should have received a copy of the GNU Lesser General Public License   *
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.      *
 * -------------------------------------------------------------------------- */

#include "CommonLangevinMiddleIntegratorKernels.h"
#include "CommonLangevinMiddleIntegratorSources.h"
#include "openmm/common/ContextSelector.h"
#include "openmm/common/ExpressionUtilities.h"
#include "openmm/Context.h"
#include "openmm/reference/SimTKOpenMMRealType.h"
#include "openmm/reference/SimTKOpenMMUtilities.h"
#include <algorithm>
#include <cmath>
#include <iterator>
#include <set>
#include <string>
#include <iostream>

using namespace OpenMM;
using namespace std;
using namespace OpenMMTracebackIntegrators;


void CommonIntegrateLangevinMiddleStepKernel::initialize(const System& system, const LangevinMiddleIntegrator& integrator) {
    cc.initializeContexts();
    ContextSelector selector(cc);
    cc.getIntegrationUtilities().initRandomNumberGenerator(integrator.getRandomNumberSeed());

    
    // Initialize the buffer for positions and atom indices
    numBufferFrames = integrator.getNumFramesBuffered();
    // Enable buffering only if numBufferFrames > 0
    if(numBufferFrames > 0){
        positionsDeviceBuffer.resize(numBufferFrames);
        atomsIndexsBuffer.resize(numBufferFrames);
        if(cc.getUseMixedPrecision()){
            positionsCorrectionDeviceBuffer.resize(numBufferFrames);
        }
        enableBuffering = true;
    }
    map<string, string> defines;
    if(enableBuffering){
        defines["USE_POS_BUFFER"] = "1";
        if(cc.getUseMixedPrecision()){
            defines["USE_POS_CORRECTION_BUFFER"] = "1";
        }
    }

    ComputeProgram program = cc.compileProgram(CommonLangevinMiddleIntegratorSources::langevinMiddle, defines);
    kernel1 = program->createKernel("integrateLangevinMiddlePart1");
    kernel2 = program->createKernel("integrateLangevinMiddlePart2");
    kernel3 = program->createKernel("integrateLangevinMiddlePart3");
    

    if (cc.getUseDoublePrecision() || cc.getUseMixedPrecision()) {
        params.initialize<double>(cc, 2, "langevinMiddleParams");
        oldDelta.initialize<mm_double4>(cc, cc.getPaddedNumAtoms(), "oldDelta");
        if(enableBuffering){
            if(cc.getUseDoublePrecision()){
                for(int ii  = 0; ii < numBufferFrames; ii++){
                    stringstream ss;
                    ss << ii;
                    positionsDeviceBuffer[ii].initialize<mm_double4>(cc, cc.getPaddedNumAtoms(), "posBuffer"+ss.str());
                    atomsIndexsBuffer[ii].initialize<int>(cc, cc.getPaddedNumAtoms(), "atomsIndexBuffer"+ss.str());
                }    
            } else if (cc.getUseMixedPrecision()){
                for(int ii  = 0; ii < numBufferFrames; ii++){
                    stringstream ss;
                    ss << ii;
                    positionsDeviceBuffer[ii].initialize<mm_float4>(cc, cc.getPaddedNumAtoms(), "posBuffer"+ss.str());
                    atomsIndexsBuffer[ii].initialize<int>(cc, cc.getPaddedNumAtoms(), "atomsIndexBuffer"+ss.str());
                    positionsCorrectionDeviceBuffer[ii].initialize<mm_float4>(cc, cc.getPaddedNumAtoms(), "posCorrectionBuffer"+ss.str());
                }
            }

        }
    }
    else {
        params.initialize<float>(cc, 2, "langevinMiddleParams");
        oldDelta.initialize<mm_float4>(cc, cc.getPaddedNumAtoms(), "oldDelta");
        if(enableBuffering){
            for(int ii  = 0; ii < numBufferFrames; ii++){
                stringstream ss;
                ss << ii;
                positionsDeviceBuffer[ii].initialize<mm_float4>(cc, cc.getPaddedNumAtoms(), "posBuffer"+ss.str());
                atomsIndexsBuffer[ii].initialize<int>(cc, cc.getPaddedNumAtoms(), "atomsIndexBuffer"+ss.str());
            }
        }
    }
    prevStepSize = -1.0;

    currentBufferIndex = 0;
    crashedFramePositions.resize(cc.getNumAtoms());
}

void CommonIntegrateLangevinMiddleStepKernel::execute(ContextImpl& context, const LangevinMiddleIntegrator& integrator) {
    ContextSelector selector(cc);
    IntegrationUtilities& integration = cc.getIntegrationUtilities();
    int numAtoms = cc.getNumAtoms();
    int paddedNumAtoms = cc.getPaddedNumAtoms();
    if (!hasInitializedKernels) {
        hasInitializedKernels = true;
        kernel1->addArg(numAtoms);
        kernel1->addArg(paddedNumAtoms);
        kernel1->addArg(cc.getVelm());
        kernel1->addArg(cc.getLongForceBuffer());
        kernel1->addArg(integration.getStepSize());
        kernel2->addArg(numAtoms);
        kernel2->addArg(cc.getVelm());
        kernel2->addArg(integration.getPosDelta());
        kernel2->addArg(oldDelta);
        kernel2->addArg(params);
        kernel2->addArg(integration.getStepSize());
        kernel2->addArg(integration.getRandom());
        kernel2->addArg(); // Random index will be set just before it is executed.
        kernel3->addArg(numAtoms);
        kernel3->addArg(cc.getPosq());
        kernel3->addArg(cc.getVelm());
        kernel3->addArg(integration.getPosDelta());
        kernel3->addArg(oldDelta);
        kernel3->addArg(integration.getStepSize());    
        if(enableBuffering){
            kernel3->addArg(); // posBufferArray
            kernel3->addArg(); // atomsIndexBufferArray
            kernel3->addArg(cc.getAtomIndexArray());
            if(cc.getUseMixedPrecision()){
                kernel3->addArg(); // posCorrectionBufferArray
            }
        }
        if (cc.getUseMixedPrecision())
            kernel3->addArg(cc.getPosqCorrection());
    }
    double temperature = integrator.getTemperature();
    double friction = integrator.getFriction();
    double stepSize = integrator.getStepSize();
    cc.getIntegrationUtilities().setNextStepSize(stepSize);
    if (temperature != prevTemp || friction != prevFriction || stepSize != prevStepSize) {
        // Calculate the integration parameters.

        double kT = BOLTZ*temperature;
        double vscale = exp(-stepSize*friction);
        double noisescale = sqrt(kT*(1-vscale*vscale));
        vector<double> p(params.getSize());
        p[0] = vscale;
        p[1] = noisescale;
        params.upload(p, true);
        prevTemp = temperature;
        prevFriction = friction;
        prevStepSize = stepSize;
    }

    // Perform the integration.

    kernel2->setArg(7, integration.prepareRandomNumbers(cc.getPaddedNumAtoms()));
    kernel1->execute(numAtoms);
    integration.applyVelocityConstraints(integrator.getConstraintTolerance());
    kernel2->execute(numAtoms);
    integration.applyConstraints(integrator.getConstraintTolerance());
    if(enableBuffering){
        kernel3->setArg(6, positionsDeviceBuffer[currentBufferIndex]);
        kernel3->setArg(7, atomsIndexsBuffer[currentBufferIndex]);
        if(cc.getUseMixedPrecision()){
            kernel3->setArg(9, positionsCorrectionDeviceBuffer[currentBufferIndex]);
        }
    }

    kernel3->execute(numAtoms);
    currentBufferIndex = (currentBufferIndex + 1) % numBufferFrames;
    integration.computeVirtualSites();

    // Update the time and step count.

    cc.setTime(cc.getTime()+stepSize);
    cc.setStepCount(cc.getStepCount()+1);
    cc.reorderAtoms();
    
}

void CommonIntegrateLangevinMiddleStepKernel::execute_half_stepsize(ContextImpl& context, const LangevinMiddleIntegrator& integrator) {
    ContextSelector selector(cc);
    IntegrationUtilities& integration = cc.getIntegrationUtilities();
    int numAtoms = cc.getNumAtoms();
    int paddedNumAtoms = cc.getPaddedNumAtoms();

    double stepSize = integrator.getStepSize();
    double halfStepSize = stepSize * 0.5;
    if (!hasInitializedKernels) {
        hasInitializedKernels = true;
        kernel1->addArg(numAtoms);
        kernel1->addArg(paddedNumAtoms);
        kernel1->addArg(cc.getVelm());
        kernel1->addArg(cc.getLongForceBuffer());
        kernel1->addArg(integration.getStepSize());
        kernel2->addArg(numAtoms);
        kernel2->addArg(cc.getVelm());
        kernel2->addArg(integration.getPosDelta());
        kernel2->addArg(oldDelta);
        kernel2->addArg(params);
        kernel2->addArg(integration.getStepSize());
        kernel2->addArg(integration.getRandom());
        kernel2->addArg(); // Random index will be set just before it is executed.
        kernel3->addArg(numAtoms);
        kernel3->addArg(cc.getPosq());
        kernel3->addArg(cc.getVelm());
        kernel3->addArg(integration.getPosDelta());
        kernel3->addArg(oldDelta);
        kernel3->addArg(integration.getStepSize());
        if(enableBuffering){
            kernel3->addArg(); // posBufferArray
            kernel3->addArg(); // atomsIndexBufferArray
            kernel3->addArg(cc.getAtomIndexArray());
            if(cc.getUseMixedPrecision()){
                kernel3->addArg(); // posCorrectionBufferArray
            }
        }
        if (cc.getUseMixedPrecision())
            kernel3->addArg(cc.getPosqCorrection());
    }
    double temperature = integrator.getTemperature();
    double friction = integrator.getFriction();
    
    // This step size only have effect on the nosing part.
    //double stepSize = integrator.getStepSize() * 0.5;

    cc.getIntegrationUtilities().setNextStepSize(halfStepSize);
    if (temperature != prevTemp || friction != prevFriction || halfStepSize != prevStepSize) {
        // Calculate the integration parameters.

        double kT = BOLTZ*temperature;
        double vscale = exp(-halfStepSize*friction);
        double noisescale = sqrt(kT*(1-vscale*vscale));
        vector<double> p(params.getSize());
        p[0] = vscale;
        p[1] = noisescale;
        params.upload(p, true);
        prevTemp = temperature;
        prevFriction = friction;
        prevStepSize = halfStepSize;
    }

    // Perform the integration.

    kernel2->setArg(7, integration.prepareRandomNumbers(cc.getPaddedNumAtoms()));
    kernel1->setArg(4, halfStepSize);
    kernel2->setArg(5, halfStepSize);
    kernel1->execute(numAtoms);
    integration.applyVelocityConstraints(integrator.getConstraintTolerance());
    kernel2->execute(numAtoms);
    integration.applyConstraints(integrator.getConstraintTolerance());
    kernel3->setArg(5, halfStepSize);
    if(enableBuffering){
        kernel3->setArg(6, positionsDeviceBuffer[currentBufferIndex]);
        kernel3->setArg(7, atomsIndexsBuffer[currentBufferIndex]);
        kernel3->setArg(9, positionsCorrectionDeviceBuffer[currentBufferIndex]);
    }    
    kernel3->execute(numAtoms);
    currentBufferIndex = (currentBufferIndex + 1) % numBufferFrames;
    integration.computeVirtualSites();

    // Do not Update the time and step count.

    //cc.setTime(cc.getTime()+stepSize);
    //cc.setStepCount(cc.getStepCount()+1);
    cc.reorderAtoms();   
}

double CommonIntegrateLangevinMiddleStepKernel::computeKineticEnergy(ContextImpl& context, const LangevinMiddleIntegrator& integrator) {
    return cc.getIntegrationUtilities().computeKineticEnergy(0.0);
}

const vector<Vec3>& CommonIntegrateLangevinMiddleStepKernel::getCrashedFrame(ContextImpl& context, const LangevinMiddleIntegrator& integrator, int frameBufferIndex) const{
    ContextSelector selector(cc);
    int numPaddedAtoms = cc.getPaddedNumAtoms();
    int numAtoms = cc.getNumAtoms();

    if(numBufferFrames <= 0){
        throw OpenMMException("Buffering is not enabled");
    }
    if(frameBufferIndex < 0 || frameBufferIndex >= numBufferFrames){
        throw OpenMMException("frameBufferIndex is out of range");
    }

    vector<mm_float4> positions_raw_float(numPaddedAtoms);
    vector<mm_float4> positions_raw_float_correction(numPaddedAtoms);
    vector<mm_double4> positions_raw_double(numPaddedAtoms);

    vector<int> atomIndexs(numPaddedAtoms);

    int realBufferIndex = (frameBufferIndex + currentBufferIndex) % numBufferFrames;
    // Download the positions and atom indices from the device buffer
    if(cc.getUseDoublePrecision()){
        positionsDeviceBuffer[realBufferIndex].download(positions_raw_double);
    } else if (cc.getUseMixedPrecision()){
        positionsDeviceBuffer[realBufferIndex].download(positions_raw_float);
        positionsCorrectionDeviceBuffer[realBufferIndex].download(positions_raw_float_correction);
    } else {
        positionsDeviceBuffer[realBufferIndex].download(positions_raw_float);
    }
    atomsIndexsBuffer[realBufferIndex].download(atomIndexs);

    vector<Vec3>& positions = const_cast<vector<Vec3>&>(crashedFramePositions);
    for (int ii  = 0; ii < numAtoms; ii ++){
        if(cc.getUseDoublePrecision()){
            positions[atomIndexs[ii]] = Vec3(positions_raw_double[ii].x, positions_raw_double[ii].y, positions_raw_double[ii].z);
        } else if (cc.getUseMixedPrecision()){
            //mm_int4 offset = cc.getPosCellOffsets()[ii];
            positions[atomIndexs[ii]] = Vec3(
                (double)positions_raw_float[ii].x+(double)positions_raw_float_correction[ii].x, 
                (double)positions_raw_float[ii].y+(double)positions_raw_float_correction[ii].y, 
                (double)positions_raw_float[ii].z+(double)positions_raw_float_correction[ii].z);
                //-boxVectors[0]*offset.x-boxVectors[1]*offset.y-boxVectors[2]*offset.z;
        } else {
            positions[atomIndexs[ii]] = Vec3(positions_raw_float[ii].x, positions_raw_float[ii].y, positions_raw_float[ii].z);
        }
    }
    return positions;
}
