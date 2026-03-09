#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <iostream>
#include <cassert>
#include <queue>
#include <map>
#include <vector>
//#include "graph.h"
#include "cone.h"

using namespace std;

void createCone(const graph* circuit, coneArray* cones);
int getSignalType(const graph* circuit, int signalID);

void createCone(const graph* circuit, coneArray* coneArrStruct) {
//TODO
//		- PS, PI, FixedOnes, FixedZeros
//		- copy nodeList from circuit
	coneArrStruct->numCones = circuit->numPOs + circuit->numFFs;
	coneArrStruct->numPOs = circuit->numPOs;
	coneArrStruct->numFFs = circuit->numFFs;
	int numPOs = circuit->numPOs;
	int numFFs = circuit->numFFs;
	coneArrStruct->POs = (cone*)malloc(sizeof(cone) * numPOs);
	coneArrStruct->FFs = (cone*)malloc(sizeof(cone) * numFFs);
	
	
	for (int coneCounter = 0; coneCounter < numPOs + numFFs; coneCounter++) {
		queue<int> nodeIDQ;	
		vector<bool> nodeIsInCone(circuit->numNodes, false);
		vector<bool> signalIsInCone(circuit->numSignals, false);
		vector<bool> nodeWasExplored(circuit->numNodes, false);//will use to make program faster
		map<int, bool> sigPSs; //bool is a dummy
		map<int, bool> sigPIs;
		map<int, bool> sigFixedOnes;
		map<int, bool> sigFixedZeros;
		cone* curCone;
		if (coneCounter < numPOs) {
			curCone = &coneArrStruct->POs[coneCounter];
			curCone->coneType = PO;
			curCone->OutputSignalID = circuit->POs[coneCounter];
		} else {
			curCone = &coneArrStruct->FFs[coneCounter - numPOs];
			curCone->coneType = FF;
			curCone->OutputSignalID = circuit->NS[coneCounter - numPOs];
		}
		
		curCone->numSignals = 1;
		signalIsInCone[curCone->OutputSignalID] = true;
		curCone->numPIs = 0;
		curCone->numFixedZeros = 0;
		curCone->numFixedOnes = 0;
		curCone->numNodes = 0;
		curCone->numPS = 0;
		
		
		//boundary condition: 
		int sigType = getSignalType(circuit, curCone->OutputSignalID);
		if (sigType != NORMAL) { //PO is PI, PS, fixed 1, or fixed 0
			switch (sigType) {
				case PI:
					sigPIs.insert(pair<int, bool>(curCone->OutputSignalID, true));
					break;
				case FIXED_ZERO:
					sigFixedZeros.insert(pair<int, bool>(curCone->OutputSignalID, true));
					break;
				case FIXED_ONE:
					sigFixedOnes.insert(pair<int, bool>(curCone->OutputSignalID, true));
					break;
				case PS:
					sigPSs.insert(pair<int, bool>(curCone->OutputSignalID, true));
					break;
				default:
					assert(0);
			}
		}	
		
		//find set of nodes in current cone
		int curNodeID = circuit->driverBlocks[curCone->OutputSignalID][0];//[0] bc signal has only 1 driving gate
		nodeIDQ.push(curNodeID);
		nodeIsInCone[curNodeID] = true;
		curCone->numNodes++;
		while (!nodeIDQ.empty()) {
			curNodeID = nodeIDQ.front();
			nodeIDQ.pop();
			if (nodeWasExplored[curNodeID] == false) {
				nodeWasExplored[curNodeID] = true;
				
				int leftInput = circuit->nodeList[curNodeID].leftInput;
				int rightInput = circuit->nodeList[curNodeID].rightInput;
				int sigTypeL = getgetSignalType(circuit, leftInput);
				
				if (sigTypeL == NORMAL) {
					nodeIDQ.push(circuit->driverBlocks[leftInput][0]);
					if (nodeIsInCone[circuit->driverBlocks[leftInput][0]] == false) {
						curCone->numNodes++;
						nodeIsInCone[circuit->driverBlocks[leftInput][0]] = true;
					}
				} else {
					switch (sigTypeL) {
						case PI:
							sigPIs.insert(pair<int, bool>(leftInput, true));
							break;
						case FIXED_ZERO:
							sigFixedZeros.insert(pair<int, bool>(leftInput, true));
							break;
						case FIXED_ONE:
							sigFixedOnes.insert(pair<int, bool>(leftInput, true));
							break;
						case PS:
							sigPSs.insert(pair<int, bool>(leftInput, true));
							break;
						default:
							assert(0);
					}
				}
				if (signalIsInCone[leftInput] == false) {
					curCone->numSignals++;
					signalIsInCone[leftInput] = true;
				}
				if (rightInput != -1) {
					int sigTypeR = getSignalType(circuit, rightInput);
					if (sigTypeR == NORMAL) {
						nodeIDQ.push(circuit->driverBlocks[rightInput][0]);
						if (nodeIsInCone[circuit->driverBlocks[rightInput][0]] == false) {
							curCone->numNodes++;
							nodeIsInCone[circuit->driverBlocks[rightInput][0]] = true;
						}
		 			} else {
						switch (sigTypeR) {
							case PI:
								sigPIs.insert(pair<int, bool>(rightInput, true));
								break;
							case FIXED_ZERO:
								sigFixedZeros.insert(pair<int, bool>(rightInput, true));
								break;
							case FIXED_ONE:
								sigFixedOnes.insert(pair<int, bool>(rightInput, true));
								break;
							case PS:
								sigPSs.insert(pair<int, bool>(rightInput, true));
								break;
							default:
								assert(0);
						}
		 			if (signalIsInCone[rightInput] == false) {
		 				curCone->numSignals++;
		 				signalIsInCone[rightInput] = true;
		 			}
		 		}
	 		}
	 	}
	 	//use this to create levelized nodes - this is very inefficient
	 	vector<vector<int> > nodesByLevel;
	 	for (int jLevel = 0; jLevel < circuit->numLevelNodes; jLevel++) {
	 		for (int kNode = 0; kNode < circuit->levelSizeNodes[jLevel]; kNode++) {
	 			if (nodeIsInCone[circuit->levelNodes[jLevel][kNode]] == true) {
	 				nodesByLevel.resize(jLevel);
	 				nodesByLevel[jLevel].push_back(circuit->levelNodes[jLevel][kNode]);
	 			}
	 		}
	 	}		
	 	
	 	//use levelized nodes in cone to create levelized signals:
	 	//this is actually pretty efficient
	 	vector<vector<int> > signalsByLevel;
	 	signalsByLevel.resize(nodesByLevel.size());
	 	vector<bool> signalLevelized(circuit->numSignals);
	 	for (unsigned int jLevel = 0; jLevel < nodesByLevel.size(); jLevel++) {
	 		for (unsigned int kNode = 0; kNode < nodesByLevel[jLevel].size(); jLevel++) {
	 			int leftInput = circuit->nodeList[nodesByLevel[jLevel][kNode]].leftInput;
	 			int rightInput = circuit->nodeList[nodesByLevel[jLevel][kNode]].rightInput;
	 			if (signalLevelized[leftInput] == false) {
	 				signalsByLevel[jLevel].push_back(leftInput);
	 				signalLevelized[leftInput] = true;
	 			}
	 			if (rightInput != -1) {
	 				if (signalLevelized[rightInput] == false) {
	 					signalsByLevel[jLevel].push_back(rightInput);
	 					signalLevelized[rightInput] = true;
	 				}
	 			}
	 		}
	 	}
	 	
	 	//use levelized nodes in cone to create driver and driven arrays
	 	vector<vector<int> > signalDriver(curCone->numSignals); //signalDriver[signalID][0] says who drives the signal
	 	vector<vector<int> > signalDrives(curCone->numSignals); //signalDrives[signalID][0:end] says who the signal drives
	 	for (unsigned int jLevel = 0; jLevel < nodesByLevel.size(); jLevel++) {
	 		for (unsigned int kNode = 0; kNode < nodesByLevel[jLevel].size(); kNode++) {
	 			int nodeID = nodesByLevel[jLevel][kNode];
	 			signalDriver[circuit->nodeList[nodeID].output].push_back(nodeID);
	 			//signalDriver[circuit->nodeList[nodeID].output][0] = nodeID;
	 			
	 			signalDrives[circuit->nodeList[nodeID].leftInput].push_back(nodeID);
	 			if (circuit->nodeList[nodeID].rightInput != -1) {
	 				signalDrives[circuit->nodeList[nodeID].rightInput].push_back(nodeID);
	 			}
	 		}
	 	}
	 	
	 	//now use nodesByLevel, signalsByLevel, signalDriver, and signalDrives to create
	 	//		levelNodes,   levelSignals,   driverBlocks, and drivenBlocks
	 	
	 	//levelized nodes
	 	curCone->numLevelNodes = nodesByLevel.size();
		curCone->levelSizeNodes = (int*) malloc(sizeof(int)*curCone->numLevelNodes);
		for (int i = 0; i < curCone->numLevelNodes; i++) {
	 		curCone->levelSizeNodes[i] = nodesByLevel[i].size();
	 	}
	 	curCone->levelNodes = (int**) malloc(sizeof(int*)*curCone->numLevelNodes);
	 	for (int i = 0; i < curCone->numLevelNodes; i++) {
	 		curCone->levelNodes[i] = (int*) malloc(sizeof(int)*curCone->levelSizeNodes[i]);
	 		for (int j = 0; j < curCone->levelSizeNodes[i]; j++) {
	 			curCone->levelNodes[i][j] = nodesByLevel[i][j];
	 		}
	 	}
	 	
	 	//levelized signals
	 	curCone->numLevelSignals = signalsByLevel.size();
	 	curCone->levelSizeSignals = (int*) malloc(sizeof(int)*curCone->numLevelSignals);
		for (int i = 0; i < curCone->numLevelSignals; i++) {
	 		curCone->levelSizeSignals[i] = signalsByLevel[i].size();
	 	}
	 	curCone->levelSignals = (int**) malloc(sizeof(int*)*curCone->numLevelSignals);
	 	for (int i = 0; i < curCone->numLevelSignals; i++) {
	 		curCone->levelSignals[i] = (int*) malloc(sizeof(int)*curCone->levelSizeSignals[i]);
	 		for (int j = 0; j < curCone->levelSizeSignals[i]; j++) {
	 			curCone->levelSignals[i][j] = signalsByLevel[i][j];
	 		}
	 	}
	 	
	 	//driver block (who drives signal) 
	 	curCone->numDriverBlocks = (int*) malloc(sizeof(int)*curCone->numSignals);
	 	for (int i = 0; i < curCone->numSignals; i++) {
	 		curCone->numDriverBlocks[i] = signalDriver[i].size();
	 	}
	 	curCone->driverBlocks = (int**) malloc(sizeof(int*) * curCone->numSignals);
	 	for (int i = 0; i < curCone->numSignals; i++) {
	 		//might malloc(0):
	 		curCone->driverBlocks[i] = (int*) malloc(sizeof(int)*curCone->numDriverBlocks[i]);
	 		for (int j = 0; j < curCone->numDriverBlocks[i]; j++) {
	 			curCone->driverBlocks[i][j] = signalDriver[i][j];
	 		}
	 	}
	 	
	 	//driven blocks (who signal drives)
	 	curCone->numDrivenBlocks = (int*) malloc(sizeof(int) * curCone->numSignals);
	 	for (int i = 0; i < curCone->numSignals; i++) {
	 		curCone->numDrivenBlocks[i] = signalDrives[i].size();
	 	}
	 	curCone->drivenBlocks = (int**) malloc(sizeof(int*) * curCone->numSignals);
	 	for (int i = 0; i < curCone->numSignals; i++) {
	 		curCone->drivenBlocks[i] = (int*) malloc(sizeof(int) * curCone->numDrivenBlocks[i]);
	 		for (int j = 0; j < curCone->numDrivenBlocks[i]; j++) {
	 			curCone->drivenBlocks[i][j] = signalDrives[i][j];
	 		}
	 	}
			
	 	//prepares fixedOnes, fixedZeros, PIs, PSs
	 	
	 	
	 	
	}	
	return;

}

int getSignalType(const graph* circuit, int signalID) {
	assert(signalID > 0);
	if (circuit->numDriverBlocks[signalID] == 1) { //driven by gate
		return NORMAL;
	} else if (circuit->numDriverBlocks[signalID] == 0) { //must be of level 0
		//go through PIs, PS, fixedZeros, fixedOnes. should be one of them
		for (int i = 0; i < circuit->numPIs; i++) {
			if (signalID == circuit->PIs[i]) {
				return PI;
			}
		}
		for (int i = 0; i < circuit->numFFs; i++) {
			if (signalID == circuit->PS[i]) {
				return PS;
			}
		}
		for (int i = 0; i < circuit->numFixedZeros; i++) {
			if (signalID == circuit->fixedZeros[i]) {
				return FIXED_ZERO;
			}
		}
		for (int i = 0; i < circuit->numFixedOnes; i++) {
			if (signalID == circuit->fixedOnes[i]) {
				return FIXED_ONE;
			}
		}
		assert(0); 
	} else {
		assert(0);
		return -1;
	}
}	
		
	
	
