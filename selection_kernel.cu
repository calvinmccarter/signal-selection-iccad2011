#pragma once

#include <stdio.h>
#include <stdlib.h>


#define THREAD_BLOCK_WIDTH 1
#define BLOCK_SIZE 32
#define Q_SIZE 2000
#define NUM_TYPES 8


enum {kASSIGN, kNOT, kAND, kNAND, kOR, kNOR, kXOR, kXNOR};



__global__ void computeRestorationParallel(
			int numSignals,
			int numPIs,
			int *d_PIs,
			int numPOs,
			int *d_POs,	
			int numFixedZeros,
			int *d_fixedZeros,
			int numFixedOnes,
			int *d_fixedOnes,
			int numNodes,
			int *d_nodeList,
			int numFFs,
			int *d_PS,
			int *d_NS,
			int maxDrivenBlocks,
			int maxDriverBlocks, 
			int *d_numDrivenBlocks,
			int *d_drivenBlocks,
			int *d_numDriverBlocks,
			int *d_driverBlocks,
			block *d_actualData,
			block *d_restoredDataUpper,
			block *d_restoredDataLower,
			int *d_currentTraced,
			int currentLen,
			int *d_restoredCount,
			int *d_numErrors,
			int *d_givenCount
		)
{
	
	int u=blockIdx.x;
	int v=threadIdx.x;
	int i,j;

	__shared__ int searchQ[Q_SIZE];
	__shared__ unsigned int headQ;
	__shared__ unsigned int fillCount;
	d_numErrors[u] = 0;
	
	int INVALID_SIG = numSignals + 1; //constant
	int maxActiveThreads, actionSignal; 
	
	block restoredAllTypesUpper[8];//we calc all these for left, right, and out separately
	block restoredAllTypesLower[8];//then we assign to 
	
	//these variables:
	__shared__ block leftUpper[THREAD_BLOCK_WIDTH];
	__shared__ block leftLower[THREAD_BLOCK_WIDTH];
	__shared__ block rightUpper[THREAD_BLOCK_WIDTH];
	__shared__ block rightLower[THREAD_BLOCK_WIDTH];
	__shared__ block outUpper[THREAD_BLOCK_WIDTH];
	__shared__ block outLower[THREAD_BLOCK_WIDTH];
	
	__shared__ int leftSigNum[THREAD_BLOCK_WIDTH];
	__shared__ int rightSigNum[THREAD_BLOCK_WIDTH];
	__shared__ int outSigNum[THREAD_BLOCK_WIDTH];


	
	int numDqd;

	int blockNum; 
	block a0,a1,b0,b1,z0,z1;
	block shiftedLower, shiftedUpper;
	block hasChanged;

	int blockOut, blockType, writtenLoc0, writtenLoc1;  // needed for backward propagation
	int readLocFF, writtenLocFF; //signal IDs, not ff IDs

	int outSigType, outSigLeft, outSigRight; // needed for backward propagation

	//for final counting purposes
	unsigned int sumKnown = 0;
	block restoredXNOR;
	unsigned int curBit;
	
	if(v==0) // in thread 0 only
	{
		headQ = 0;
		fillCount = 0;
		//feed in the traced values
		for(i=0;i<currentLen;i++)
		{				
			j=d_currentTraced[u*numFFs+i];//correct- j is a PS signal
			//d_restoredDataUpper[u*numFFs+j]=d_actualData[j];			//actualData is of size numSignals
			//d_restoredDataLower[u*numFFs+j]=d_actualData[j];			//don't need upper and lower bc they match
			d_restoredDataUpper[u*numSignals + j] = d_actualData[j]; //is this correct instead?????
			d_restoredDataLower[u*numSignals + j] = d_actualData[j];
			if (fillCount != Q_SIZE) {
				searchQ[(headQ+fillCount) % Q_SIZE] = j;
				fillCount++;
			}	
		}

		//feed in the fixed zeros kAND ones
		for(i=0;i<numFixedZeros;i++)
		{

			j=d_fixedZeros[i];
			//d_restoredDataUpper[u*numFFs+j]=(block)0;
			//d_restoredDataLower[u*numFFs+j]=(block)0;
			d_restoredDataUpper[u*numSignals + j] = (block)0; //is this correct instead?????
			d_restoredDataLower[u*numSignals + j] = (block)0;
			if (fillCount != Q_SIZE) {
				searchQ[(headQ+fillCount) % Q_SIZE] = j;
				fillCount++;
			}
		}
		for(i=0;i<numFixedOnes;i++)
		{

			j=d_fixedOnes[i];
			//d_restoredDataUpper[u*numFFs+j]=(block)0xffffffff;
			//d_restoredDataLower[u*numFFs+j]=(block)0xffffffff;
			d_restoredDataUpper[u*numSignals + j] = (block)0xffffffff; //is this correct instead?????
			d_restoredDataLower[u*numSignals + j] = (block)0xffffffff;
			if (fillCount != Q_SIZE) {
				searchQ[(headQ+fillCount) % Q_SIZE] = j;
				fillCount++;
			}
		}
		
		
	}
	__syncthreads();
	
	if(v==0)
	{
		for (int i=0; i<numFFs; i++) {
			restoredXNOR = ~(d_restoredDataUpper[u*numSignals + d_PS[i]] ^ d_restoredDataLower[u*numSignals + d_PS[i]]);
			for (int j=0; j<BLOCK_SIZE; j++) {
				curBit = (unsigned int)((restoredXNOR>>j)&((block)0x1));
				sumKnown += curBit;
			}
		}
		d_givenCount[u] = (int)sumKnown;
	}		
	
	__syncthreads();

	
	while (fillCount != 0) {

		maxActiveThreads = fillCount; 
		if (v < maxActiveThreads) { //pop item v
			actionSignal = searchQ[(headQ + v) % Q_SIZE];
		}
		__syncthreads();//other threads must be done popping when we change headQ

		if (v == 0) { //recalculate head and tail of Q
			if(fillCount>=THREAD_BLOCK_WIDTH)
			{
				numDqd=THREAD_BLOCK_WIDTH;
			}
			else
			{
				numDqd=fillCount;
			}
			//headQ = (headQ + v) % Q_SIZE;
			//fillCount = fillCount - v;  // I do not understand this line
			headQ = (headQ + numDqd) % Q_SIZE;
			fillCount = fillCount - numDqd;
		}	
		__syncthreads();

		// ****************************************BACKWARD PROPAGATE**********************************
		
		leftSigNum[v] = INVALID_SIG;
		rightSigNum[v] = INVALID_SIG;
		
		if (d_numDriverBlocks[actionSignal] > 0) {	//only bwd
			blockNum = d_driverBlocks[maxDriverBlocks * actionSignal];
			if (blockNum >= 0) { //gate
				leftSigNum[v] = d_nodeList[blockNum*4 + 0];	//like writtenLoc0			
				writtenLoc0 = leftSigNum[v];
				rightSigNum[v] = d_nodeList[blockNum*4 + 1];
				writtenLoc1 = INVALID_SIG;
				blockOut = d_nodeList[blockNum*4 + 2];
				blockType = d_nodeList[blockNum*4 + 3];
				a0 = d_restoredDataLower[u*numSignals + writtenLoc0];
				a1 = d_restoredDataUpper[u*numSignals + writtenLoc0];
				b0 = 0;
				b1 = 0;
				if (rightSigNum[v] >= 0) {
					writtenLoc1 = rightSigNum[v];
					b0 = d_restoredDataLower[u*numSignals + writtenLoc1];
					b1 = d_restoredDataUpper[u*numSignals + writtenLoc1];
					//rightSigNum[v] = d_nodeList[blockNum*4 + 1]; //like writtenLoc1					
				}
				else
				{
					rightSigNum[v] = INVALID_SIG;
				}
				z0 = d_restoredDataLower[u*numSignals + blockOut];
				z1 = d_restoredDataUpper[u*numSignals + blockOut];
				
				//for left:
				restoredAllTypesLower[kASSIGN]=(~(a0^a1) & a0) | ((a0^a1) & z0);
				restoredAllTypesUpper[kASSIGN]=(~(a0^a1) & a1) | ((a0^a1) & z1);
				restoredAllTypesLower[kNOT]=(~(a0^a1) & a0) | ((a0^a1) & ~z0);
				restoredAllTypesUpper[kNOT]=(~(a0^a1) & a1) | ((a0^a1) & ~z1);
				restoredAllTypesLower[kAND]=(~(a0^a1) & a0) | ((a0^a1) & (z0 & z1));
				restoredAllTypesUpper[kAND]=(~(a0^a1) & a1) | ((a0^a1) & (~b0 | ~b1 | z0 | z1));
				restoredAllTypesLower[kNAND]=(~(a0^a1) & a0) | ((a0^a1) & ~(z0 | z1));
				restoredAllTypesUpper[kNAND]=(~(a0^a1) & a1) | ((a0^a1) & ~(z0 & z1 & b0 & b1));
				restoredAllTypesLower[kOR]=(~(a0^a1) & a0) | ((a0^a1) & (z0 & z1 & ~b0 & ~b1)); 
				restoredAllTypesUpper[kOR]=(~(a0^a1) & a1) | ((a0^a1) & (z0 | z1));
				
				restoredAllTypesLower[kNOR]=(~(a0^a1) & a0) | ((a0^a1) & ~(z0 | z1 | b0 | b1));
				restoredAllTypesUpper[kNOR]=(~(a0^a1) & a1) | ((a0^a1) & ~(z0 & z1));
				restoredAllTypesLower[kXOR]=(~(a0^a1) & a0) | ((a0^a1) & ((~b0 & z0) | (b1 & ~z0)));
				restoredAllTypesUpper[kXOR]=(~(a0^a1) & a1) | ((a0^a1) & ((b0 & ~b1) | (~b1 & z1) | (b0 & ~z1)));
				restoredAllTypesLower[kXNOR]=(~(a0^a1) & a0) | ((a0^a1) & ((~(b0 |z0)) | (b1 & z0)));
				restoredAllTypesUpper[kXNOR]=(~(a0^a1) & a1) | ((a0^a1) & ((b0 & z1)  | ~(b1 | z1)));
				
				leftLower[v] = restoredAllTypesLower[blockType];
				leftUpper[v] = restoredAllTypesUpper[blockType];
				//leftLower[v] = (block)(0x0);
				//leftUpper[v] = (block)(0x0);
				
				//for right:
				//restoredAllTypesLower[kASSIGN]=d_restoredDataLower[writtenLoc1];	//no change-but shouldn't use anyways!
				//restoredAllTypesUpper[kASSIGN]=d_restoredDataUpper[writtenLoc1];	//no change
				//restoredAllTypesLower[kNOT]=d_restoredDataLower[writtenLoc1];			//no change
				//restoredAllTypesUpper[kNOT]=d_restoredDataUpper[writtenLoc1];			//no change
				restoredAllTypesLower[kAND]=(~(b0^b1) & b0) | ((b0^b1) & (z0 & z1));
				restoredAllTypesUpper[kAND]=(~(b0^b1) & b1) | ((b0^b1) & (~a0 | ~a1 | z0 | z1));
				restoredAllTypesLower[kNAND]=(~(b0^b1) & b0) | ((b0^b1) & ~(z0 | z1));
				restoredAllTypesUpper[kNAND]=(~(b0^b1) & b1) | ((b0^b1) & ~(z0 & z1 & a0 & a1));
				restoredAllTypesLower[kOR]=(~(b0^b1) & b0) | ((b0^b1) & (z0 & z1 & ~a0 & ~a1));
				restoredAllTypesUpper[kOR]=(~(b0^b1) & b1) | ((b0^b1) & (z0 | z1));
				restoredAllTypesLower[kNOR]=(~(b0^b1) & b0) | ((b0^b1) & ~(z0 | z1 | a0 | a1));
				restoredAllTypesUpper[kNOR]=(~(b0^b1) & b1) | ((b0^b1) & ~(z0 & z1));	
				restoredAllTypesLower[kXOR]=(~(b0^b1) & b0) | ((b0^b1) & ((~a0 & z0) | (a1 & ~z0)));
				restoredAllTypesUpper[kXOR]=(~(b0^b1) & b1) | ((b0^b1) & ((a0 & ~a1) | (~a1 & z1) | (a0 & ~z1)));
				restoredAllTypesLower[kXNOR]=(~(b0^b1) & b0) | ((b0^b1) & ((~(a0 |z0)) | (a1 & z0))); 
				restoredAllTypesUpper[kXNOR]=(~(b0^b1) & b1) | ((b0^b1) & ((a0 & z1)  | ~(a1 | z1)));
				
				rightLower[v] = restoredAllTypesLower[blockType];
				rightUpper[v] = restoredAllTypesUpper[blockType];
				//rightLower[v] = (block)(0x0);
				//rightUpper[v] = (block)(0x0);
				
			}	else if (blockNum < 0) { //ff			
				readLocFF = d_PS[-1*blockNum - 1];
				writtenLocFF = d_NS[-1*blockNum - 1];
				leftSigNum[v] = writtenLocFF;
				rightSigNum[v] = INVALID_SIG;
				z0=d_restoredDataLower[u*numSignals + writtenLocFF];
				z1=d_restoredDataUpper[u*numSignals + writtenLocFF];
				a0=z0;
				a1=z1;
				shiftedLower = d_restoredDataLower[u*numSignals + readLocFF]>>1;
				shiftedUpper = d_restoredDataUpper[u*numSignals + readLocFF]>>1;
				//leftLower[v]=(~(z0^z1) & z0) | ((z0^z1) & (shiftedLower | (z0 & ((block)0x1 << (BLOCK_SIZE-1))))); 
				//leftUpper[v]=(~(z0^z1) & z0) | ((z0^z1) & (shiftedUpper | (z1 & ((block)0x1 << (BLOCK_SIZE-1)))));
				leftLower[v]=(~(z0^z1) & z0) | ((z0^z1) & (shiftedLower | (z0 & ((block)0x1 << (BLOCK_SIZE-1))))); 
				leftUpper[v]=(~(z0^z1) & z0) | ((z0^z1) & (shiftedUpper | (z1 & ((block)0x1 << (BLOCK_SIZE-1))))); 
				//leftLower[v] = (block)(0x0);
				//leftUpper[v] = (block)(0x0);
			}
		
			hasChanged = ~(leftLower[v] ^ leftUpper[v]) & (a0 ^ a1); //are z0 and z1 the same for gate and FF?	
			if (hasChanged == (block)0x0) {
				leftSigNum[v] = INVALID_SIG;
			}
			hasChanged = ~(rightLower[v] ^ rightUpper[v]) & (b0 ^ b1);		
			if (hasChanged == (block)0x0) {
				rightSigNum[v] = INVALID_SIG;
			}
		}
		__syncthreads();//other threads must be done before we enqueue
		
		if (v==0) {
			//for (int i=0; i<maxActiveThreads; i++) {
			for (int i=0; i<numDqd; i++) {
				if (leftSigNum[i] != INVALID_SIG) {
					searchQ[(headQ+fillCount) % Q_SIZE] = leftSigNum[i];
					fillCount++;
					
					d_restoredDataUpper[u*numSignals+leftSigNum[i]] = leftUpper[i];
					d_restoredDataLower[u*numSignals+leftSigNum[i]] = leftLower[i];
					for (int j=0; j<BLOCK_SIZE; j++) {
						block a = (d_actualData[leftSigNum[i]]>>j)&(block)(0x1);
						block ru = (leftUpper[i]>>j)&(block)(0x1);
						block rl = (leftLower[i]>>j)&(block)(0x1);
						block rs = ru^rl;
						if ((rs == 0) && (ru&rl != a)) {
							d_numErrors[u] = d_numErrors[u] + 1;
						}
					}
				}
				if (rightSigNum[i] != INVALID_SIG) {
					searchQ[(headQ+fillCount) % Q_SIZE] = rightSigNum[i];
					fillCount++;
					
					d_restoredDataUpper[u*numSignals+rightSigNum[i]] = rightUpper[i];
					d_restoredDataLower[u*numSignals+rightSigNum[i]] = rightLower[i];
					for (int j=0; j<BLOCK_SIZE; j++) {
						block a = (d_actualData[rightSigNum[i]]>>j)&(block)(0x1);
						block ru = (rightUpper[i]>>j)&(block)(0x1);
						block rl = (rightLower[i]>>j)&(block)(0x1);
						block rs = ru^rl;
						if ((rs == 0) && (ru&rl != a)) {
							d_numErrors[u] = d_numErrors[u] + 1;
						}
					}
				}
			}
			
		}
		
		__syncthreads();
		// ****************************************FORWARD PROPAGATE**********************************
		
		outSigNum[v] = INVALID_SIG; 
		for (int i = 0; i < maxDrivenBlocks; i++) { 
			outSigNum[v] = INVALID_SIG; 
			if (i < d_numDrivenBlocks[actionSignal]) {
				blockNum = d_drivenBlocks[maxDrivenBlocks * actionSignal + i];
				
				if (blockNum >= 0) { //gate
					outSigNum[v] = d_nodeList[blockNum*4 + 2];//Out		(like writtenLoc)
					outSigLeft = d_nodeList[blockNum*4 + 0];//L
					outSigRight = d_nodeList[blockNum*4 + 1];//R
					outSigType = d_nodeList[blockNum*4 + 3];//Type
					
					
					a0=d_restoredDataLower[u*numSignals + outSigLeft];
					a1=d_restoredDataUpper[u*numSignals + outSigLeft];
					b0 = 0;
					b1 = 0;
					if (outSigRight >= 0) {
						b0=d_restoredDataLower[u*numSignals + outSigRight];
						b1=d_restoredDataUpper[u*numSignals + outSigRight];
					}
					z0=d_restoredDataLower[u*numSignals + outSigNum[v]];
					z1=d_restoredDataUpper[u*numSignals + outSigNum[v]]; 
					
					restoredAllTypesLower[kASSIGN]=(~(z0^z1) & z0) | ((z0^z1) & a0);
					restoredAllTypesUpper[kASSIGN]=(~(z0^z1) & z1) | ((z0^z1) & a1);
					restoredAllTypesLower[kNOT]=(~(z0^z1) & z0) | ((z0^z1) & ~a0);
					restoredAllTypesUpper[kNOT]=(~(z0^z1) & z1) | ((z0^z1) & ~a1);
					restoredAllTypesLower[kAND]=(~(z0^z1) & z0) | ((z0^z1) & (a0 & a1 & b0 & b1));
					restoredAllTypesUpper[kAND]=(~(z0^z1) & z1) | ((z0^z1) & ((a0 | a1) & (b0 | b1)));
					restoredAllTypesLower[kNAND]=(~(z0^z1) & z0) | ((z0^z1) & ~((a0 | a1) & (b0 | b1)));
					restoredAllTypesUpper[kNAND]=(~(z0^z1) & z1) | ((z0^z1) & ~(a0 & a1 & b0 & b1));
					restoredAllTypesLower[kOR]=(~(z0^z1) & z0) | ((z0^z1) & ((a0 & a1) | (b0 & b1))); 
					restoredAllTypesUpper[kOR]=(~(z0^z1) & z1) | ((z0^z1) & (a0 | a1 | b0 | b1));
					restoredAllTypesLower[kNOR]=(~(z0^z1) & z0) | ((z0^z1) & ~(a0 | a1 | b0 | b1));
					restoredAllTypesUpper[kNOR]=(~(z0^z1) & z1) | ((z0^z1) & ~( (a0 & a1) | (b0 & b1) ));
					restoredAllTypesLower[kXOR]=(~(z0^z1) & z0) | ((z0^z1) & ( (~a0 & b0) | (a1 & ~b0) ));
					restoredAllTypesUpper[kXOR]=(~(z0^z1) & z1) | ((z0^z1) & ((a0 & ~a1) | (~a1 & b1) | (a0 & ~b1)));
					restoredAllTypesLower[kXNOR]=(~(z0^z1) & z0) | ((z0^z1) & ((~a0 & ~b0) | (a1 & b0)));
					restoredAllTypesUpper[kXNOR]=(~(z0^z1) & z1) | ((z0^z1) & ((a0 & b1) | (~a1 & ~b1)));
					outLower[v] = restoredAllTypesLower[outSigType];
					outUpper[v] = restoredAllTypesUpper[outSigType];
					//outLower[v] = (block)(0x1);
					//outUpper[v] = (block)(0x1);
				
				}	else if (blockNum < 0) { //ff
					//int readLocFF, writtenLocFF;
					readLocFF = d_NS[-1*blockNum - 1];
					writtenLocFF = d_PS[-1*blockNum - 1];
					outSigNum[v] = writtenLocFF;
					z0=d_restoredDataLower[u*numSignals + writtenLocFF];
					z1=d_restoredDataUpper[u*numSignals + writtenLocFF];
					shiftedLower = d_restoredDataLower[u*numSignals + readLocFF]<<1;
					shiftedUpper = d_restoredDataUpper[u*numSignals + readLocFF]<<1;
					outLower[v]=(~(z0^z1) & z0) | ((z0^z1) & (shiftedLower | (z0 & (block)0x1)));
					outUpper[v]=(~(z0^z1) & z0) | ((z0^z1) & (shiftedUpper | (z1 & (block)0x1)));
					//outLower[v] = (block)(0x1);
					//outUpper[v] = (block)(0x1);
					
				}
				hasChanged = ~(outLower[v] ^ outUpper[v]) & (z0 ^ z1);		
				//block error = (outUpper[v] & outLower[v] & ~z0 & ~z1) | (~outUpper[v] & ~outLower[v] & z0 & z1);
				if (hasChanged == (block)0x0) {
					outSigNum[v] = INVALID_SIG;
				}	
			}
			
			__syncthreads();
			if (v==0) {
				//for (int i=0; i<maxActiveThreads; i++) {
				for (int i=0; i<numDqd; i++) {
					if (outSigNum[i] != INVALID_SIG) { 
						searchQ[(headQ+fillCount) % Q_SIZE] = outSigNum[i];
						fillCount++;
				
						d_restoredDataUpper[u*numSignals+outSigNum[i]] = outUpper[i];
						d_restoredDataLower[u*numSignals+outSigNum[i]] = outLower[i]; 
						
						for (int j=0; j<BLOCK_SIZE; j++) {
							block a = (d_actualData[outSigNum[i]]>>j)&(block)(0x1);
							block ru = (outUpper[i]>>j)&(block)(0x1);
							block rl = (outLower[i]>>j)&(block)(0x1);
							block rs = ru^rl;
							if ((rs == 0) && (ru&rl != a)) {
								d_numErrors[u] = d_numErrors[u] + 1;
							}
						}
					}
				}
			}
			
			__syncthreads();
		}
					
		__syncthreads();//must be done enqueuing before popping on next iter
		//make sure fillCount <= Q_SIZE???
		
		
	}	
	
	__syncthreads();
	//after restoration is over we have to compute how many non-X's are there in restored data
	//subtract the number of non-X's fed in to the restored data
	//d_restoredCount[u]=that number
	
	//todo: make this parallel
	sumKnown = 0;
	if(v==0)
	{
		for (int i=0; i<numFFs; i++) {
			restoredXNOR = ~(d_restoredDataUpper[u*numSignals + d_PS[i]] ^ d_restoredDataLower[u*numSignals + d_PS[i]]);
			for (int j=0; j<BLOCK_SIZE; j++) {
				curBit = (unsigned int)((restoredXNOR>>j)&((block)0x1));
				sumKnown += curBit;
			}
		}
		d_restoredCount[u] = (int)sumKnown;
	}		
	
	
}
