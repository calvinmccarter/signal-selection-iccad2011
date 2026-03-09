#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <cutil.h>
#include "graph.h"
#include "selection_kernel.cu"


//#define THREAD_BLOCK_WIDTH 32

/*These functions are in processgraph.cpp*/

//functions to read/write circuit
extern void readCircuit(char *file, graph *circuit);
extern void writeCircuit(char *file, graph *circuit);

//function to levelize circuit graph
extern void levelizeCircuit(graph *circuit);
extern void writeLevelization(char *file, graph *circuit);

//functions to perform driver / driven by analysis
extern void assignDrivers(graph *circuit);
extern void writeDrivers(char *file, graph *circuit);
extern int maxFanoutCount(graph *circuit);

//initialize buffers needed to restore
extern void allocateForTracing(graph *circuit, int depth);

//simulation 
extern void simulateCircuitOnly(graph *circuit, int offset, int depth, int seed, int resetVal, int circuitCode);

//function to restore values in the method described by Ko et al. and measure result quality
extern void restoreValuesGivenAny(graph *circuit, int depth, int *listTraced, int numTraced, int useInputs, int circuitCode);
extern void getRestorationResults(graph *circuit, int width, int depth, double *SRR, double *WRR, int *NR, int *TS);


int main(int argc, char **argv)
{
	graph *circuit;
	circuit=(graph*)malloc(sizeof(graph));
		
	if (argc == 1) {
	printf("Error: no input file specified\n");
		exit(1);
	} else if (argc > 5) {
	printf("Error: too many arguments\n");
		exit(1);
	}
	readCircuit(argv[1],circuit);
	writeCircuit("graph.txt",circuit);
	levelizeCircuit(circuit);
	writeLevelization("levels.txt",circuit);
	assignDrivers(circuit);
	writeDrivers("drivers.txt",circuit);
	
	int depth=32;
	int width=32;
	int offset=0;
	int seed=100;
	FILE *fp;


	double SRR,WRR;
	int NR,SR;

	allocateForTracing(circuit, depth);


	int resetVal;
	int circuitCode;

	resetVal=0;
	circuitCode=38417;

	//low overhead version utilizing GPU
	
	int targetWidth=32;
	depth=BYTE*sizeof(block);

	simulateCircuitOnly(circuit,offset,depth,seed,resetVal,circuitCode);


	//all the relevant fields in the graph data structure are converted to variables / arrays to be used in the GPU
	int numSignals = circuit->numSignals;
	int numPIs = circuit->numPIs;

	int *d_PIs;
	CUDA_SAFE_CALL(cudaMalloc((void**)&d_PIs,(circuit->numPIs)*sizeof(int)));
	CUDA_SAFE_CALL( cudaMemcpy(d_PIs, circuit->PIs, (circuit->numPIs)*sizeof(int), cudaMemcpyHostToDevice) );

	int numPOs=circuit->numPOs;

	int *d_POs;
	CUDA_SAFE_CALL(cudaMalloc((void**)&d_POs,(circuit->numPOs)*sizeof(int)));
	CUDA_SAFE_CALL(cudaMemcpy(d_POs, circuit->POs, (circuit->numPOs)*sizeof(int), cudaMemcpyHostToDevice) );

	int numFixedZeros = circuit->numFixedZeros;

	int *d_fixedZeros;
	CUDA_SAFE_CALL(cudaMalloc((void**)&d_fixedZeros,(circuit->numFixedZeros)*sizeof(int)));
	CUDA_SAFE_CALL(cudaMemcpy(d_fixedZeros, circuit->fixedZeros, (circuit->numFixedZeros)*sizeof(int), cudaMemcpyHostToDevice) );

	int numFixedOnes = circuit->numFixedOnes;

	int *d_fixedOnes;
	CUDA_SAFE_CALL(cudaMalloc((void**)&d_fixedOnes,(circuit->numFixedOnes)*sizeof(int)));
	CUDA_SAFE_CALL(cudaMemcpy(d_fixedOnes, circuit->fixedOnes, (circuit->numFixedOnes)*sizeof(int), cudaMemcpyHostToDevice) );

	int numNodes = circuit->numNodes;


	//the host copy  of nodeList
	int *h_nodeList;
	h_nodeList=(int*)malloc(4*(circuit->numNodes)*sizeof(int));
	
	//leftInput;
	//rightInput;
	//output;
	//type;
	//4 fields = 4 ints not the most efficient way of doing it, should be bit-compacted

	for(int i=0;i<circuit->numNodes;i++)
	{
		h_nodeList[4*i+0]=circuit->nodeList[i].leftInput;
		h_nodeList[4*i+1]=circuit->nodeList[i].rightInput;
		h_nodeList[4*i+2]=circuit->nodeList[i].output;
		h_nodeList[4*i+3]=circuit->nodeList[i].type;
	}


	int *d_nodeList;
	CUDA_SAFE_CALL(cudaMalloc((void**)&d_nodeList,4*(circuit->numNodes)*sizeof(int)));
	CUDA_SAFE_CALL(cudaMemcpy(d_nodeList, h_nodeList, 4*(circuit->numNodes)*sizeof(int), cudaMemcpyHostToDevice) );
	

	int numFFs=circuit->numFFs;

	int *d_PS;
	CUDA_SAFE_CALL(cudaMalloc((void**)&d_PS,(circuit->numFFs)*sizeof(int)));
	CUDA_SAFE_CALL(cudaMemcpy(d_PS, circuit->PS, (circuit->numFFs)*sizeof(int), cudaMemcpyHostToDevice) );	

	int *d_NS;
	CUDA_SAFE_CALL(cudaMalloc((void**)&d_NS,(circuit->numFFs)*sizeof(int)));
	CUDA_SAFE_CALL(cudaMemcpy(d_NS, circuit->NS, (circuit->numFFs)*sizeof(int), cudaMemcpyHostToDevice) );

	int maxDrivenBlocks=maxFanoutCount(circuit);
	int maxDriverBlocks=1; 

	int *d_numDrivenBlocks;
	CUDA_SAFE_CALL(cudaMalloc((void**)&d_numDrivenBlocks,(circuit->numSignals)*sizeof(int)));
	CUDA_SAFE_CALL(cudaMemcpy(d_numDrivenBlocks, circuit->numDrivenBlocks, (circuit->numSignals)*sizeof(int), cudaMemcpyHostToDevice) );

	int *h_drivenBlocks;
	int *d_drivenBlocks;
	h_drivenBlocks=(int*)malloc(maxDrivenBlocks*(circuit->numSignals)*sizeof(int));
	for(int i=0;i<circuit->numSignals;i++)
	{
		for(int j=0;j<circuit->numDrivenBlocks[i];j++)
		{
			h_drivenBlocks[(i*maxDrivenBlocks)+j]=circuit->drivenBlocks[i][j];
		}
	}
	CUDA_SAFE_CALL(cudaMalloc((void**)&d_drivenBlocks,maxDrivenBlocks*(circuit->numSignals)*sizeof(int)));
	CUDA_SAFE_CALL(cudaMemcpy(d_drivenBlocks, h_drivenBlocks, maxDrivenBlocks*(circuit->numSignals)*sizeof(int), cudaMemcpyHostToDevice) );

	printf("%d\n",maxDrivenBlocks*(circuit->numSignals));

	int *d_numDriverBlocks;
	CUDA_SAFE_CALL(cudaMalloc((void**)&d_numDriverBlocks,(circuit->numSignals)*sizeof(int)));
	CUDA_SAFE_CALL(cudaMemcpy(d_numDriverBlocks, circuit->numDriverBlocks, (circuit->numSignals)*sizeof(int), cudaMemcpyHostToDevice) );	

	int *h_driverBlocks;
	int *d_driverBlocks;
	h_driverBlocks=(int*)malloc(maxDriverBlocks*(circuit->numSignals)*sizeof(int));
	for(int i=0;i<circuit->numSignals;i++)
	{
		for(int j=0;j<circuit->numDriverBlocks[i];j++)
		{
			h_driverBlocks[(i*maxDriverBlocks)+j]=circuit->driverBlocks[i][j];
		}
	}
	CUDA_SAFE_CALL(cudaMalloc((void**)&d_driverBlocks,maxDriverBlocks*(circuit->numSignals)*sizeof(int)));
	CUDA_SAFE_CALL(cudaMemcpy(d_driverBlocks, h_driverBlocks, maxDriverBlocks*(circuit->numSignals)*sizeof(int), cudaMemcpyHostToDevice) );


	printf("%d\n",maxDriverBlocks*(circuit->numSignals));
	//actual simulation data
	block *h_actualData;
	block *d_actualData;
	
	h_actualData=(block*)malloc((circuit->numSignals)*sizeof(block));
	for(int i=0;i<circuit->numSignals;i++)
	{
		
		h_actualData[i]=circuit->actualData[i][0];
		
	}
	CUDA_SAFE_CALL(cudaMalloc((void**)&d_actualData,(circuit->numSignals)*sizeof(block)));
	CUDA_SAFE_CALL(cudaMemcpy(d_actualData, h_actualData,(circuit->numSignals)*sizeof(block), cudaMemcpyHostToDevice) );

	//restored simulation data
	block *h_restoredDataUpper;
	block *d_restoredDataUpper;
	
	h_restoredDataUpper=(block*)malloc(numFFs*(circuit->numSignals)*sizeof(block));
	for(int i=0;i<numFFs*circuit->numSignals;i++)
	{
		
		h_restoredDataUpper[i]=(block)0xffffffff;
		
	}
	CUDA_SAFE_CALL(cudaMalloc((void**)&d_restoredDataUpper,numFFs*(circuit->numSignals)*sizeof(block)));
	CUDA_SAFE_CALL(cudaMemcpy(d_restoredDataUpper, h_restoredDataUpper,numFFs*(circuit->numSignals)*sizeof(block), cudaMemcpyHostToDevice) );


	block *h_restoredDataLower;
	block *d_restoredDataLower;
	
	h_restoredDataLower=(block*)malloc(numFFs*(circuit->numSignals)*sizeof(block));
	for(int i=0;i<numFFs*circuit->numSignals;i++)
	{
		
		h_restoredDataLower[i]=(block)0x00000000;
		
	}
	CUDA_SAFE_CALL(cudaMalloc((void**)&d_restoredDataLower,numFFs*(circuit->numSignals)*sizeof(block)));
	CUDA_SAFE_CALL(cudaMemcpy(d_restoredDataLower, h_restoredDataLower,numFFs*(circuit->numSignals)*sizeof(block), cudaMemcpyHostToDevice) );

	int *h_currentTraced;
	int *d_currentTraced;
	h_currentTraced=(int*)malloc(numFFs*numFFs*sizeof(int));
	CUDA_SAFE_CALL(cudaMalloc((void**)&d_currentTraced,numFFs*numFFs*sizeof(int)));
	
	//error tracking
	int *h_numErrors;
	int *d_numErrors;
	h_numErrors=(int*)malloc(numFFs*sizeof(int));
	for (unsigned int i=0; i<numFFs; i++) {
		h_numErrors[i] = 0;
	}
	CUDA_SAFE_CALL(cudaMalloc((void**)&d_numErrors, numFFs*sizeof(int)));
	CUDA_SAFE_CALL(cudaMemcpy(d_numErrors, h_numErrors, numFFs*sizeof(int), cudaMemcpyHostToDevice));

	//how much is restored after elimination of FF k
	int *d_restoredCount;  // this is the final output of the kernel call
	CUDA_SAFE_CALL(cudaMalloc((void**)&d_restoredCount,numFFs*sizeof(int)));
        int *h_restoredCount;
	h_restoredCount=(int*)malloc(numFFs*sizeof(int));
	
	//how much data was given
	int *d_givenCount;
	CUDA_SAFE_CALL(cudaMalloc((void**)&d_givenCount,numFFs*sizeof(int)));
        int *h_givenCount;
	h_givenCount=(int*)malloc(numFFs*sizeof(int));

	//which FF selection corresponds to this set
	int *h_selectedFF;
	h_selectedFF=(int*)malloc(numFFs*sizeof(int));


	//variables needed by selection algorithm
	int currentLen;
	int selectedFF;
	int total;
	int loss;
	int minLoss;

	total=(circuit->numFFs)*depth;


	int *excluded;
	excluded=(int*)malloc(numFFs*sizeof(int));
	for(int i=0;i<numFFs;i++)
	{
		excluded[i]=0;
	}


	// Changing L1 cache configuration to 48KB - L1 and 16KB - Shared Memory
        //cudaFuncSetCacheConfig(computeRestorationParallel, cudaFuncCachePreferL1);


	for(int i=numFFs;i>targetWidth;i--) // i is the current number of remaining FFs
        //for(int i=numFFs;i>numFFs-10;i--) // i is the current number of remaining FFs
	{
		currentLen=i-1;
		int index=0;
		for(int j=0;j<numFFs;j++) //i selections are possible
		{
			if(excluded[j]==0)
			{
				int pos=0;
				for(int k=0;k<numFFs;k++)
				{
					
						if(excluded[k]==0 && k!=j)
						{
							h_currentTraced[index*numFFs+pos]=circuit->PS[k];
							pos++;
						}
				}
				h_selectedFF[index]=j;
				index++;
			}
			h_restoredCount[j]=0;
		}

		//transfer the sets generated to GPU
		CUDA_SAFE_CALL(cudaMemcpy(d_currentTraced, h_currentTraced, numFFs*numFFs*sizeof(int), cudaMemcpyHostToDevice) );

		

		dim3 x(i,1); //i threadblocks should be launched 
		//dim3 x(1,1);
		dim3 y(THREAD_BLOCK_WIDTH, 1);

		//re-initialize all nets to Unknown(X), in serial it gets done whenever restoration routine is called
		for(int t=0;t<i*circuit->numSignals;t++)
		{
			
			h_restoredDataUpper[t]=(block)0xffffffff;
			
		}	
		CUDA_SAFE_CALL(cudaMemcpy(d_restoredDataUpper, h_restoredDataUpper,i*(circuit->numSignals)*sizeof(block), cudaMemcpyHostToDevice) );
	
		for(int t=0;t<i*circuit->numSignals;t++)
		{
			
			h_restoredDataLower[t]=(block)0x00000000;
			
		}
		CUDA_SAFE_CALL(cudaMemcpy(d_restoredDataLower, h_restoredDataLower,i*(circuit->numSignals)*sizeof(block), cudaMemcpyHostToDevice) );

	

		//call the kernel here
		computeRestorationParallel<<<x,y>>>(
			numSignals,
			numPIs,
			d_PIs,
			numPOs,
			d_POs,	
			numFixedZeros,
			d_fixedZeros,
			numFixedOnes,
			d_fixedOnes,
			numNodes,
			d_nodeList,
			numFFs,
			d_PS,
			d_NS,
			maxDrivenBlocks,
			maxDriverBlocks, 
			d_numDrivenBlocks,
			d_drivenBlocks,
			d_numDriverBlocks,
			d_driverBlocks,
			d_actualData,
			d_restoredDataUpper,
			d_restoredDataLower,
			d_currentTraced,
			currentLen,
			d_restoredCount,
			d_numErrors,
			d_givenCount
		);
		

		//printf("%s\n",cudaGetErrorString(cudaGetLastError()));

		//read back the restored count
		CUDA_SAFE_CALL(cudaMemcpy(h_restoredCount, d_restoredCount, numFFs*sizeof(int), cudaMemcpyDeviceToHost) );
		
		//read back numErrors
		CUDA_SAFE_CALL(cudaMemcpy(h_numErrors, d_numErrors, numFFs*sizeof(int), cudaMemcpyDeviceToHost) );
		/*for (unsigned int blkCount=0; blkCount<numFFs; blkCount++) {
			if (h_numErrors[blkCount] != 0) {
				//printf("%d errors in threadblock %d \n",h_numErrors[blkCount], blkCount);
			}
		}*/

		//read back the given count
		CUDA_SAFE_CALL(cudaMemcpy(h_givenCount, d_givenCount, numFFs*sizeof(int), cudaMemcpyDeviceToHost) );

		//only for output checking purpose 
		//recomputing the number of restored state values with serial code
		
		for(int j=0;j<i;j++)
		{
			double SRR,WRR;
			int restoredNet,restoredState;
			restoreValuesGivenAny(circuit,depth,h_currentTraced+(j*numFFs),currentLen,0,circuitCode);
			getRestorationResults(circuit, currentLen, depth, &SRR, &WRR, &restoredNet, &restoredState);
			if(restoredState!=h_restoredCount[j])
			//if (true)
			{
				printf("iter:%d, set: %d, given: %d, gpu restored state :%d, cpu restored state: %d\n",i,j, h_givenCount[j], h_restoredCount[j],restoredState);
				
			}
		}
		
		//printf("%s\n",cudaGetErrorString(cudaGetLastError()));

		minLoss = total;
		selectedFF=h_selectedFF[0];
		for(int j=0;j<i;j++)
		{
			
			loss=total-h_restoredCount[j];
			if(loss < minLoss)
			{
				selectedFF=h_selectedFF[j];
				minLoss=loss;
			}
		}
		excluded[selectedFF]=1;
		//printf("excluded: %d\n",selectedFF);
		//printf("excluded: %d, total: %d, total-minLoss: %d\n",selectedFF,total, total-minLoss);
	}
	fp=fopen("selected_by_gpu.txt","w");
	for(int k=0;k<numFFs;k++)
	{
		if(excluded[k]==0)
		{
			fprintf(fp,"%d, ",k);
		}
	}
	fclose(fp);

	exit(EXIT_SUCCESS);	
}
