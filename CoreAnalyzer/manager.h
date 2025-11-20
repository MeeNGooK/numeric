#ifndef _MANAGER_H_SHJ_
#define _MANAGER_H_SHJ_

#include "define.h"
#include "xs.h"

class Manager {
private:
	//------------------------------------------------------------------------------------------------
	// Geometry of Core
	//------------------------------------------------------------------------------------------------
	int dim; //dimension, 1-D, 2-D, or 3-D
	int nAsmX, nAsmY; //number of assemblies in each direction
	int nAsm; //total number of assemblies
	int* nAsmYX;
	int **LP; //loading pattern, [Y][X]

	//------------------------------------------------------------------------------------------------
	// Geometry of Assemblies
	//------------------------------------------------------------------------------------------------
	int nAsmType;
	int nZ;
	int** asmZ; //[nAsmType][nZ]

	real asmWidth;
	real* asmHeight;

	//------------------------------------------------------------------------------------------------
	// Cross Section
	//------------------------------------------------------------------------------------------------
	int nXS;
	CrossSection* XS;

	//------------------------------------------------------------------------------------------------
	// Calcultion options
	//------------------------------------------------------------------------------------------------
	real nodeSizeXY;
	int* BC;

public:
	//Constructor
	Manager(void);
	//Destructor
	~Manager(void);

public:
	//Read an input file
	void ReadInput(char* fileName);
	//Solve the 1-D source problem
	void SolveSourceProblemByFullMatrix(void);
	void SolveSourceProblemByIterativeMethod(void);

	//Solve the neutron diffusion problem
	void SolveDiffusionSourceProblem(void);
	void SolveEigenvalueProblem(void);
		void MakeMatricesOfLandF(int matDim, int size, int nDirXNodePerAsm, int nDirYNodePerAsm,
			                     real** matL, int** colLPos, real** matF, int** colFPos);

	void PrintFissionPower(ostream &out, int nDirXNodePerAsm, int nDirYNodePerAsm, real *sol);
};

#endif