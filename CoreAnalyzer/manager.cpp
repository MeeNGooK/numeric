#include "define.h"
#include "manager.h"
#include "linsol.h"

//Constructor
Manager::Manager(void)
{
	dim = 1;
	nAsmY = 0; nAsmX = 0;
	nAsm = 0;
	nAsmYX = NULL;
	LP = NULL;

	nZ = 1;
	nAsmType = 0;
	asmZ = NULL;

	asmWidth = 1.;
	asmHeight = NULL;

	nXS = 0;
	XS = NULL;

	nodeSizeXY = 1.;
	BC = NULL;
}

//Destructor
Manager::~Manager(void)
{
	int i;

	if (nAsmYX) {
		delete[] nAsmYX;
	}
	if (LP) {
		for (i = 0; i < nAsmY; i++) delete[] LP[i];
		delete[] LP;
	}

	if (asmZ) {
		for (i = 0; i < nAsmType; i++) delete[] asmZ[i];
		delete[] asmZ;
	}
	delete[] asmHeight;

	if (XS) delete[] XS;

	if (BC) delete[] BC;
}

//Read an input file
void Manager::ReadInput(char *fileName)
{
	int i, j;
	int idx;
	int cnt;
	ifstream inFp;
	char card[256];

	inFp.open(fileName);
	if (inFp.peek() == EOF) {
		cout << "bad file!" << endl;
		exit(0);
	}

	do {
		inFp >> card;

		if (!strcmp(card, "DIM")) inFp >> dim;
		else if (!strcmp(card, "LP")) {
			inFp >> nAsmY >> nAsmX;
			nAsmYX = new int[nAsmY];
			LP = new int* [nAsmY];
			for (i = 0; i < nAsmY; i++) LP[i] = new int[nAsmX];
			for (i = 0; i < nAsmY; i++) {
				cnt = 0;
				for (j = 0; j < nAsmX; j++) {
					inFp >> LP[i][j];
					if (LP[i][j] >= 0) {
						nAsm++;
						cnt++;
					}
				}
				nAsmYX[i] = cnt;
			}
		}
		else if (!strcmp(card, "ASMBLY")) {
			inFp >> nAsmType;
			inFp >> asmWidth;
			inFp >> nZ;
			asmHeight = new real[nZ];
			for (i = 0; i < nZ; i++) inFp >> asmHeight[i];

			asmZ = new int* [nAsmType];
			for (i = 0; i < nAsmType; i++) asmZ[i] = new int[nZ];
			for (i = 0; i < nAsmType; i++) {
				inFp >> idx;
				if (idx != i) {
					cout << "Expected assembly type is " << i << ", but " << idx << " is written" << endl;
					exit(0);
				}
				for (j = 0; j < nZ; j++) inFp >> asmZ[i][j];
			}
		}
		else if (!strcmp(card, "XS")) {
			inFp >> nXS;
			XS = new CrossSection[nXS];
			for (i = 0; i < nXS; i++) {
				inFp >> idx;
				if (idx != i) {
					cout << "Expected xs type is " << i << ", but " << idx << " is written" << endl;
					exit(0);
				}
				XS[i].ReadCrossSections(inFp);
			}
		}
		else if (!strcmp(card, "OPT")) {
			inFp >> nodeSizeXY;
		}
		else if (!strcmp(card, "BC")) {
			BC = new int[dim*2];
			for (i = 0; i < dim; i++) inFp >> BC[i*2]>>BC[i*2+1];
		}
	} while (inFp.peek() != EOF);
}

//Solve the source problem
void Manager::SolveSourceProblemByFullMatrix(void)
{
	int i, j;
	int iZ, iAsm, jAsm;
	int matDim;
	int rowIdx = 0;
	int nDirXNodePerAsm = (int)(asmWidth / nodeSizeXY);
	int nDirYNodePerAsm;
	real** matA = NULL;
	real* vecSrc = NULL;
	real* vecSol = NULL;

	ofstream outFp("output.txt");

	CrossSection* pXS;

	if (asmWidth > nDirXNodePerAsm * nodeSizeXY) {
		cout << "Assembly width should be divided by a node size by integer" << endl;
		exit(0);
	}
	if (dim == 1) nDirYNodePerAsm = 1;
	else          nDirYNodePerAsm = nDirXNodePerAsm;
	matDim = nDirXNodePerAsm * nDirYNodePerAsm;
	matDim = matDim * nAsm * nZ * NGRP;

	//Allocate memories for Matrix & Vector
	matA = new real * [matDim];
	for (i = 0; i < matDim; i++) {
		matA[i] = new real[matDim];
		memset(matA[i], 0, sizeof(real) * matDim);
	}
	vecSrc = new real[matDim];
	memset(vecSrc, 0, sizeof(real) * matDim);
	vecSol = new real[matDim];
	memset(vecSol, 0, sizeof(real) * matDim);

	//Set Matrix & Vector ignoring the energy group
	for (iZ = 0; iZ < nZ; iZ++) {
		for (iAsm = 0; iAsm < nAsmY; iAsm++) {
			for (i = iAsm * nDirYNodePerAsm; i < (iAsm + 1) * nDirYNodePerAsm; i++) {
				for (jAsm = 0; jAsm < nAsmX; jAsm++) {
					pXS = &XS[asmZ[LP[iAsm][jAsm]][iZ]];
					for (j = jAsm * nDirXNodePerAsm; j < (jAsm + 1) * nDirXNodePerAsm; j++) {
						if (j == 0) { //left
							matA[rowIdx][rowIdx] = 1. / nodeSizeXY / nodeSizeXY + pXS->SigAbs[0];
							matA[rowIdx][rowIdx + 1] = -1. / nodeSizeXY / nodeSizeXY;
						}
						else if (j == nAsmX * nDirXNodePerAsm - 1) { //right
							matA[rowIdx][rowIdx - 1] = -1. / nodeSizeXY / nodeSizeXY;
							matA[rowIdx][rowIdx] = 3. / nodeSizeXY / nodeSizeXY + pXS->SigAbs[0];
						}
						else {
							matA[rowIdx][rowIdx - 1] = -1. / nodeSizeXY / nodeSizeXY;
							matA[rowIdx][rowIdx] = 2. / nodeSizeXY / nodeSizeXY + pXS->SigAbs[0];
							matA[rowIdx][rowIdx + 1] = -1. / nodeSizeXY / nodeSizeXY;
						}

						vecSrc[rowIdx] = 1.;

						rowIdx++;
					}
				}
			}
		}
	}

	//Check the matrix
	LinearSolver::PrintMatrix(outFp, matDim, matA);

	//Solver the matrix problem
	//LinearSolver::GaussElimination_FullMatrix(matDim, matA, vecSrc, vecSol);

	//LinearSolver::PrintVector(outFp, matDim, vecSol);

	//Erase memories
	for (i = 0; i < matDim; i++) {
		delete[] matA[i];
	}
	delete[] matA;
	delete[] vecSrc;
	delete[] vecSol;

	outFp.close();
}

// 1-D Diffusion Problem
void Manager::SolveSourceProblemByIterativeMethod(void)
{
	int i, j;
	int iZ, iAsm, jAsm;
	int matDim;
	int size;
	int rowIdx = 0;
	int nDirXNodePerAsm = (int)(asmWidth / nodeSizeXY);
	int nDirYNodePerAsm;
	real** matA = NULL;
	int** colPos = NULL;
	real* vecSrc = NULL;
	real* vecSol = NULL;

	ofstream outFp("output.txt");

	CrossSection* pXS;

	if (asmWidth > nDirXNodePerAsm * nodeSizeXY) {
		cout << "Assembly width should be divided by a node size by integer" << endl;
		exit(0);
	}
	if (dim == 1) nDirYNodePerAsm = 1;
	else          nDirYNodePerAsm = nDirXNodePerAsm;
	matDim = nDirXNodePerAsm * nDirYNodePerAsm;
	matDim = matDim * nAsm * nZ * NGRP;

	//Allocate memories for Matrix & Vector
	if (dim == 1) size = 3;
	else if (dim == 2) size = 5;
	else if (dim == 3) size = 7;

	matA = new real * [matDim];
	colPos = new int * [matDim];
	for (i = 0; i < matDim; i++) {
		matA[i] = new real[size];
		memset(matA[i], 0, sizeof(real) * size);

		colPos[i] = new int[size];
		for (j = 0; j < size; j++) colPos[i][j] = -1;
	}
	vecSrc = new real[matDim];
	memset(vecSrc, 0, sizeof(real) * matDim);
	vecSol = new real[matDim];
	memset(vecSol, 0, sizeof(real) * matDim);

	//Set Matrix & Vector ignoring the energy group
	for (iZ = 0; iZ < nZ; iZ++) {
		for (iAsm = 0; iAsm < nAsmY; iAsm++) {
			for (i = iAsm * nDirYNodePerAsm; i < (iAsm + 1) * nDirYNodePerAsm; i++) {
				for (jAsm = 0; jAsm < nAsmX; jAsm++) {
					pXS = &XS[asmZ[LP[iAsm][jAsm]][iZ]];
					for (j = jAsm * nDirXNodePerAsm; j < (jAsm + 1) * nDirXNodePerAsm; j++) {
						if (j == 0) { //left
							matA[rowIdx][0] = 1. / nodeSizeXY / nodeSizeXY + pXS->SigAbs[0];
							colPos[rowIdx][0] = rowIdx;
							matA[rowIdx][1] = -1. / nodeSizeXY / nodeSizeXY;
							colPos[rowIdx][1] = rowIdx + 1;
						}
						else if (j == nAsmX * nDirXNodePerAsm - 1) { //right
							matA[rowIdx][0] = 3. / nodeSizeXY / nodeSizeXY + pXS->SigAbs[0];
							colPos[rowIdx][0] = rowIdx;
							matA[rowIdx][1] = -1. / nodeSizeXY / nodeSizeXY;
							colPos[rowIdx][1] = rowIdx - 1;
						}
						else {
							matA[rowIdx][0] = 2. / nodeSizeXY / nodeSizeXY + pXS->SigAbs[0];
							colPos[rowIdx][0] = rowIdx;
							matA[rowIdx][1] = -1. / nodeSizeXY / nodeSizeXY;
							colPos[rowIdx][1] = rowIdx-1;
							matA[rowIdx][2] = -1. / nodeSizeXY / nodeSizeXY;
							colPos[rowIdx][2] = rowIdx + 1;
						}

						vecSrc[rowIdx] = 1.;

						rowIdx++;
					}
				}
			}
		}
	}

	//Check the matrix
	//LinearSolver::PrintMatrix(outFp, matDim, matA);

	//Solver the matrix problem
	LinearSolver::JacobiMethod(matDim, matA, size, colPos, vecSrc, vecSol);

	LinearSolver::PrintVector(outFp, matDim, vecSol);

	//Erase memories
	for (i = 0; i < matDim; i++) {
		delete[] matA[i];
		delete[] colPos[i];
	}
	delete[] matA;
	delete[] colPos;
	delete[] vecSrc;
	delete[] vecSol;

	outFp.close();
}

void Manager::SolveDiffusionSourceProblem(void)
{
	int i, j;

	int matDim;
	int size;
	int nDirXNodePerAsm = (int)(asmWidth / nodeSizeXY);
	int nDirYNodePerAsm;
	real** matL = NULL;
	int** colLPos = NULL;
	real** matF = NULL;
	int** colFPos = NULL;
	real* vecSrc = NULL;
	real* vecSol = NULL;

	ofstream outFp("output.txt");

	if (asmWidth > nDirXNodePerAsm * nodeSizeXY) {
		cout << "Assembly width should be divided by a node size by integer" << endl;
		exit(0);
	}
	if (dim == 1) nDirYNodePerAsm = 1;
	else          nDirYNodePerAsm = nDirXNodePerAsm;
	matDim = nDirXNodePerAsm * nDirYNodePerAsm;
	matDim = matDim * nAsm * nZ * NGRP;

	//Allocate memories for Matrix & Vector
	if (dim == 1) size = 3 + 1;
	else if (dim == 2) size = 5 + 1;
	else if (dim == 3) size = 7 + 1;

	matL = new real * [matDim];
	matF = new real * [matDim];
	colLPos = new int* [matDim];
	colFPos = new int* [matDim];
	for (i = 0; i < matDim; i++) {
		matL[i] = new real[size];
		memset(matL[i], 0, sizeof(real) * size);

		colLPos[i] = new int[size];
		for (j = 0; j < size; j++) colLPos[i][j] = -1;

		matF[i] = new real[NGRP];
		memset(matF[i], 0, sizeof(real) * NGRP);

		colFPos[i] = new int[NGRP];
		for (j = 0; j < NGRP; j++) colFPos[i][j] = -1;
	}
	vecSrc = new real[matDim];
	memset(vecSrc, 0, sizeof(real) * matDim);
	vecSol = new real[matDim];
	for (i = 0; i < matDim; i++) vecSol[i] = 1.;

	//Make the loss matrix and the fission source matrix
	MakeMatricesOfLandF(matDim, size, nDirXNodePerAsm, nDirYNodePerAsm, matL, colLPos, matF, colFPos);

	//Set the source vector
	LinearSolver::Multiply(matDim, NGRP, matF, colFPos, vecSol, vecSrc);

	//Check the matrices and vectors
	outFp << "Loss Matrix = " << endl;
	//LinearSolver::PrintMatrix(outFp, matDim, size, matL, colLPos);
	outFp << "Fission Production Matrix = " << endl;
	//LinearSolver::PrintMatrix(outFp, matDim, NGRP, matF, colFPos);
	outFp << "Source Vector = " << endl;
	//LinearSolver::PrintVector(outFp, matDim, vecSrc);

	//Solver the matrix problem
	//LinearSolver::JacobiMethod(matDim, matL, size, colLPos, vecSrc, vecSol);
	LinearSolver::GaussSeidelMethod(matDim, matL, size, colLPos, vecSrc, vecSol);

	outFp << "Solution = " << endl;
	LinearSolver::PrintVector(outFp, matDim, vecSol);

	//Erase memories
	for (i = 0; i < matDim; i++) {
		delete[] matL[i];
		delete[] colLPos[i];
		delete[] matF[i];
		delete[] colFPos[i];
	}
	delete[] matL;
	delete[] colLPos;
	delete[] matF;
	delete[] colFPos;
	delete[] vecSrc;
	delete[] vecSol;

	outFp.close();
}

void Manager::SolveEigenvalueProblem(void)
{
	int i, j;

	int matDim;
	int size;
	int nDirXNodePerAsm = (int)(asmWidth / nodeSizeXY);
	int nDirYNodePerAsm;
	real** matL = NULL;
	int** colLPos = NULL;
	real** matF = NULL;
	int** colFPos = NULL;
	real* vecSol = NULL;
	real keff;

	ofstream outFp("output.txt");

	if (asmWidth > nDirXNodePerAsm * nodeSizeXY) {
		cout << "Assembly width should be divided by a node size by integer" << endl;
		exit(0);
	}
	if (dim == 1) nDirYNodePerAsm = 1;
	else          nDirYNodePerAsm = nDirXNodePerAsm;
	matDim = nDirXNodePerAsm * nDirYNodePerAsm;
	matDim = matDim * nAsm * nZ * NGRP;

	//Allocate memories for Matrix & Vector
	if (dim == 1) size = 3 + 1;
	else if (dim == 2) size = 5 + 1;
	else if (dim == 3) size = 7 + 1;

	matL = new real * [matDim];
	matF = new real * [matDim];
	colLPos = new int* [matDim];
	colFPos = new int* [matDim];
	for (i = 0; i < matDim; i++) {
		matL[i] = new real[size];
		memset(matL[i], 0, sizeof(real) * size);

		colLPos[i] = new int[size];
		for (j = 0; j < size; j++) colLPos[i][j] = -1;

		matF[i] = new real[NGRP];
		memset(matF[i], 0, sizeof(real) * NGRP);

		colFPos[i] = new int[NGRP];
		for (j = 0; j < NGRP; j++) colFPos[i][j] = -1;
	}
	vecSol = new real[matDim];
	for (i = 0; i < matDim; i++) vecSol[i] = 1.;

	//Make the loss matrix and the fission source matrix
	MakeMatricesOfLandF(matDim, size, nDirXNodePerAsm, nDirYNodePerAsm, matL, colLPos, matF, colFPos);

	//Check the matrices and vectors
	outFp << "Loss Matrix = " << endl;
	//LinearSolver::PrintMatrix(outFp, matDim, size, matL, colLPos);
	outFp << "Fission Production Matrix = " << endl;
	//LinearSolver::PrintMatrix(outFp, matDim, NGRP, matF, colFPos);

	//Wielandt Method
	//LinearSolver::WielandtShift(matDim, matL, size, colLPos, matF, NGRP, colFPos, 1.2);

	//Solver the matrix problem
	keff = LinearSolver::PowerMethod(matDim, matL, size, colLPos, matF, NGRP, colFPos, vecSol);

	//Update keff considering the Wielandt shift
	//keff = keff * 1.2 / (keff + 1.2);
	cout << "Keff = " << keff << endl;

	//outFp << "Solution = " << endl;
	//LinearSolver::PrintVector(outFp, matDim, vecSol);

	outFp << "Fission Power = " << endl;
	PrintFissionPower(outFp, nDirXNodePerAsm, nDirYNodePerAsm, vecSol);


	//Erase memories
	for (i = 0; i < matDim; i++) {
		delete[] matL[i];
		delete[] colLPos[i];
		delete[] matF[i];
		delete[] colFPos[i];
	}
	delete[] matL;
	delete[] colLPos;
	delete[] matF;
	delete[] colFPos;
	delete[] vecSol;

	outFp.close();
}


void Manager::MakeMatricesOfLandF(int matDim, int size, int nDirXNodePerAsm, int nDirYNodePerAsm, real** matL, int** colLPos, real** matF, int** colFPos)
{
	int i, j;
	int iZ, iAsm, jAsm;
	int g;
	int rowIdx = 0;

	CrossSection* pXS;

	//Set Matrix & Vector ignoring the energy group
	for (iZ = 0; iZ < nZ; iZ++) {
		for (iAsm = 0; iAsm < nAsmY; iAsm++) {
			for (i = iAsm * nDirYNodePerAsm; i < (iAsm + 1) * nDirYNodePerAsm; i++) {

				for (jAsm = 0; jAsm < nAsmX; jAsm++) {
					if (LP[iAsm][jAsm] < 0) continue;
					pXS = &XS[asmZ[LP[iAsm][jAsm]][iZ]];
						
					for (j = jAsm * nDirXNodePerAsm; j < (jAsm + 1) * nDirXNodePerAsm; j++) {
						for (g = 0; g < NGRP; g++) {

							//-------------------------------------------------------------------------------
							// Loss Matrix, Leakage Terms
							//-------------------------------------------------------------------------------
							//x-directional left
							if (j == 0)
							{
								if (BC[0] == 1) matL[rowIdx][0] += 1. / nodeSizeXY / nodeSizeXY; //Current Zero
								else			matL[rowIdx][0] += 3. / nodeSizeXY / nodeSizeXY; //Flux Zero
								colLPos[rowIdx][0] = rowIdx;

								if (j != nAsmX * nDirXNodePerAsm - 1) {
									matL[rowIdx][1] += -1. / nodeSizeXY / nodeSizeXY;
									colLPos[rowIdx][1] = rowIdx + NGRP;
								}
								else {
									matL[rowIdx][0] = 0;
								}
							}
							//x-directional right
							else if ((j == nAsmX * nDirXNodePerAsm - 1)
								|| ((jAsm < nAsmX - 1) && (LP[iAsm][jAsm + 1] < 0) && (j == (jAsm + 1) * nDirXNodePerAsm - 1)))
							{
								if (BC[1] == 1) matL[rowIdx][0] += 1. / nodeSizeXY / nodeSizeXY; //Current Zero
								else            matL[rowIdx][0] += 3. / nodeSizeXY / nodeSizeXY; //Flux Zero
								colLPos[rowIdx][0] = rowIdx;

								matL[rowIdx][1] = -1. / nodeSizeXY / nodeSizeXY;
								colLPos[rowIdx][1] = rowIdx - NGRP;
							}
							else
							{
								matL[rowIdx][0] += 2. / nodeSizeXY / nodeSizeXY; //Flux Zero
								colLPos[rowIdx][0] = rowIdx;

								matL[rowIdx][1] = -1. / nodeSizeXY / nodeSizeXY;
								colLPos[rowIdx][1] = rowIdx - NGRP;

								matL[rowIdx][2] = -1. / nodeSizeXY / nodeSizeXY;
								colLPos[rowIdx][2] = rowIdx + NGRP;
							}

							if (dim > 1) //for y-directional leakage terms
							{
								//y-directional left
								if (i == 0)
								{
									if (BC[2] == 1) matL[rowIdx][0] += 1. / nodeSizeXY / nodeSizeXY; //Current Zero
									else            matL[rowIdx][0] += 3. / nodeSizeXY / nodeSizeXY; //Flux Zero
									colLPos[rowIdx][0] = rowIdx;

									if (i != nAsmY * nDirYNodePerAsm - 1) {
										matL[rowIdx][3] += -1. / nodeSizeXY / nodeSizeXY;
										colLPos[rowIdx][3] = rowIdx + nAsmYX[iAsm] * nDirXNodePerAsm * NGRP;
									}
									else {
										matL[rowIdx][0] = 0.;
									}
								}
								//y-directional right
								else if ((i == nAsmY * nDirYNodePerAsm - 1)
									|| ((iAsm < nAsmY - 1) && (LP[iAsm + 1][jAsm] < 0) && (i == (iAsm + 1) * nDirYNodePerAsm - 1)))
								{
									if (BC[3] == 1) matL[rowIdx][0] += 1. / nodeSizeXY / nodeSizeXY; //Current Zero
									else            matL[rowIdx][0] += 3. / nodeSizeXY / nodeSizeXY; //Flux Zero
									colLPos[rowIdx][0] = rowIdx;

									matL[rowIdx][3] = -1. / nodeSizeXY / nodeSizeXY;
									colLPos[rowIdx][3] = rowIdx - nAsmYX[iAsm] * nDirXNodePerAsm * NGRP;
								}
								else
								{
									matL[rowIdx][0] += 2. / nodeSizeXY / nodeSizeXY; //Flux Zero
									colLPos[rowIdx][0] = rowIdx;

									matL[rowIdx][3] = -1. / nodeSizeXY / nodeSizeXY;
									if (i == iAsm * nDirYNodePerAsm)
										colLPos[rowIdx][3] = rowIdx - nAsmYX[iAsm - 1] * nDirXNodePerAsm * NGRP;
									else
										colLPos[rowIdx][3] = rowIdx - nAsmYX[iAsm] * nDirXNodePerAsm * NGRP;

									matL[rowIdx][4] = -1. / nodeSizeXY / nodeSizeXY;
									colLPos[rowIdx][4] = rowIdx + nAsmYX[iAsm] * nDirXNodePerAsm * NGRP;
								}
							}

							//-------------------------------------------------------------------------------
							// Loss Matrix, Reaction Terms
							//-------------------------------------------------------------------------------
							if (g == 0) //fast group
							{
								matL[rowIdx][0] += (pXS->SigAbs[g] + pXS->SigDownSca) / pXS->D[g];
							}
							else if (g == 1) //thermal group
							{
								matL[rowIdx][0] += pXS->SigAbs[g] / pXS->D[g];

								matL[rowIdx][size - 1] += -pXS->SigDownSca / pXS->D[g];
								colLPos[rowIdx][size - 1] = rowIdx - 1;
							}

							//-------------------------------------------------------------------------------
							// Fission Production Matrix
							//-------------------------------------------------------------------------------
							if (g == 0) //fast group
							{
								matF[rowIdx][0] += pXS->nuSigFis[0] / pXS->D[g];
								colFPos[rowIdx][0] = rowIdx;
								matF[rowIdx][1] += pXS->nuSigFis[1] / pXS->D[g];
								colFPos[rowIdx][1] = rowIdx+1;
							}

							rowIdx++;
						}
					}
				}
			}
		}
	}

}

void Manager::PrintFissionPower(ostream &out, int nDirXNodePerAsm, int nDirYNodePerAsm, real *sol)
{
	int i, j;
	int iZ, iAsm, jAsm;
	int g;
	int rowIdx = 0;
	real fisPow;

	CrossSection* pXS;

	out.setf(ios::floatfield, ios::scientific);
	out.precision(5);

	//Set Matrix & Vector ignoring the energy group
	for (iZ = 0; iZ < nZ; iZ++) {
		for (iAsm = 0; iAsm < nAsmY; iAsm++) {
			for (i = iAsm * nDirYNodePerAsm; i < (iAsm + 1) * nDirYNodePerAsm; i++) {

				for (jAsm = 0; jAsm < nAsmX; jAsm++) {
					if (LP[iAsm][jAsm] < 0) {
						for (j = jAsm * nDirXNodePerAsm; j < (jAsm + 1) * nDirXNodePerAsm; j++) {
							out << setw(15) << 0.;
						}
					}
					else {
						pXS = &XS[asmZ[LP[iAsm][jAsm]][iZ]];

						for (j = jAsm * nDirXNodePerAsm; j < (jAsm + 1) * nDirXNodePerAsm; j++) {
							fisPow = 0.;
							for (g = 0; g < NGRP; g++) {
								fisPow += pXS->nuSigFis[g] * sol[rowIdx];
								rowIdx++;
							}
							out << setw(15) << fisPow;
						}
					}
				}
				out << " ;" << endl;
			}
		}
	}

}