#include "define.h"
#include "linsol.h"

void LinearSolver::PrintMatrix(ostream& outs, int dim, real **mat)
{
	int i, j;

	outs.setf(ios::fixed, ios::floatfield);
	outs.precision(5);

	for (i = 0; i < dim; i++) {
		for (j = 0; j < dim; j++) outs << setw(10) << mat[i][j];
		outs << endl;
	}
}

void LinearSolver::PrintMatrix(ostream& outs, int dim, int size, real** mat, int** colPos)
{
	int i, j, k;
	bool bFind = false;

	outs.setf(ios::fixed, ios::floatfield);
	outs.precision(5);

	for (i = 0; i < dim; i++) {
		//for (j = 0; j < size; j++) outs << setw(3) << colPos[i][j] << setw(10) << mat[i][j];
		for (j = 0; j < dim; j++) {
			bFind = false;
			for (k = 0; k < size; k++) {
				if (j == colPos[i][k]) {
					bFind = true;
					outs << setw(10) << mat[i][k];
					break;
				}
			}
			if (!bFind) outs << setw(10) << 0.0;
		}
		outs << endl;
	}
}

void LinearSolver::PrintVector(ostream& outs, int dim, real* vec)
{
	int i;

	outs.setf(ios::fixed, ios::floatfield);
	outs.precision(5);

	for (i = 0; i < dim; i++) {
		outs << setw(10) << vec[i] << endl;
	}
}

real LinearSolver::Multiply(int dim, int size, real** mat, int** colPos, real* vec, real* sol)
{
	int i, j;
	real sum = 0.;

	for (i = 0; i < dim; i++) {
		sol[i] = 0.;
		for (j = 0; j < size; j++) {
			if (colPos[i][j] >= 0) sol[i] += mat[i][j] * vec[colPos[i][j]];
		}
		sum += sol[i];
	}

	return sum;
}

void LinearSolver::Multiply(int dim, real* sol, real constant)
{
	int i;
	for (i = 0; i < dim; i++) sol[i] *= constant;
}

void LinearSolver::GaussElimination_FullMatrix(int dim, real** mat, real* src, real* sol)
{
	int i, j, k;
	real mult;
	real sum;

	for (k = 0; k < dim - 1; k++) {
		for (i = k + 1; i < dim; i++) {
			mult = mat[i][k] / mat[k][k];
			for (j = k + 1; j < dim; j++) {
				mat[i][j] = mat[i][j] - mat[k][j] * mult;
			}
			src[i] = src[i] - src[k] * mult;
		}
	}

	sol[dim - 1] = src[dim - 1] / mat[dim - 1][dim - 1];
	for (i = dim - 2; i >= 0; i--) {
		sum = 0.;
		for (j = i + 1; j < dim; j++)
			sum += mat[i][j] * sol[j];
		sol[i] = (src[i] - sum) / mat[i][i];
	}
}

void LinearSolver::JacobiMethod(int dim, real** mat, int size, int** matPos, real* src, real* sol)
{
	int it=0;
	int i, j;
	bool bConv = false;
	real* prevSol = NULL;
	real rhs;
	real err, maxErr = 0.;

	//Allocate memories
	prevSol = new real[dim];

	do {
		//Initialize variables
		memcpy(prevSol, sol, sizeof(real) * dim);
		
		//Update the solution vector
		for (i = 0; i < dim; i++) {
			rhs = src[i];
			for (j = 1; j < size; j++) {
				if (matPos[i][j] >= 0) rhs -= mat[i][j] * prevSol[matPos[i][j]];
				sol[i] = rhs / mat[i][0];
			}
		}

		//Check the convergence
		maxErr = 0.;
		for (i = 0; i < dim; i++) {
			err = fabs((sol[i] - prevSol[i]) / prevSol[i]);
			if (err > maxErr) maxErr = err;
		}
		if (maxErr < EPS) bConv = true;

		it++;

	} while (!bConv);

	cout << "Iteration Count = " << it << endl;

	//Delete memories
	delete[] prevSol;
}

void LinearSolver::GaussSeidelMethod(int dim, real** mat, int size, int** matPos, real* src, real* sol)
{
	int it = 0;
	int i, j;
	bool bConv = false;
	real* prevSol = NULL;
	real rhs;
	real err, maxErr = 0.;
	real omega = 1.2;

	//Allocate memories
	prevSol = new real[dim];

	do {
		//Initialize variables
		memcpy(prevSol, sol, sizeof(real) * dim);

		//Update the solution vector
		for (i = 0; i < dim; i++) {
			rhs = src[i];
			for (j = 1; j < size; j++) {
				if (matPos[i][j] >= 0)
					rhs -= mat[i][j] * sol[matPos[i][j]];
				sol[i] = rhs / mat[i][0];
			}
		}

		for (i = 0; i < dim; i++) {
			sol[i] = omega * sol[i] + (1. - omega) * prevSol[i];
		}

		//Check the convergence
		maxErr = 0.;
		for (i = 0; i < dim; i++) {
			err = fabs((sol[i] - prevSol[i]) / prevSol[i]);
			if (err > maxErr) maxErr = err;
		}
		if (maxErr < EPS) bConv = true;

		it++;
		//cout << setw(3) << it << " Max. Err. = " << maxErr << endl;
	} while (!bConv);

	cout << "Iteration Count = " << it << endl;

	//Delete memories
	delete[] prevSol;
}

void LinearSolver::WielandtShift(int dim, real** matL, int sizeL, int** colLPos,
	                             real** matF, int sizeF, int** colFPos,
	                             real k_e)
{

}

real LinearSolver::PowerMethod(int dim, real** matL, int sizeL, int** colLPos,
	                                    real** matF, int sizeF, int** colFPos, real* sol)
{
	real keff = 1.;

	return keff;
}