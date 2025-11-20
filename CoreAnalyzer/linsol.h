#ifndef _LINEAR_SOLVER_H_SHJ_
#define _LINEAR_SOLVER_H_SHJ_

class LinearSolver {
public:
	static void PrintMatrix(ostream& outs, int dim, real** mat);
	static void PrintMatrix(ostream& outs, int dim, int size, real** mat, int** colPos);
	static void PrintVector(ostream& outs, int dim, real* vec);

public:
	static real Multiply(int dim, int size, real** mat, int** colPos, real* vec, real* sol);
	static void Multiply(int dim, real* sol, real constant);

public:
	static void GaussElimination_FullMatrix(int dim, real** mat, real* src, real* sol);
	static void JacobiMethod(int dim, real** mat, int size, int** matPos, real* src, real* sol);
	static void GaussSeidelMethod(int dim, real** mat, int size, int** matPos, real* src, real* sol);
	static real PowerMethod(int dim, real** matL, int sizeL, int** colLPos,
		                             real** matF, int sizeF, int** colFPos, real* sol);
	static void WielandtShift(int dim, real** matL, int sizeL, int** colLPos,
							  real** matF, int sizeF, int** colFPos,
		                      real k_e);

};

#endif