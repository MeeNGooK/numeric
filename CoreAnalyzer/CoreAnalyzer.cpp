#include <iostream>

#include "manager.h"

int main()
{
    Manager Man;

    Man.ReadInput((char*)"input.txt");
    //Man.SolveSourceProblemByFullMatrix();
    //Man.SolveSourceProblemByIterativeMethod();
    //Man.SolveDiffusionSourceProblem();
    Man.SolveEigenvalueProblem();
}

