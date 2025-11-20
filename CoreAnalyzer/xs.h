#ifndef _XS_H_SHJ_
#define _XS_H_SHJ_

#include "define.h"

class CrossSection {
public:
	real D[NGRP];
	real SigAbs[NGRP];
	real nuSigFis[NGRP];
	real SigDownSca;

public:
	CrossSection(void)
	{
		memset(D, 0, sizeof(real) * NGRP);
		memset(SigAbs, 0, sizeof(real) * NGRP);
		memset(nuSigFis, 0, sizeof(real) * NGRP);
		SigDownSca = 0.;
	}
	~CrossSection(void)
	{
	}

public:
	void ReadCrossSections(istream& ins)
	{
		int g;
		for (g = 0; g < NGRP; g++) {
			ins >> D[g];
			ins >> SigAbs[g];
			ins >> nuSigFis[g];
		}
		ins >> SigDownSca;
	}
};

#endif
