// Include guard.  cost.hpp is currently the only thing that includes this, and
// cost.hpp is itself guarded, so a second inclusion has never happened -- but
// that is a property of today's include graph, not of this header, and the
// class definition below would be a redefinition error the moment it changes.
#ifndef EXPM_HPP
#define EXPM_HPP

#include <iostream>
#include <cblas.h>
#include <math.h>
#include <vector>
class Expm  {
		public:
		// Number of n*n slots pade_approx carves out of pade_scratch.  Exactly
		// tight, not padded: the m == 13 branch is the widest, taking slots
		// 2..17 on top of U (slot 0) and V (slot 1), so 17 is the highest
		// index and the block must be 18 slots long.  Every slice goes through
		// pade_slot<K>() in expm.cc, which static_asserts K against this --
		// never hand-compute an offset.  The plan for this change specified 16,
		// which would have put slots 16 and 17 outside the block and silently
		// overwritten 1936 bytes of heap on every m == 13 call.
		static constexpr int PADE_SCRATCH_SLOTS = 18;
		double *T2,*T4, *T6, *T8, *T10, *T12;
		double *F;
		std::vector<double*> Tpowers;	
        int m;
		int s;
		int n;
		double *ans;
		double *norm_scratch;   // n*n, used by norm1
		double *pade_scratch;   // PADE_SCRATCH_SLOTS*n*n, sliced by pade_approx

 
	void calculate(double*,double*);
	/* expm_params(double *,int& s, int& m,int n, vector<double*>& Tpowers);
	pade_approx(double* , vector<double*>&, int n , int m, double *); */
    Expm(int);
    ~Expm();

	// Every member above is a raw owning pointer freed in the destructor, so
	// an implicit copy would hand two objects the same 10 blocks and double
	// free all of them.  Nothing copies an Expm today -- every signature takes
	// Expm& -- and nothing should start by accident.
	Expm(const Expm&) = delete;
	Expm& operator=(const Expm&) = delete;



};

#endif  // EXPM_HPP
