#include <iostream>
#include <array>
#include <vector>
#include <cblas.h>
#include <lapacke.h>
#include "math.h"
#include "string.h"
#include "expm.hpp"

using namespace std;


double norm1(int n, const double* a, double* scratch){

double colmax = 0;
double* result = scratch;
cblas_dcopy(n*n,a,1,result,1);

for (int i = 0; i < n*n; i++){

	if( result[i] < 0){
		
		result[i] = result[i]*-1;
	}


}

double tempcolmax = 0;

for (int i = 0; i < n; i++){ // col index
	
	for(int j = 0; j < n*n; j+=n){
		tempcolmax += result[i+j];
	}
	
	
	
	if(tempcolmax >= colmax){
		
		colmax = tempcolmax;
	}
	
	tempcolmax = 0;
} 	
	
	if(isinf(colmax)){
		
		colmax = 1.7e308;
		
	}
	
	
	return colmax;
	
	
}



void print(int n, double *a){
	
	for (int i = 0; i < n*n; i++){
		
		//std::cout << a[i] << "\t";
		
		
	}
	//std::cout<< std::endl;
}
void identity_matrix(int n,double* a){
	
for (int i = 0; i < n; i++){
	for (int j = 0; j < n; j++){
		
		if ( i ==j){	
		a[(i*n)+j] = 1;	
		}
	}
}		
}

vector<double>  get_pade_coefficients(int m){
//%get_pade_coefficients Coefficients of numerator P of Pade approximant
//%    C = get_pade_coefficients returns coefficients of numerator
//%    of [m/m] Pade approximant, where m = 3,5,7,9,13.
	//double c[]= {17297280, 8648640, 1995840, 277200, 25200, 1512, 56, 1};	

switch (m){
    case 3:
	{		
	double c []= {120.0, 60.0, 12.0, 1.0};
	std::vector<double> cvec (c, c + sizeof(c) / sizeof(double) );
	return cvec;
	}
    case 5:{
	double c [] = {30240, 15120, 3360, 420, 30, 1};
	std::vector<double> cvec (c, c + sizeof(c) / sizeof(double) );
	return cvec;
	}
     case 7:{
	double c [] = {17297280, 8648640, 1995840, 277200, 25200, 1512, 56, 1};
	std::vector<double> cvec (c, c + sizeof(c) / sizeof(double) );
	return cvec;
	}
    case 9:{
     double c[]= {(double)17643225600, (double)8821612800, 2075673600, 302702400, 30270240, 2162160, 110880, 3960, 90, 1};
	 std::vector<double> cvec (c, c + sizeof(c) / sizeof(double) );
	return cvec;
	 }
    case 13:{
     double c[] = {(double)64764752532480000, (double)32382376266240000, (double)7771770303897600, (double)1187353796428800, (double)129060195264000,  (double) 10559470521600, 
            (double)670442572800,   (double)33522128640,    (double)1323241920,
	(double)40840800,(double)960960,(double)16380,(double)182,(double)1};
	 std::vector<double> cvec (c, c + sizeof(c) / sizeof(double) );
	return cvec;
	 }
 }


}

void expm_params(double *T, int& s, int& m, int n, vector<double*>& Tpowers, double* norm_scratch){ //need to eventually pass in Tpowers

	//Tpowers has {T^2, T^4, T^6, T^8, T^10}
	
	double coeff[] = { 9.9206e-06, 9.9413e-11, 2.2282e-16, 1.6908e-22, 8.8300e-36};
	
	s=0;
	
	double theta [] = {1.495585217958292e-002,  2.539398330063230e-001, 9.504178996162932e-001,  
    
    2.097847961257068e+000,5.371920351148152e+000};
	
	
	

	
	cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, T, n, T, n, 0.0, Tpowers[0], n);
	cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, Tpowers[0], n, Tpowers[0], n, 0.0, Tpowers[1], n);
	cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, Tpowers[1], n, Tpowers[0], n, 0.0, Tpowers[2], n);
	
	double d4 = norm1(n,Tpowers[1],norm_scratch);
	double d6 = norm1(n,Tpowers[2],norm_scratch);
	d4 = pow(d4,0.25);
	d6 = pow(d6, 0.1667);
	double eta1 = max(d4,d6);
	
	
	if (eta1 <= theta[0]){
		
		m = 3;
		cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, Tpowers[1], n, Tpowers[1], n, 0.0, Tpowers[3], n); //T8
		cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, Tpowers[3], n, Tpowers[0], n, 0.0, Tpowers[4], n);//T10
		cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, Tpowers[4], n, Tpowers[0], n, 0.0, Tpowers[5], n); //T12
		return;
	}
	if (eta1 <= theta[1]){
		
		m=5;
		cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, Tpowers[1], n, Tpowers[1], n, 0.0, Tpowers[3], n); //T8
		cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, Tpowers[3], n, Tpowers[0], n, 0.0, Tpowers[4], n);//T10
		cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, Tpowers[4], n, Tpowers[0], n, 0.0, Tpowers[5], n); //T12
		return;
	}
	
	cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, Tpowers[1], n, Tpowers[1], n, 0.0, Tpowers[3], n); 
	double d8 = norm1(n,Tpowers[3],norm_scratch);
	d8 = pow(d8,0.125);
	double eta3 = max(d6,d8);
	
	if (eta3 <= theta[2]){
		
		m=7;
		
		cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, Tpowers[3], n, Tpowers[0], n, 0.0, Tpowers[4], n);//T10
		cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, Tpowers[4], n, Tpowers[0], n, 0.0, Tpowers[5], n); //T12
		return;
	}
	
	if (eta3 <= theta[3]){
		
		m = 9;
		
		cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, Tpowers[3], n, Tpowers[0], n, 0.0, Tpowers[4], n);//T10
		cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, Tpowers[4], n, Tpowers[0], n, 0.0, Tpowers[5], n); //T12
		return;
		
		
	}
	cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, Tpowers[3], n, Tpowers[0], n, 0.0, Tpowers[4], n);//T10
	double d10 = norm1(n,Tpowers[4],norm_scratch);
	d10 = pow(d10,0.1);
	
	double eta4 = max(d8,d10);
	double eta5 = min(eta3,eta4);
	s = max(ceil(log2(eta5/theta[4])),0.0);
	// ell function should call here if needed
	m = 13;
	
		
	cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, Tpowers[4], n, Tpowers[0], n, 0.0, Tpowers[5], n); //T12
	
	
}

// Address one n*n slot of the block Expm owns.  Going through this instead of
// computing an offset by hand turns an out-of-range slot into a compile error
// rather than a silent heap overwrite, and it inlines to the same arithmetic
// at -O3.  K is a literal at every call site below, so the bound is checked at
// compile time in every build, NDEBUG or not.
template <int K>
static inline double* pade_slot(double* scratch, int n){
	static_assert(K >= 0 && K < Expm::PADE_SCRATCH_SLOTS,
		"pade_approx scratch slot out of range -- raise Expm::PADE_SCRATCH_SLOTS");
	return scratch + K*n*n;
}

void pade_approx(double *T, vector<double*>& Tpowers, int n, int m, double* F, double* scratch){
	// scratch is a single PADE_SCRATCH_SLOTS*n*n block owned by Expm, sliced
	// into fixed n*n slots.  Slots 2..17 are live only inside the m == 13
	// branch, so the tail below reuses 2..4 once that branch is done with them.
	double *U = pade_slot<0>(scratch, n);
	double *V = pade_slot<1>(scratch, n);
	vector<double> c = get_pade_coefficients(m);
	memset(U,0.0, n*n*sizeof(double));
	memset(V,0.0,n*n*sizeof(double));
	identity_matrix(n,U);
	identity_matrix(n,V);
	
	cblas_dscal(n*n, c[1], U, 1);
	cblas_dscal(n*n, c[0], V, 1);
	
	
	 switch(m){
		
		case 13: {
			
			double *c13T6 = pade_slot<2>(scratch, n);
			double *c11T4 = pade_slot<3>(scratch, n);
			double *c9T2 = pade_slot<4>(scratch, n);
			
			
			double *sum = pade_slot<5>(scratch, n);
			cblas_dcopy(n*n,Tpowers[2], 1, c13T6,1);
			cblas_dcopy(n*n,Tpowers[1], 1, c11T4,1);
			cblas_dcopy(n*n,Tpowers[0], 1, c9T2,1);
			
			cblas_dscal(n*n, c[13], c13T6, 1);
			cblas_dscal(n*n, c[11], c11T4, 1);
			cblas_dscal(n*n, c[9], c9T2, 1);
			
			cblas_daxpy(n*n,1,c13T6,1,c11T4,1);
			cblas_daxpy(n*n,1,c9T2,1,c11T4,1);
			
			cblas_dcopy(n*n,c11T4, 1,sum,1);
			double *ans2 = pade_slot<6>(scratch, n);
			cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, Tpowers[2], n, sum, n, 0.0, ans2, n); 
			
			double *c7T6 = pade_slot<7>(scratch, n);
			double *c5T4 = pade_slot<8>(scratch, n);
			double *c3T2 = pade_slot<9>(scratch, n);
			
			cblas_dcopy(n*n,Tpowers[2], 1, c7T6,1);
			cblas_dcopy(n*n,Tpowers[1], 1, c5T4,1);
			cblas_dcopy(n*n,Tpowers[0], 1, c3T2,1);
			
			cblas_dscal(n*n, c[7], c7T6, 1);
			cblas_dscal(n*n, c[5], c5T4, 1);
			cblas_dscal(n*n, c[3], c3T2, 1);
			
			cblas_daxpy(n*n,1,c7T6,1,ans2,1);
			cblas_daxpy(n*n,1,c5T4,1,ans2,1);
			cblas_daxpy(n*n,1,c3T2,1,ans2,1);
			cblas_daxpy(n*n,1,U,1,ans2,1);
			
			//find U
			cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, T, n, ans2, n, 0.0, U, n); 
			
			//find V
			double *c13T6_2 = pade_slot<10>(scratch, n);
			double *c11T4_2 = pade_slot<11>(scratch, n);
			double *c9T2_2 = pade_slot<12>(scratch, n);
			double *sum2 = pade_slot<13>(scratch, n);
			double *ans3 = pade_slot<14>(scratch, n);
			cblas_dcopy(n*n,Tpowers[2], 1, c13T6_2,1);
			cblas_dcopy(n*n,Tpowers[1], 1, c11T4_2,1);
			cblas_dcopy(n*n,Tpowers[0], 1, c9T2_2,1);
			
			cblas_dscal(n*n, c[12], c13T6_2, 1);
			cblas_dscal(n*n, c[10], c11T4_2, 1);
			cblas_dscal(n*n, c[8], c9T2_2, 1);
			
			cblas_daxpy(n*n,1,c13T6_2,1,c11T4_2,1);
			cblas_daxpy(n*n,1,c9T2_2,1,c11T4_2,1);
			
			cblas_dcopy(n*n,c11T4_2, 1,sum2,1);
			cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, Tpowers[2], n, sum2, n, 0.0, ans3, n); 
			
			
			double *c7T6_2 = pade_slot<15>(scratch, n);
			double *c5T4_2 = pade_slot<16>(scratch, n);
			double *c3T2_2 = pade_slot<17>(scratch, n);
			
			
			
			cblas_dcopy(n*n,Tpowers[2], 1, c7T6_2,1);
			cblas_dcopy(n*n,Tpowers[1], 1, c5T4_2,1);
			cblas_dcopy(n*n,Tpowers[0], 1, c3T2_2,1);
			
			cblas_dscal(n*n, c[6], c7T6_2, 1);
			cblas_dscal(n*n, c[4], c5T4_2, 1);
			cblas_dscal(n*n, c[2], c3T2_2, 1);
			
			cblas_daxpy(n*n,1,c7T6_2,1,ans3,1);
			cblas_daxpy(n*n,1,c5T4_2,1,ans3,1);
			cblas_daxpy(n*n,1,c3T2_2,1,ans3,1);
			cblas_daxpy(n*n,1,V,1,ans3,1);
			
			cblas_dcopy(n*n,ans3, 1, V,1); //find V
			
			break;
			
		}
		
		case 9 :{
				int count = 6;	
				double *ans = pade_slot<2>(scratch, n);
			for (int j = m; j >= 3; j-=2){
				cblas_daxpy(n*n,c[j],Tpowers[j-count],1,U,1);
				cblas_daxpy(n*n,c[j-1],Tpowers[j-count],1,V,1);
				count--;
			}
			
			cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, T, n, U, n, 0.0, ans, n);
			cblas_dcopy(n*n,ans,1,U,1);
			break;
			}
			
			
			case 7 :{
					int count = 5;
					double *ans = pade_slot<2>(scratch, n);
			for (int j = m; j >= 3; j-=2){
				cblas_daxpy(n*n,c[j],Tpowers[j-count],1,U,1);
				cblas_daxpy(n*n,c[j-1],Tpowers[j-count],1,V,1);
				count--;
			}
			
			cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, T, n, U, n, 0.0, ans, n);
			cblas_dcopy(n*n,ans,1,U,1);
			break;
			}
			
			
			case 5 :{
					int count = 4;
					double *ans = pade_slot<2>(scratch, n);
			for (int j = m; j >= 3; j-=2){
				cblas_daxpy(n*n,c[j],Tpowers[j-count],1,U,1);
				cblas_daxpy(n*n,c[j-1],Tpowers[j-count],1,V,1);
				count--;
			}
			
			cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, T, n, U, n, 0.0, ans, n);
			cblas_dcopy(n*n,ans,1,U,1);
			
			break;
			}
			
			case 3 :{
					int count = 3;
					double *ans = pade_slot<2>(scratch, n);
			for (int j = m; j >= 3; j-=2){
				cblas_daxpy(n*n,c[j],Tpowers[j-count],1,U,1);
				cblas_daxpy(n*n,c[j-1],Tpowers[j-count],1,V,1);
				count--;
			}
			
			cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, T, n, U, n, 0.0, ans, n);
			cblas_dcopy(n*n,ans,1,U,1);
			break;
			}
		}
		
		double *U2 = pade_slot<2>(scratch, n);
		double *ans = pade_slot<3>(scratch, n);
		double *ans2 = pade_slot<4>(scratch, n);
		memset(ans2,0.0,n*n*sizeof(double));
		cblas_dcopy(n*n,U,1,U2,1);
		cblas_dscal(n*n, 2, U2, 1); //2U
		cblas_daxpy(n*n,-1,U,1,V,1);
		
		int ipiv[n];
		int info = LAPACKE_dgetrf(LAPACK_ROW_MAJOR, n, n, V, n, ipiv );
		int info2 = LAPACKE_dgetri(LAPACK_ROW_MAJOR, n, V, n, ipiv); 
		
		cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, V, n, U2, n, 0.0, ans2, n);

		memset(ans,0.0,n*n*sizeof(double));
		identity_matrix(n,ans);
		
		cblas_daxpy(n*n,1,ans2,1,ans,1);

		cblas_dcopy(n*n,ans, 1, F,1);
		
}

void scale(int n, double * a, int factor){
	
	for (int i = 0; i < n*n; i++){
			
		a[i] = (a[i])/(pow(2,factor));	
			
		}
}


void Expm::calculate(double * matrix,double* result){

	expm_params(matrix,s,m,n,Tpowers,norm_scratch);

	if (s != 0){
		
		
		scale(n,matrix,s);
		for (int j = 0; j < Tpowers.size(); j++){
			int factor = s*((2*j)+2);
			scale(n,Tpowers[j],factor);
			
			
		}
		
	}

	pade_approx(matrix, Tpowers, n, m,F,pade_scratch);
	for (int k = 0; k < s; k++){
		
	cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, F, n, F, n, 0.0, ans, n);
	cblas_dcopy(n*n,ans, 1, F,1);	
		
		}
	cblas_dcopy(n*n,F, 1, result,1);
}

   Expm::Expm(int size)  {
	 n=size; 
	T2 = (double*) malloc(n*n*sizeof(double));
	//memset(T2,0.0,n*n*sizeof(double));
	T4 = (double*) malloc(n*n*sizeof(double));
	//memset(T4,0.0,n*n*sizeof(double));
	T6 = (double*) malloc(n*n*sizeof(double));
	//memset(T6,0.0,n*n*sizeof(double));
	T8 = (double*) malloc(n*n*sizeof(double));	
	//memset(T8,0.0,n*n*sizeof(double));
	T10 = (double*) malloc(n*n*sizeof(double));	
	//memset(T10,0.0,n*n*sizeof(double));
	T12 = (double*) malloc(n*n*sizeof(double));
	//memset(T12,0.0,n*n*sizeof(double));
	F = (double*) malloc(n*n*sizeof(double));
	
    Tpowers = {T2,T4,T6,T8,T10,T12};		

	ans = (double*) malloc(n*n*sizeof(double));   

	norm_scratch = (double*) malloc(n*n*sizeof(double));
	pade_scratch = (double*) malloc(PADE_SCRATCH_SLOTS*n*n*sizeof(double));
}


Expm::~Expm()  {
	free(norm_scratch);
	free(pade_scratch);
	free(ans);
	 free(T2);
	 free(T4);
	 free(T6);
	 free(T8);
	 free(T10);
	 free(T12);
	 free(F);
}
/* int main() {
	
	
	
	double test [] = { -15.1655 ,   0.1618 ,   0.5230  ,       0  ,       0  ,       0    ,     0 ,   0.5423,
    0.0612,   -0.1618 ,        0  ,       0   ,      0   ,      0 ,        0  ,       0,
   14.7491 ,        0,   -0.7010,    2.4224,         0,         0,         0,    2.3167,
         0,         0 ,   0.1243,   -4.5455,   17.4880,         0,    0.0369,         0,
         0,         0,         0,    1.2422,  -21.3085,    1.9626,         0,         0,
         0 ,        0 ,        0,         0,    3.8205,  -12.0081,    0.0582,         0,
         0 ,        0 ,        0,    0.8808 ,        0,   10.0455,   -0.3664,   14.2824,
    0.3552 ,        0 ,   0.0538,         0,         0 ,        0 ,   0.2712 , -17.1413
	};

	
	int n = 8;
	
	Expm* testexp = new Expm(8);
	double * result = (double*) malloc(n*n*sizeof(double));   
	
	testexp->calculate(test,result);
	
	free(testexp);
free(result);
	
	return 0;
} */