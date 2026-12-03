#include "cost.hpp"
#include <sstream>
#include "helper.hpp"
#include <Eigen/Dense>
#include <unsupported/Eigen/MatrixFunctions>
#include <algorithm>

using Eigen::MatrixXd;

// save_output=true appends each protocol's simulated output here: the file
// named by $SIM_OUTPUTS_PATH, else sim_outputs.txt in the working directory.
static const char* sim_outputs_path()
{
	const char* env = std::getenv("SIM_OUTPUTS_PATH");
	return (env != nullptr && env[0] != '\0') ? env : "sim_outputs.txt";
}

void save_output(MatrixXd model_output, ProtocolParameter proto)
{
	const char* path = sim_outputs_path();
	std::ofstream file(path, std::ios::app);
	if(!file.is_open())
	{
		std::cerr << "save_output: cannot open " << path << std::endl;
		return;
	}
	file << proto.get_name() << std::endl;
	file << model_output << std::endl;
	file.close();
}

void save_output(std::vector<double> output, ProtocolParameter proto)
{
	const char* path = sim_outputs_path();
	std::ofstream file(path, std::ios::app);
	if(!file.is_open())
	{
		std::cerr << "save_output: cannot open " << path << std::endl;
		return;
	}
	file << proto.get_name() << std::endl;
	for(int i=0; i<output.size(); i++)
	{
		file << output[i] << std::endl;
	}
	file.close();
}

/////////////////////////////////////////////////////////////////////////////

//Helper Functions for step_exp

//compatibility layer for non-intel systems :)
//not named cblas_idamin: OpenBLAS ships a real idamin extension in cblas.h that
//returns CBLAS_INDEX (size_t), and two declarations differing only in return
//type cannot be overloaded -- static doesn't help, an anonymous namespace only
//makes the call sites ambiguous.
int idamin_compat(int size, const double * x, int stride)
{
	std::vector<double> output(size);
	for(int i=0; i<size; i++)
	{
		output[i] = 1/x[i];
	}
	return cblas_idamax(size,output.data(),1);
}

int signC(const std::vector<double>& x){

	
	int idxmax = cblas_idamax(x.size(), x.data(), 1);
	double resmax = x[idxmax];

	int idxmin = idamin_compat(x.size(), x.data(), 1);
	double resmin = x[idxmin];


	if (resmax > 0 && resmin > 0) {
		return 0;
	}
	else if (resmax > 0 && resmin < 0) {
		return 1;
	}
	else {
		return 0;
	}
}





double peak(std::vector<double> x, bool mini=false){ 
  int idx=0;

  if (mini) {
    idx = idamin_compat(x.size(), x.data(), 1);
  } 
  else {
	idx = cblas_idamax(x.size(), x.data(), 1);
  }
  
  double res = x[idx]; 
  return res;
}

double max_fabs(const std::vector<double>& x){
	double res = 0;
	for (int i = 0; i < x.size(); i++){
		if (std::fabs(x[i]) > res){
			res = std::fabs(x[i]);
		}
		
	}
	return res;
}

// double calculate_tau(std::vector<double> x, double v1, double v2){
// 	int idx = cblas_idamax(x.size(), x.data(), 1);
// 	cblas_dscal(x.size(), 1/x[idx], x.data(), 1);
// 	const double eps=1e-4; 
// 	double res;
// 	std::vector<double> diff_1 (x.size(),0);
// 	std::vector<double> diff_2 (x.size(),0);
//  	if (v1 > v2){
// 	int count = 0;
//         for(int i=idx; i < x.size(); i++){
// 			diff_1[i-idx] = x[i]-v1;
// 			diff_2[i-idx] = x[i]-v2;
// 			count++;
// 		}
//         int tau1 = idamin_compat(count, diff_1.data(), 1);
//         int tau2 = idamin_compat(count, diff_2.data(), 1);
        
// 		res = abs(tau2-tau1);
// 	}
	
// 	else { // 
// 	int count = 0;
// 		for(int i=0; i <= idx ; i++){
// 			diff_1[i] = x[i]-v1;
// 			diff_2[i] = x[i]-v2;
// 			count++;
// 		}
// 		int tau1 = idamin_compat(count,diff_1.data(), 1);
	
// 		int tau2 = idamin_compat(count,diff_2.data(), 1);
        
// 		res = abs(tau2-tau1);
// 	}

	
// 	return res;
// }

double calculate_tau(std::vector<double> x, double v1, double v2) {
    int idx = cblas_idamax(x.size(), x.data(), 1);
    cblas_dscal(x.size(), 1/x[idx], x.data(), 1);
    
    const double eps = 1e-4;
    double res;
    double err1, err2;
    int tau1, tau2;
    std::vector<double> diff_1(x.size(), 0);
    std::vector<double> diff_2(x.size(), 0);
    
    if (v1 > v2) {
        int count = 0;
        for (int i = idx; i < x.size(); i++) {
            diff_1[i-idx] = x[i] - v1;
            diff_2[i-idx] = x[i] - v2;
            count++;
        }
        tau1 = idamin_compat(count, diff_1.data(), 1);
        tau2 = idamin_compat(count, diff_2.data(), 1);
        
        err1 = std::abs(diff_1[tau1]);
        err2 = std::abs(diff_2[tau2]);
        res = std::abs(tau2 - tau1);
    }
    else {
        int count = 0;
        for (int i = 0; i <= idx; i++) {
            diff_1[i] = x[i] - v1;
            diff_2[i] = x[i] - v2;
            count++;
        }
        tau1 = idamin_compat(count, diff_1.data(), 1);
        tau2 = idamin_compat(count, diff_2.data(), 1);
        
        err1 = std::abs(diff_1[tau1]);
        err2 = std::abs(diff_2[tau2]);
        res = std::abs(tau2 - tau1);
    }
    
	// Apply correction if we're not within 10% of the target threshold
    if (err2 > 0.1 * std::abs(v2)) {
        double x_at_tau1 = v1 + ((v1 > v2) ? -err1 : err1);
        double x_at_tau2 = v2 + ((v1 > v2) ? err2 : -err2);

		//std::cout << "Correcting tau w/error: " << err2 << "Current res: " << res;
        
        if (x_at_tau1 > eps && x_at_tau2 > eps && v1 > eps && v2 > eps) {
            if (res > 0) {
                // Scale existing measurement
                double log_ratio_actual = std::log(x_at_tau1 / x_at_tau2);
                double log_ratio_target = std::log(v1 / v2);
                
                if (std::abs(log_ratio_actual) > eps) {
                    res = res * log_ratio_target / log_ratio_actual;
					//std::cout << " Res adjusted: " << res << std::endl;
                }
            }
            else {
				//std::cout << "Tau penalty applied." << std::endl;
                res = 1e6; //penalty if decay seems flat.
            }
        }
    }

    return res;
}

double calculate_tau2(const std::vector<double>& x, double v1, double v2, double stepsize){
	
	//Calculate 
	
	int peak_idx = cblas_idamax(x.size(),x.data(),1);
	
	double desired = v2*x[peak_idx];
	
	std::vector<double> diff (x.size()-peak_idx,0); //only need to store after 1ms
	
	for (int i = 0; i < diff.size(); i++){ 
		
		diff[i] = x[i+peak_idx]-desired; //shift by 1ms
		
	}
	
	int tau = idamin_compat(diff.size(),diff.data(), 1); //index of minimum difference, num timesteps after peak to reach (closest to) 50% decay

	return double(tau); //return number of dt steps to reach 50% decay
}

/* double Fluor(Model& m, int n_step, std::vector<double> x){
	
	double F = 0;
	
	for(int i = 0; i < m.G.F_states.size(); i++){
		
		F += x[(n_step*m.G.N)+ m.G.F_states[i]];
		
	}
	
	return F;
	
} */

double peak_F(Model& m, const std::vector<double>& x, bool mini=false){
	int idx = 0;
	double F_max = 0;
	//std::vector<double> F (x.size(),0);
	//
	//cycle over array of states with n_steps timepoints
	for(int i = 0; i < x.size(); i++){
		if( x[i] > F_max){
			F_max = x[i];
			idx = i; //at what n_step is fluorescence the highest
		}
	}

	return F_max;
	
}

// DEAD, and it takes `x` BY VALUE on purpose.  Nothing calls this: there is no
// declaration in cost.hpp and no reference anywhere in the tree (it keeps
// external linkage only because it was never marked static).  It is left in
// place rather than deleted because it is the fluorescence counterpart to
// calculate_tau and may be wanted again.
//
// If a future const-ref pass sweeps this file: DO NOT convert this signature,
// for the same reason peak() and calculate_tau() are excluded.  The loop below
// rewrites every element of `x` in place, so it relies on having been handed a
// private copy; a const-ref conversion would either fail to compile or, if the
// const were also dropped, silently corrupt the caller's buffer.
int calc_tau_F(std::vector<double> x,double target){
	
	int n_steps = x.size();
	
	
	for(int i = 0; i < n_steps; i++){
		//vals[j] = ((vals[j] - (taucons*current))*-1); 
		x[i] = (x[i]-target);
	}
	if ( (x[0] > x[n_steps/2]) && (x[0] != x[n_steps-1])){ //difference vector decreasing

		int idx = idamin_compat(n_steps, x.data(), 1); //find min of the differences 
		


		if (x[idx] == x[n_steps-1]) {// fluorescence is stagnating, return max solving time
			int res = n_steps-1;
			return res;
		}

		else if ( signC(x)) { //if the sign changes, then difference vector contains desired value

			for(int i=0; i < n_steps; i++){
				if ( x[i] < 0){
					return i;			
				}
			}
		}
		else { //return the maximum solving time
			return n_steps-1;
		}
	}
		return n_steps-1;

}

int inbounds(double output, double data, double SE){
	double lower = data-SE;
	double higher = data + SE;
	if(output >= lower && output <= higher){
		return 1;
	}
	else{
		return 0;
	}
}



// Propagate one state vector through a precomputed transition matrix:
// y = P*x for a row-major n-by-n P.  This is the single hottest operation in
// the objective -- one call per propagation step -- and at n = 11 the work
// (121 multiply-adds) is small enough that cblas_dgemv's own argument
// validation, layout branch and kernel dispatch cost a noticeable fraction of
// the call.  The inlined loop skips all of it.  Large n keeps the library
// path: the loop is a fast path, not a replacement, and it is a naive kernel
// that would lose badly to a blocked BLAS once the operands stop fitting in
// L1.  The cutoff at 16 leaves both models in use here (11 states) well
// inside, with headroom for larger topologies, while staying far below the
// size at which blocking matters.
//
// x and y must not alias; every call site passes two distinct vectors.
//
// This is NOT bit-identical to cblas_dgemv in general.  The loop accumulates
// each row strictly left to right in one accumulator; an optimized BLAS is
// free to vectorise and reassociate, and OpenBLAS does.  Differences are at
// the level of double rounding on an 11-term sum, i.e. ~1e-16 relative, but
// they are real and they compound along a trajectory.  Any change here must
// be re-gated with tools/perf/run_gate.sbatch, never assumed exact.
//
// Two consequences of that are easy to get wrong:
//
// 1. The result depends on COMPILE FLAGS, not only on this source.  Under
//    -march=x86-64-v3 (cpp/CMakeLists.txt:28) and GCC's default
//    -ffp-contract=fast, each `acc += row[j] * x[j]` fuses into a single
//    vfmadd: the same summation order, one rounding per term instead of
//    two.  Rebuilding with a different -march or -ffp-contract changes the
//    numbers.  Re-gate on a toolchain or flag change, not only on a source
//    change.
//
// 2. It removes ONE source of cross-machine variation, and does not remove
//    them all.  The propagation step used to depend on OpenBLAS's RUNTIME
//    kernel dispatch -- which vectorised path it picked for the CPU it
//    happened to land on -- and that dependence is gone: this accumulation
//    order is fixed at compile time.
//
//    Do NOT read that as bit-equality across nodes.  The expm computation
//    around this loop still issues ~86 cblas_* plus 2 LAPACKE_* calls per
//    matrix exponential -- roughly 8,500 BLAS calls per evaluation -- and
//    every one of them is still runtime-dispatched by OpenBLAS against the
//    CPU the job landed on.  dgemm, which dominates that traffic, is
//    considerably more dispatch-sensitive than the dgemv replaced here.  The
//    production job template carries no --constraint, so production really
//    does run on mixed hardware.
//
//    So: a binary moved to a different microarchitecture can still produce a
//    different trajectory, and point 1 above applies unchanged.  Re-gate on a
//    node-type change as well as on a toolchain or source change.
static inline void propagate(int n, const double* P, const double* x, double* y) {
	if (n <= 16) {
		for (int i = 0; i < n; i++) {
			double acc = 0.0;
			const double* row = P + (long)i * n;
			for (int j = 0; j < n; j++) acc += row[j] * x[j];
			y[i] = acc;
		}
	} else {
		cblas_dgemv(CblasRowMajor, CblasNoTrans, n, n, 1.0, P, n, x, 1, 0.0, y, 1);
	}
}

void step_exp(Model& m, const std::vector<ProtocolStep>& steps, std::vector<double>& out, double erev, Expm& QexpMM, std::vector<std::vector<double>>* state_record = nullptr){
	int N = m.G.N; 
	double t = 0;
	double current = 0;
	std::vector<double> y0 (N,0);
	std::vector<double> y (N,0);
	
	y = m.s;
	
	// One scratch matrix for the whole step loop: QexpMM.calculate writes
	// every element of it, so the per-iteration zero-fill was dead too.
	std::vector<double> Qpointer (N*N,0);
		for ( int i=0; i<steps.size(); i++ ) {
		y0 = y;
		
		double dt = steps[i].get_dt();
		double vm=steps[i].get_vm(); 
		m.transition_matrix(vm);
		
		
			if ( steps[i].get_stype() == NONE ) {
		
				
				cblas_dscal(m.G.N*m.G.N, dt, m.Q.data(), 1);
				QexpMM.calculate(m.Q.data(),Qpointer.data());
				propagate(m.G.N, Qpointer.data(), y0.data(), y.data());
				
				
				
				
			}
			else if(steps[i].get_stype() == SUMOPEN){
				cblas_dscal(m.G.N*m.G.N, dt, m.Q.data(), 1);
				QexpMM.calculate(m.Q.data(),Qpointer.data());
				propagate(m.G.N, Qpointer.data(), y0.data(), y.data());

				out.push_back(m.sumopen_states(y));
				if (state_record) state_record->push_back(y);
			}

			else {
				int n_steps = ceil(dt / steps[i].get_stepsize());
				t = steps[i].get_stepsize();
				
				std::vector<double> times(n_steps,0);
				std::vector<double> vals(n_steps,0);
				vals[0] = (m.sumopen_states(y0));
				times[0] = 0;
				
				cblas_dscal(m.G.N*m.G.N, t, m.Q.data(), 1);
				QexpMM.calculate(m.Q.data(),Qpointer.data());
				
		 
				for ( int j=1; j<n_steps; j++ ) {
					propagate(m.G.N, Qpointer.data(), y0.data(), y.data());
					vals[j] = (m.sumopen_states(y));
					times[j] = j*t; 
					
					
					
					y0 = y;
					if (state_record) state_record->push_back(y);


				}
				
				
				if ( steps[i].get_stype() == TRACE ) {
					for ( int j=1; j<n_steps; j++ ) {
						out.push_back(vals[j]*(vm-erev));
						//out.push_back(vals[j]);
					}
				}
				else if(steps[i].get_stype() == MOT) {
					double sum = 0;
					double trace_peak = cblas_idamax(vals.size(),vals.data(),1);
					cblas_dscal(vals.size(),1.0/vals[trace_peak],vals.data(),1);

					for(int j=1; j<n_steps; j++) {
						sum+=vals[j];
					}
					
					double res = sum/(double)n_steps;
					out.push_back(res);
				}
				else if(steps[i].get_stype() == KCURRENT){
					for ( int j=1; j<n_steps; j++ ) {
						out.push_back(vals[j]*(vm-erev));
					}
				}
				else if (steps[i].get_stype() == PEAK ) {
					double res = peak(vals);
					out.push_back(res);
				}
				
				else if (steps[i].get_stype() == MAXPO ) {
					double res = peak(vals);
					out.push_back(res);
				}
				
				else if ( steps[i].get_stype() == TAU ){
					double res = 0;
					for ( int j=0; j<n_steps; j++ ) {
							vals[j] = (vals[j]*(vm-erev));
					}
					if(steps[i].get_extra_args().size() == 2){
						double arg1=steps[i].get_extra_args()[0], arg2=steps[i].get_extra_args()[1];
						//res = calculate_tau2(vals, arg1, arg2, steps[i].get_stepsize());
						res = calculate_tau(vals,arg1,arg2);
					}
					//std::cout << steps[i].get_stepsize() << "\n";
					
						out.push_back(res*steps[i].get_stepsize());
				}
				
			}

		}
	
	}
	
void step_exp_kinectic_normalization(Model& m, const ProtocolParameter& proto, std::vector<std::vector<double>>& voltage_traces, std::vector<std::vector<double>>& normalization_trace,Expm& QexpMM, std::vector<std::vector<std::vector<double>>>* state_record = nullptr){
	int N = m.G.N; 
	double t = 0;
	double current = 0;
	std::vector<double> y0 (N,0);
	std::vector<double> y (N,0);
	
	
	m.initial_state(proto.v0);

	
		//need to find the max of this vector and then use that value to normalize all the voltage_traces
		
		
		for ( int i=0; i<proto.full_steps.size(); i++ ) { //iterating over the voltages
			y = m.s;
			for(int j = 0; j < proto.full_steps[i].size(); j++){ //new set of sweeps at kinetic trace voltage
				y0 = y;
				double dt = proto.full_steps[i][j].get_dt();
				double vm=proto.full_steps[i][j].get_vm(); 
				m.transition_matrix(vm);
		
		
				if ( proto.full_steps[i][j].get_stype() == NONE ) {	
					std::vector<double> Qpointer (N*N,0);
					cblas_dscal(m.G.N*m.G.N, dt, m.Q.data(), 1);
					QexpMM.calculate(m.Q.data(),Qpointer.data());
					cblas_dgemv(CblasRowMajor, CblasNoTrans, m.G.N, m.G.N, 1.0, Qpointer.data(), m.G.N, y0.data(), 1, 0.0, y.data(), 1);
				}
				else if (proto.full_steps[i][j].get_stype() == TRACE_SAVE) {
					std::vector<double> ysave (N,0);
					std::vector<double> ytemp (N,0);
					ysave = y;
					double Erev = proto.erev;
					for(int k = 0; k < proto.times.size(); k++){
						double duration = proto.times[k];
						m.transition_matrix(vm);
						std::vector<double> Qpointer (N*N,0);
						cblas_dscal(m.G.N*m.G.N, duration, m.Q.data(), 1);
						QexpMM.calculate(m.Q.data(),Qpointer.data());
						cblas_dgemv(CblasRowMajor, CblasNoTrans, m.G.N, m.G.N, 1.0, Qpointer.data(), m.G.N, ysave.data(), 1, 0.0, ytemp.data(), 1);
						voltage_traces[i].push_back((m.sumopen_states(ytemp))*(vm-Erev));
						if (state_record) (*state_record)[i].push_back(ytemp);
					}

					double duration = 3000;
					m.transition_matrix(vm);
					std::vector<double> Qpointer (N*N,0);
					cblas_dscal(m.G.N*m.G.N, duration, m.Q.data(), 1);
					QexpMM.calculate(m.Q.data(),Qpointer.data());
					cblas_dgemv(CblasRowMajor, CblasNoTrans, m.G.N, m.G.N, 1.0, Qpointer.data(), m.G.N, ysave.data(), 1, 0.0, y.data(), 1);
				}
				
										
				else if (proto.full_steps[i][j].get_stype() == KNORMALIZE) {
					int n_steps = ceil(dt / proto.full_steps[i][j].get_stepsize());
					t = proto.full_steps[i][j].get_stepsize();
					std::vector<double> times(n_steps,0);
					std::vector<double> vals(n_steps,0);
					vals[0] = (m.sumopen_states(y0));
					times[0] = 0;
					
					std::vector<double> Qpointer (N*N,0);
					cblas_dscal(m.G.N*m.G.N, t, m.Q.data(), 1);
					QexpMM.calculate(m.Q.data(),Qpointer.data());
					
			 
					for ( int k=1; k<n_steps; k++ ) {
						cblas_dgemv(CblasRowMajor, CblasNoTrans, m.G.N, m.G.N, 1.0, Qpointer.data(), m.G.N, y0.data(), 1, 0.0, y.data(), 1);
						vals[k] = (m.sumopen_states(y));
						times[k] = k*t;
						y0 = y;
						if (state_record) (*state_record)[i].push_back(y);
					}



						double Erev = proto.erev;
						for ( int k=0; k<n_steps; k++ ) {
							vals[k] = vals[k]*(vm-Erev);
						}
						double res = peak(vals);
						normalization_trace[i].push_back(res);	
				}
			}
		}
	}


void step_exp_exp_sample(Model& m, const ProtocolParameter& proto, std::vector<std::vector<double>>& voltage_traces,Expm& QexpMM, std::vector<std::vector<std::vector<double>>>* state_record = nullptr){
	
	int N = m.G.N; 
	double t = 0;
	double current = 0;
	std::vector<double> y0 (N,0);
	std::vector<double> y (N,0);
	
	
	m.initial_state(proto.v0);
	
	
	
		for ( int i=0; i<proto.full_steps.size(); i++ ) {
			y = m.s;
				for(int j = 0; j < proto.full_steps[i].size(); j++){
						y0 = y;
					
						double dt = proto.full_steps[i][j].get_dt();
						double vm=proto.full_steps[i][j].get_vm(); 
						m.transition_matrix(vm);
						
						if ( proto.full_steps[i][j].get_stype() == NONE ) {

						std::vector<double> Qpointer (N*N,0);
						cblas_dscal(m.G.N*m.G.N, dt, m.Q.data(), 1);

						QexpMM.calculate(m.Q.data(),Qpointer.data());

						cblas_dgemv(CblasRowMajor, CblasNoTrans, m.G.N, m.G.N, 1.0, Qpointer.data(), m.G.N, y0.data(), 1, 0.0, y.data(), 1);

					}
					
					else{
						std::vector<double> ysave (N,0);
						std::vector<double> ytemp (N,0);
						ysave = y0;
						double Erev = proto.erev;
						for(int k = 0; k < proto.times.size(); k++){
							double duration = proto.times[k];
							m.transition_matrix(vm);
							std::vector<double> Qpointer (N*N,0);
							cblas_dscal(m.G.N*m.G.N, duration, m.Q.data(), 1);
							QexpMM.calculate(m.Q.data(),Qpointer.data());
							cblas_dgemv(CblasRowMajor, CblasNoTrans, m.G.N, m.G.N, 1.0, Qpointer.data(), m.G.N, ysave.data(), 1, 0.0, ytemp.data(), 1);
							voltage_traces[i].push_back((m.sumopen_states(ytemp))*(vm-Erev));
							if (state_record) (*state_record)[i].push_back(ytemp);
						}


					}
				}

		}




}

 void step_exp_rev_sample(Model& m, const ProtocolParameter& proto, double& save_40, std::vector<std::vector<double>>& voltage_traces, Expm& QexpMM, std::vector<std::vector<std::vector<double>>>* state_record = nullptr){
	
	int N = m.G.N; 
	double t = 0;
	double current = 0;
	std::vector<double> y0 (N,0);
	std::vector<double> y (N,0);
	
	
	m.initial_state(proto.v0);
	
	
	
		for ( int i=0; i<proto.full_steps.size(); i++ ) {
			y = m.s;
				for(int j = 0; j < proto.full_steps[i].size(); j++){
						y0 = y;
					
						double dt = proto.full_steps[i][j].get_dt();
						double vm=proto.full_steps[i][j].get_vm(); 

						m.transition_matrix(vm);
						
						if ( proto.full_steps[i][j].get_stype() == NONE ) {
						
						std::vector<double> Qpointer (N*N,0);
						cblas_dscal(m.G.N*m.G.N, dt, m.Q.data(), 1);
						QexpMM.calculate(m.Q.data(),Qpointer.data());
						cblas_dgemv(CblasRowMajor, CblasNoTrans, m.G.N, m.G.N, 1.0, Qpointer.data(), m.G.N, y0.data(), 1, 0.0, y.data(), 1);
						
						double Ek = proto.erev;
                        save_40 = m.sumopen_states(y)*(vm-Ek);
                        
					}
					
					else{
						std::vector<double> ysave (N,0);
						std::vector<double> ytemp (N,0);
						ysave = y0;
						double Erev = proto.erev;
						for(int k = 0; k < proto.times.size(); k++){
							double duration = proto.times[k];
							m.transition_matrix(vm);
							std::vector<double> Qpointer (N*N,0);
							cblas_dscal(m.G.N*m.G.N, duration, m.Q.data(), 1);
							QexpMM.calculate(m.Q.data(),Qpointer.data());
							cblas_dgemv(CblasRowMajor, CblasNoTrans, m.G.N, m.G.N, 1.0, Qpointer.data(), m.G.N, ysave.data(), 1, 0.0, ytemp.data(), 1);
							voltage_traces[i].push_back((m.sumopen_states(ytemp))*(vm-Erev));
							if (state_record) (*state_record)[i].push_back(ytemp);
						}


					}
				}

		}
 }
		 
/////////////////////////////////////////////////////////////////////////////////////////
// Peak (FLAG:-5) time-to-peak residual.  Factored out of the cost body so a
// future validation-split path scores held-out traces with exactly this
// logic rather than a drifting copy of it (upstream ADR-0019 update #42).
//
// `output` concatenates `stop` (or more) TRACE sweeps of `per` samples each.
// Sample j of sweep s sits at t = (j+1)*stepsize, because the TRACE branch
// above pushes vals[1..n_steps-1] while times[j] = j*stepsize.
//
// Each sweep is re-normalised to ITS OWN max, so the score is invariant to
// the global `normalize` pass -- the scale cancels.  That is what makes a
// multi-row peak protocol correct: under the global normalize only the
// tallest trace peaks at 1, so a correctly-timed smaller trace would
// otherwise be penalised for being small.
//
// The target index is lround(T/stepsize) and deliberately NOT
// lround(T/stepsize) - 1, which is what upstream uses.  output[k] is at
// t = (k+1)*stepsize, so a T of 1.0 ms scores the sample at 1.05 ms -- a
// one-sample offset inherited from the hardcoded `output[1.0/0.05]` this
// replaces.  Preserving it is what keeps every already-fitted EINa result
// comparable.  See docs/adr/0006; correcting it is a separate, separately
// gated change.
static double peak_ttp_err(const std::vector<double>& output, int per,
                           double stepsize, const std::vector<double>& targets,
                           int start, int stop){
	double err = 0.0;
	for (int s = start; s < stop; s++) {
		double local_max = 0.0;
		for (int j = 0; j < per; j++)
			local_max = std::max(local_max, output[s * per + j]);
		long k = std::lround(targets[s] / stepsize);   // T_s (ms) -> sample index
		// Memory-safety backstop, NOT a scoring rule: an out-of-range T is
		// rejected once at parse time, with the other FLAG:-5 invariants in
		// MarkovChannel.cc, so a clamp reached here would already be a bug.
		// It stays because this runs per evaluation inside the .so, where an
		// exit() would kill the Python process with no traceback -- but a
		// clamped k silently scores against the last sample, which is exactly
		// the plausible-looking wrong answer the parse-time check prevents.
		if (k < 0) k = 0;
		if (k >= per) k = per - 1;
		const double v = local_max > 0.0 ? output[s * per + k] / local_max : 0.0;
		const double temp = 1.0 - v;
		err += temp * temp;
	}
	return err;
}

/////////////////////////////////////////////////////////////////////////////////////////
//calculate cost per model and per voltage protocol
//really used cost function all the time
double cost(Model& m, const ProtocolParameter& proto, int valid_run, Expm& QexpMM,
            SimOutputCollector* collector, bool export_vals){

	std::vector<double> output;
	int N = m.G.N;
	double err = 0;

    if(proto.FLAG == 9 && valid_run){
		std::vector<std::vector<double>> voltage_traces(proto.n_traces);
		std::vector<std::vector<std::vector<double>>> state_occ;
		if (collector) state_occ.resize(proto.n_traces);
		step_exp_exp_sample(m,proto,voltage_traces,QexpMM, collector ? &state_occ : nullptr);
		MatrixXd model_output(proto.data_m_eigen.rows(),proto.data_m_eigen.cols());
		//Matrix model_output(proto.data_m->getrows(),proto.data_m->getcolumns(),proto.data_m->getformat());
		
		if(proto.full_steps[0][1].get_vm()== -120){
            for(int i = 0; i < proto.data_m_eigen.rows(); i++){
                for(int j = 0; j < proto.data_m_eigen.cols(); j++){
                    model_output(i,j) = -(voltage_traces[j][i]);
                }  
            }
        }
        else{
            for(int i = 0; i < proto.data_m_eigen.rows(); i++){
                for(int j = 0; j < proto.data_m_eigen.cols(); j++){
                    model_output(i,j) = (voltage_traces[j][i]);
                }
            } 
        }
			
		if (proto.normalize){
			double scale = 0;
				for (int i = 0; i < proto.data_m_eigen.rows(); i++) {
					
					scale = std::max(scale, model_output(i,proto.data_m_eigen.cols()-1));
				}
			for (int i = 0; i < proto.data_m_eigen.rows(); i++) {
				for(int j = 0; j < proto.data_m_eigen.cols(); j++){
					
					model_output(i,j) = model_output(i,j)/=scale;
				}
			}
		
		}
		
		// Matrix temp;
		// temp.populate_Matrix(proto.data_val->getrows(),proto.data_val->getcolumns(),0); 
		MatrixXd temp = MatrixXd::Zero(proto.data_val_eigen.rows(),proto.data_val_eigen.cols());
		for(int i = 0; i < proto.trace_val_indxs.size(); i++){
			for(int j = 0; j < proto.data_val_eigen.cols(); j++){
				temp(i,j) = model_output(proto.trace_val_indxs[i],j);
				
			}
			
		}
		MatrixXd errm = proto.data_val_eigen-temp;
		
		
		for(int i = 0; i < errm.rows(); i++){
            
            for(int j = 0; j < errm.cols()-1; j++){
				errm(i,j) = 0;
				
			}
            
            
        }	
		MatrixXd errm_squared = errm.array().pow(2);
		err = errm_squared.sum();

		if(collector)
		{
			collector->add(model_output, state_occ, proto, N);
		}
		if(export_vals)
		{
			save_output(model_output,proto);
		}

		if (!std::isfinite(err))
			return 1e6;

		return err;
	}

	if(proto.FLAG == 9){
		std::vector<std::vector<double>> voltage_traces(proto.n_traces);
		std::vector<std::vector<std::vector<double>>> state_occ;
		if (collector) state_occ.resize(proto.n_traces);
		step_exp_exp_sample(m,proto,voltage_traces,QexpMM, collector ? &state_occ : nullptr);
		//Matrix model_output(proto.data_m->getrows(),proto.data_m->getcolumns(),proto.data_m->getformat());
		MatrixXd model_output(proto.data_m_eigen.rows(),proto.data_m_eigen.cols());

		if(proto.full_steps[0][1].get_vm()== -120){
            for(int i = 0; i < proto.data_m_eigen.rows(); i++){
                for(int j = 0; j < proto.data_m_eigen.cols(); j++){
                    model_output(i,j) = -(voltage_traces[j][i]);
                }
            }
        }
        else{
            for(int i = 0; i < proto.data_m_eigen.rows(); i++){
                for(int j = 0; j < proto.data_m_eigen.cols(); j++){
                    model_output(i,j) = (voltage_traces[j][i]);
                }
            }
        }

		if (proto.normalize){
			double scale = 0;
				for (int i = 0; i < proto.data_m_eigen.rows(); i++) {
					scale = std::max(scale, model_output(i,proto.data_m_eigen.cols()-1));
				}

			for (int i = 0; i < proto.data_m_eigen.rows(); i++) {
				for(int j = 0; j < proto.data_m_eigen.cols(); j++){
					model_output(i,j) = model_output(i,j)/=scale;
				}
			}
		}

		// Matrix temp;
		// temp.populate_Matrix(proto.data_val->getrows(),proto.data_val->getcolumns(),0);
		MatrixXd temp = MatrixXd::Zero(proto.data_val_eigen.rows(),proto.data_val_eigen.cols());
		for(int i = 0; i < proto.trace_val_indxs.size(); i++){
			for(int j = 0; j < proto.data_val_eigen.cols(); j++){
				temp(i,j) = model_output(proto.trace_val_indxs[i],j);
			}
		}
		MatrixXd errm = proto.data_m_eigen-model_output;
		for(int i = 0; i < proto.trace_val_indxs.size(); i++){
			 for (int j = 0; j < errm.cols(); j++){
				errm(proto.trace_val_indxs[i],j) = 0;
			}
		}
		for(int i = 0; i < errm.rows(); i++){
            for(int j = 0; j < errm.cols()-1; j++){
				errm(i,j) = 0;
			}
        }

		MatrixXd errm_squared = errm.array().pow(2);
		err = errm_squared.sum();

		if(collector)
		{
			collector->add(model_output, state_occ, proto, N);
		}
		if(export_vals)
		{
			save_output(model_output,proto);
		}

		if (!std::isfinite(err))
			return 1e6;

		return err;
	}
	if(proto.FLAG == 8){ // recovery from inactivation traces from Jamie
     double save_40;
     std::vector<std::vector<double>> voltage_traces(proto.n_traces);
	 std::vector<std::vector<std::vector<double>>> state_occ;
	 if (collector) state_occ.resize(proto.n_traces);
	 step_exp_rev_sample(m,proto,save_40,voltage_traces,QexpMM, collector ? &state_occ : nullptr);
    //Matrix model_output(proto.data_m->getrows(),proto.data_m->getcolumns(),proto.data_m->getformat()); //proto.data_m is the same size of voltage_traces
	MatrixXd model_output(proto.data_m_eigen.rows(),proto.data_m_eigen.cols());
    for(int i = 0; i < proto.data_m_eigen.rows(); i++){
        for(int j = 0; j < proto.data_m_eigen.cols(); j++){
            model_output(i,j) =((voltage_traces[j][i]/(save_40))-1);
        }
    }

    double scale = 0;
        for (int i = 0; i < proto.data_m_eigen.rows(); i++) {
           //scale to max of -70
                scale = std::max(scale, model_output(i,proto.data_m_eigen.cols()-1));
        }
    for (int i = 0; i < proto.data_m_eigen.rows(); i++) {
        for(int j = 0; j < proto.data_m_eigen.cols(); j++){

            model_output(i,j) = model_output(i,j)/=scale;
        }
    }

     	MatrixXd errm = proto.data_m_eigen-model_output;

		MatrixXd errm_squared = errm.array().pow(2);
		err = errm_squared.sum();

		if(collector)
		{
			collector->add(model_output, state_occ, proto, N);
		}
		if(export_vals)
		{
			save_output(model_output,proto);
		}

		if (!std::isfinite(err))
			return 1e6;

		return err;
    }

	if(proto.FLAG == 6 && valid_run){
		std::vector<std::vector<double>> voltage_traces(proto.n_traces);
		std::vector<std::vector<std::vector<double>>> state_occ;
		if (collector) state_occ.resize(proto.n_traces);
		step_exp_exp_sample(m,proto,voltage_traces,QexpMM, collector ? &state_occ : nullptr);
		//Matrix model_output(proto.data_m->getrows(),proto.data_m->getcolumns(),proto.data_m->getformat());
		MatrixXd model_output(proto.data_m_eigen.rows(),proto.data_m_eigen.cols());

		for(int i = 0; i < proto.data_m_eigen.rows(); i++){
			for(int j = 0; j < proto.data_m_eigen.cols(); j++){
				model_output(i,j) = (voltage_traces[j][i]);
			}
		}

		if (proto.normalize){
			double scale = 0;
				for (int i = 0; i < proto.data_m_eigen.rows(); i++) {
					for(int j = 0; j < proto.data_m_eigen.cols(); j++){
						scale = std::max(scale, model_output(i,j));
					}
				}

			for (int i = 0; i < proto.data_m_eigen.rows(); i++) {
				for(int j = 0; j < proto.data_m_eigen.cols(); j++){
					model_output(i,j) = model_output(i,j)/=scale;
				}
			}
		}
		MatrixXd temp = MatrixXd::Zero(proto.data_val_eigen.rows(),proto.data_val_eigen.cols());
		for(int i = 0; i < proto.trace_val_indxs.size(); i++){
			for(int j = 0; j < proto.data_val_eigen.cols(); j++){
				temp(i,j) = model_output(proto.trace_val_indxs[i],j);
			}
		}
		MatrixXd errm = proto.data_val_eigen-temp;

		for(int i = 0; i < proto.data_val_eigen.rows();i++){
			errm(i,0) = 0;
			errm(i,1) = 0;
		}

		MatrixXd errm_squared = errm.array().pow(2);

		err = errm_squared.sum();

		if(collector)
		{
			collector->add(model_output, state_occ, proto, N);
		}
		if(export_vals)
		{
			save_output(model_output,proto);
		}

		if (!std::isfinite(err))
			return 1e6;

		return err;
	}

	if(proto.FLAG == 6){
		std::vector<std::vector<double>> voltage_traces(proto.n_traces);
		std::vector<std::vector<std::vector<double>>> state_occ;
		if (collector) state_occ.resize(proto.n_traces);
		step_exp_exp_sample(m,proto,voltage_traces,QexpMM, collector ? &state_occ : nullptr);
		//Matrix model_output(proto.data_m->getrows(),proto.data_m->getcolumns(),proto.data_m->getformat());
		MatrixXd model_output(proto.data_m_eigen.rows(),proto.data_m_eigen.cols());

		for(int i = 0; i < proto.data_m_eigen.rows(); i++){
			for(int j = 0; j < proto.data_m_eigen.cols(); j++){
				model_output(i,j) = (voltage_traces[j][i]);
			}
		}

		if (proto.normalize){
			double scale = 0;
				for (int i = 0; i < proto.data_m_eigen.rows(); i++) {
					for(int j = 0; j < proto.data_m_eigen.cols(); j++){
						scale = std::max(scale, model_output(i,j));
					}
				}

			for (int i = 0; i < proto.data_m_eigen.rows(); i++) {
				for(int j = 0; j < proto.data_m_eigen.cols(); j++){
					model_output(i,j) = model_output(i,j)/=scale;
				}
			}
		}

		MatrixXd temp = MatrixXd::Zero(proto.data_val_eigen.rows(),proto.data_val_eigen.cols());
		for(int i = 0; i < proto.trace_val_indxs.size(); i++){
			for(int j = 0; j < proto.data_val_eigen.cols(); j++){
				temp(i,j) = model_output(proto.trace_val_indxs[i],j);
			}
		}
		MatrixXd errm = proto.data_m_eigen-model_output;
		for(int i = 0; i < proto.trace_val_indxs.size(); i++){
			 for (int j = 0; j < errm.cols(); j++){
				errm(proto.trace_val_indxs[i],j) = 0;
			}
		}
		for(int i = 0; i < proto.data_m_eigen.rows();i++){
			errm(i,0) = 0;
			errm(i,1) = 0;
		}

		for(int i = 0; i < proto.data_m_eigen.cols();i++){
			errm(0,i) = 0;
			errm(1,i) = 0;
			errm(2,i) = 0;
		}

		MatrixXd errm_squared = errm.array().pow(2);

		err = errm_squared.sum();

		if(collector)
		{
			collector->add(model_output, state_occ, proto, N);
		}
		if(export_vals)
		{
			save_output(model_output,proto);
		}

		if (!std::isfinite(err))
			return 1e6;

		return err;
	}
	else if (proto.FLAG ==5){
		std::vector<std::vector<double>> voltage_traces(proto.n_traces);
		std::vector<std::vector<double>> normalization_trace(proto.n_traces);
		std::vector<std::vector<std::vector<double>>> state_occ;
		if (collector) state_occ.resize(proto.n_traces);
		step_exp_kinectic_normalization(m,proto,voltage_traces,normalization_trace,QexpMM, collector ? &state_occ : nullptr);

		double max_conductance_120 = max(normalization_trace); //this gives our segfault
		//Matrix model_output(proto.data_m->getrows(),proto.data_m->getcolumns(),proto.data_m->getformat()); //proto.data_m is the same size of voltage_traces
		MatrixXd model_output(proto.data_m_eigen.rows(),proto.data_m_eigen.cols());
		for(int i = 0; i < proto.data_m_eigen.rows(); i++){
			for(int j = 0; j < proto.data_m_eigen.cols(); j++){
				model_output(i,j) = (voltage_traces[j][i]/(max_conductance_120));
			}
		}
		if (proto.normalize){
			double scale = 0;
			for (int i = 3; i < proto.data_m_eigen.rows(); i++) {
				for(int j = 0; j < proto.data_m_eigen.cols(); j++){
					scale = std::max(scale, model_output(i,j));
				}
			}
			//scale = model_output(0,0);
			for (int i = 3; i < proto.data_m_eigen.rows(); i++) {
				for(int j = 0; j < proto.data_m_eigen.cols(); j++){
					if(scale > 0)
					model_output(i,j) = model_output(i,j)/=scale;
				}
			}
		}
		MatrixXd errm = proto.data_m_eigen-model_output;
		MatrixXd errm_squared = errm.array().pow(2);
		err = errm_squared.sum();

		if(collector)
		{
			collector->add(model_output, state_occ, proto, N);
		}
		if(export_vals)
		{
			save_output(model_output,proto);
		}

		if (!std::isfinite(err))
			return 1e6;

		return err;
	}
	else if(proto.FLAG > 0 && valid_run){
		//Matrix model_output(proto.data_m->getrows(),proto.data_m->getcolumns(),proto.data_m->getformat());
		MatrixXd model_output(proto.data_m_eigen.rows(),proto.data_m_eigen.cols());
		std::vector<std::vector<std::vector<double>>> state_occ;
		if (collector) state_occ.resize(proto.n_traces);

		for ( int i=0; i<proto.n_traces; i++ ) { //populate output vector
			std::vector<double> output;
			std::vector<std::vector<double>> trace_states;
			if(m.R5A) m.initial_state_R5A(proto.v0);
			else m.initial_state(proto.v0);
			step_exp(m, proto.full_steps[i],output,proto.erev,QexpMM, collector ? &trace_states : nullptr);
			for(int j = 0; j < output.size(); j++){
				model_output(j,i) = output[j];
			}
			if (collector) state_occ[i] = std::move(trace_states);
		}
		if (proto.normalize && proto.FLAG == 2) { //taudeactprotocol
			double scale = 0;
			for (int i = 0; i < proto.data_m_eigen.rows(); i++) {
				scale = std::max(scale, model_output(i,proto.data_m_eigen.cols()-1));
			}
			for (int i = 0; i < proto.data_m_eigen.rows(); i++) {
				for(int j = 0; j < proto.data_m_eigen.cols(); j++){
					if(scale > 0)
					model_output(i,j) = model_output(i,j)/=scale;
				}
			}
		}
		if (proto.normalize && proto.FLAG == 1) { //rateinacttauWT ,need to top left corner
			double scale = model_output(0,0);
			for (int i = 0; i < proto.data_m_eigen.rows(); i++) {
				for(int j = 0; j < proto.data_m_eigen.cols(); j++){
					if(scale > 0)
					model_output(i,j) = model_output(i,j)/=scale;
				}
			}
		}

		if (proto.normalize && proto.FLAG == 3) { //rateinacttauR5A ,need to normalize all voltages seen

			double scale = 0;
			for (int i = 3; i < proto.data_m_eigen.rows(); i++) {
				for(int j = 0; j < proto.data_m_eigen.cols(); j++){
					scale = std::max(scale, model_output(i,j));
				}
			}
			//scale = model_output(0,0);
			for (int i = 3; i < proto.data_m_eigen.rows(); i++) {
				for(int j = 0; j < proto.data_m_eigen.cols(); j++){
					if(scale > 0)
					model_output(i,j) = model_output(i,j)/=scale;
				}
			}
		}
		if (proto.normalize && proto.FLAG == 4) { //kinetics ,need to normalize all voltages seen

			double scale = 0;
			for (int i = 1; i < proto.data_m_eigen.rows(); i++) {
				for(int j = 0; j < proto.data_m_eigen.cols(); j++){
					scale = std::max(scale, model_output(i,j));
				}
			}
			//scale = model_output(0,0);
			for (int i = 1; i < proto.data_m_eigen.rows(); i++) {
				for(int j = 0; j < proto.data_m_eigen.cols(); j++){
					if(scale > 0)
					model_output(i,j) = model_output(i,j)/=scale;
				}
			}
		}

		MatrixXd temp = MatrixXd::Zero(proto.data_val_eigen.rows(),proto.data_val_eigen.cols());
		for(int i = 0; i < proto.trace_val_indxs.size(); i++){
			for(int j = 0; j < proto.data_val_eigen.cols(); j++){
				temp(i,j) = model_output(proto.trace_val_indxs[i],j);
			}
		}
		MatrixXd errm = proto.data_val_eigen-temp;

		if(proto.FLAG ==1){

			for(int i = 0; i < proto.data_val_eigen.rows();i++){
				errm(i,0) = 0;
			}
		}

		if(proto.FLAG ==3){

			for(int i = 0; i < proto.data_val_eigen.rows();i++){
				errm(i,0) = 0;
				errm(i,1) = 0;
			}
		}

		MatrixXd errm_squared = errm.array().pow(2);

		err = errm_squared.sum();

		if(collector)
		{
			collector->add(model_output, state_occ, proto, N);
		}
		if(export_vals)
		{
			save_output(model_output,proto);
		}

		if (!std::isfinite(err))
			return 1e6;

		return err;
	}//
	else if(proto.FLAG > 0){
		//Matrix model_output(proto.data_m->getrows(),proto.data_m->getcolumns(),proto.data_m->getformat());
		MatrixXd model_output(proto.data_m_eigen.rows(),proto.data_m_eigen.cols());
		std::vector<std::vector<std::vector<double>>> state_occ;
		if (collector) state_occ.resize(proto.n_traces);

		for ( int i=0; i<proto.n_traces; i++ ) { //populate output vector
			std::vector<double> output;
			std::vector<std::vector<double>> trace_states;
			if(m.R5A) m.initial_state_R5A(proto.v0);
			else m.initial_state(proto.v0);
			step_exp(m, proto.full_steps[i],output,proto.erev,QexpMM, collector ? &trace_states : nullptr);
			for(int j = 0; j < output.size(); j++){
				model_output(j,i) = output[j];
			}
			if (collector) state_occ[i] = std::move(trace_states);
		}
		if (proto.normalize && proto.FLAG == 2) { //taudeactprotocol normalize to longest pulse
			double scale = 0;
			for (int i = 0; i < proto.data_m_eigen.rows(); i++) {
				double toMax = model_output(i,proto.data_m_eigen.cols()-1);
				scale = std::max(scale,toMax);
			}
			for (int i = 0; i < proto.data_m_eigen.rows(); i++) {
				for(int j = 0; j < proto.data_m_eigen.cols(); j++){
					if(scale > 0)
					model_output(i,j) = model_output(i,j)/=scale;
				}
			}
		}
		if (proto.normalize && proto.FLAG == 1) { //rateinacttauWT ,need to top left corner
			double scale = model_output(0,0);
			for (int i = 0; i < proto.data_m_eigen.rows(); i++) {
				for(int j = 0; j < proto.data_m_eigen.cols(); j++){
					if(scale > 0)
					model_output(i,j) = model_output(i,j)/=scale;
				}
			}
		}

		if (proto.normalize && proto.FLAG == 3) { //rateinacttauR5A ,need to normalize all voltages seen

			double scale = 0;
			for (int i = 3; i < proto.data_m_eigen.rows(); i++) {
				for(int j = 0; j < proto.data_m_eigen.cols(); j++){
					scale = std::max(scale, model_output(i,j));
				}
			}
			//scale = model_output(0,0);
			for (int i = 3; i < proto.data_m_eigen.rows(); i++) {
				for(int j = 0; j < proto.data_m_eigen.cols(); j++){
					if(scale > 0)
					model_output(i,j) = model_output(i,j)/=scale;
				}
			}
		}

		if (proto.normalize && proto.FLAG == 4) { //kinetics ,need to normalize all voltages seen

			double scale = 0;
			for (int i = 1; i < proto.data_m_eigen.rows(); i++) {
				for(int j = 0; j < proto.data_m_eigen.cols(); j++){
					scale = std::max(scale, model_output(i,j));
				}
			}
			//scale = model_output(0,0);
			for (int i = 1; i < proto.data_m_eigen.rows(); i++) {
				for(int j = 0; j < proto.data_m_eigen.cols(); j++){
					if(scale > 0)
					model_output(i,j) = model_output(i,j)/=scale;
				}
			}
		}



		MatrixXd errm = proto.data_m_eigen-model_output;

		for(int i = 0; i < proto.trace_val_indxs.size(); i++){
			 for (int j = 0; j < errm.cols(); j++){
				if(proto.trace_val_indxs[i] < errm.rows())
				{
					errm(proto.trace_val_indxs[i],j) = 0;
				}
			}
		}
		 if(proto.FLAG ==1){

			for(int i = 0; i < proto.data_m_eigen.rows();i++){
				errm(i,0) = 0;
				if(i < 3){
					errm(i,1) = 0;
					errm(i,2) = 0;
                    errm(i,3) = 0;
				}
			}


		}

		if(proto.FLAG ==3){

			for(int i = 0; i < proto.data_m_eigen.rows();i++){
				errm(i,0) = 0;
				errm(i,1) = 0;

			}

			for(int i = 0; i < proto.data_m_eigen.cols();i++){
				errm(0,i) = 0;
				errm(1,i) = 0;
				errm(2,i) = 0;

			}


		}

		if(proto.FLAG ==4){

			for(int i = 0; i < proto.data_m_eigen.cols();i++){
				errm(0,i) = 0;

			}


		}
		//Matrix errm_squared = power(errm,2.0);
		MatrixXd errm_squared = errm.array().pow(2);
		err = errm_squared.sum();

		if(collector)
		{
			collector->add(model_output, state_occ, proto, N);
		}
		if(export_vals)
		{
			save_output(model_output,proto);
		}

		if (!std::isfinite(err))
			return 1e6;
		return err;
	
		
	} //here is where the non flagged protocols arrive
	 else{

		if(valid_run){
			std::vector<std::vector<std::vector<double>>> state_occ;
			if (collector) state_occ.resize(proto.sweeps_full);
			for (int i=0; i<proto.sweeps_full; i++ ) {
				std::vector<std::vector<double>> trace_states;
				if(m.R5A) m.initial_state_R5A(proto.v0);
				else m.initial_state(proto.v0);

				step_exp(m,proto.full_steps[i],output,proto.erev,QexpMM, collector ? &trace_states : nullptr);
				if (collector) state_occ[i] = std::move(trace_states);
			}

			if (proto.normalize && !output.empty()) {
				// Divide by the signed extremum: the largest-magnitude sample with
				// its sign kept, the same convention calculate_tau uses. Seeding a
				// std::max scan at 0 leaves scale exactly 0 for an all-negative
				// trace, so an inward current divided by zero rather than peaking
				// at +1. The FLAG > 0 blocks earlier in this file keep the old
				// std::max form deliberately -- no dataset in this repo reaches
				// them, and leaving them alone keeps this change bit-identical.
				double scale = output[cblas_idamax(output.size(), output.data(), 1)];
				for (int i = 0; i < output.size(); i++) {
					output[i] /= scale;
				}
			}


			// FLAG:-5 (peak) scores time-to-peak per held-out trace, not a
			// pointwise SSE against proto.full_data -- full_data holds target
			// TIMES, not target currents.  Mirrors the guard the training
			// branch below carries; the two paths must read the same way or a
			// reader will assume the asymmetry is meaningful.
			if (proto.FLAG != -5) {
				double dx = 0;
				size_t n = std::min(output.size(), proto.full_data.size());
				for (size_t i = static_cast<size_t>(proto.n_traces); i < n; i++) {
					dx = (output[i] - proto.full_data[i]);
					err += dx * dx;
				}
			}

			if (proto.FLAG == -5) {  // peak: score the held-out traces only
				// full_steps holds one entry per row, training rows first,
				// so the held-out range is [n_traces, sweeps_full).  Training
				// sweeps are still simulated -- they have to be, they are in
				// full_steps -- but contribute nothing to the reported cost,
				// matching the held-out convention of every curve protocol.
				//
				// per and stepsize both come off the full_ side: full_steps is
				// what produced `output`.  steps and full_steps carry the same
				// stepsize today only because one prototxt block builds both,
				// which is a property of the parser and not a guarantee.
				err = 0.0;
				const int n = proto.sweeps_full;
				if (n > 0 && !proto.full_steps.empty() && !proto.full_steps[0].empty()
				    && (int)proto.full_data.size() >= n && (int)output.size() >= n) {
					const int per = (int)output.size() / n;
					const double stepsize = proto.full_steps[0].back().get_stepsize();
					err = peak_ttp_err(output, per, stepsize, proto.full_data,
					                   proto.n_traces, n);
				}
			}

			if(proto.FLAG == -1){ //maxpo protocol
				if(output[0] >= proto.full_data[0] && output[0] <= (proto.full_data[0]+.1))
					err = 0;

			}

			if(collector)
		{
			collector->add(output, state_occ, proto, N);
		}
		if(export_vals)
		{
			save_output(output,proto);
		}

		}
		else{
			std::vector<std::vector<std::vector<double>>> state_occ;
			if (collector) state_occ.resize(proto.sweeps);
			for (int i=0; i<proto.sweeps; i++ ) {
				std::vector<std::vector<double>> trace_states;
				if(m.R5A) m.initial_state_R5A(proto.v0);
				else m.initial_state(proto.v0);
				step_exp(m,proto.steps[i],output,proto.erev,QexpMM, collector ? &trace_states : nullptr);
				if (collector) state_occ[i] = std::move(trace_states);
			}

			 //disp(output);

			 if (proto.normalize && !output.empty()) {
				// Signed extremum -- see the note on the full_steps branch above.
				double scale = output[cblas_idamax(output.size(), output.data(), 1)];
				for (int i = 0; i < output.size(); i++) {
					output[i] /= scale;
				}
			}
			//disp(output);
			//disp(proto.data);
			// FLAG:-5 (peak) scores time-to-peak per trace, not a
			// pointwise SSE against proto.data -- proto.data holds target
			// TIMES, not target currents, so this loop is meaningless for
			// it.  It was previously harmless only because the FLAG:-5
			// block below overwrote err; skipping it makes that explicit
			// and keeps the multi-row case from doing pointless work.
			if (proto.FLAG != -5) {
				double dx = 0;
				size_t n = std::min(output.size(), proto.data.size());
				for (size_t i = 0; i < n; i++) {
					dx = (output[i] - proto.data[i]);
					err += dx * dx;
				}
			}

			if(proto.FLAG == -1){ //maxpo protocol
				//std::cout << output[0] << std::endl;
				if(output[0] >= proto.data[0] && output[0] <= (proto.data[0]+.1))
					err = 0;
			}

			//std::cout << "before flag: " << proto.FLAG;

			if (proto.FLAG == -5) {  // peak: match time-to-peak per trace
				// One sweep per (V, T) datapoint; each sweep's vm came from
				// the .dat V column (MarkovChannel.cc draws it from vars[i]).
				err = 0.0;
				const int n = proto.sweeps;
				// Defensive: a zero-datapoint peak protocol leaves proto.steps
				// empty, so proto.steps[0] would be out of bounds.  Leave err
				// at 0 rather than reading it.
				if (n > 0 && !proto.steps.empty() && !proto.steps[0].empty()
				    && (int)proto.data.size() >= n && (int)output.size() >= n) {
					const int per = (int)output.size() / n;
					const double stepsize = proto.steps[0].back().get_stepsize();
					err = peak_ttp_err(output, per, stepsize, proto.data, 0, n);
				}
			}

			if(collector)
		{
			collector->add(output, state_occ, proto, N);
		}
		if(export_vals)
		{
			save_output(output,proto);
		}

		}

		// isfinite, not isnan: a division by zero in the normalize block
		// above yields inf, and std::isnan(inf) is false.
		if (!std::isfinite(err))
			return 1e6; 
		return err;
	}

}

/////////////////////////////////////////////////////////////////////////////////////////
// cost_main variant that collects simulation outputs via SimOutputCollector
double cost_main_with_outputs(Model& m, const std::vector<ProtocolParameter>& protos,
                               SimOutputCollector& collector) {
    m.cost = 0;
    Expm QexpMM(m.G.N);
    for (int i = 0; i < protos.size(); i++) {
        double proto_err = cost(m, protos[i], 0, QexpMM, &collector);
        double weighted = proto_err * protos[i].weight;
        collector.costs.push_back(weighted);
        m.cost += weighted;
    }
    return m.cost;
}

// cost_validation variant that collects simulation outputs via SimOutputCollector.
// Mirrors cost_validation: passes valid_run=1 and does NOT update m.cost.
double cost_validation_with_outputs(Model& m, const std::vector<ProtocolParameter>& protos,
                                    SimOutputCollector& collector) {
    Expm QexpMM(m.G.N);
    double val = 0;
    for (int i = 0; i < protos.size(); i++) {
        double proto_err = cost(m, protos[i], 1, QexpMM, &collector);
        double weighted = proto_err * protos[i].weight;
        collector.costs.push_back(weighted);
        val += weighted;
    }
    return val;
}

std::vector<double> transpose(Model& m){
	
	int N = m.G.N;
	
	
	std::vector<double> col_major_Q(N*N,0);

	for(int i = 0; i < N; i++){
		for(int j = 0; j < N; j++){
			
			col_major_Q[j*N+i] = m.Q[i*N+j];
		}
		
	}
	
	return col_major_Q;
}

double calc_rcond(Model& m){
     int i, info, n, lda;
    double anorm, rcond;
	n = m.G.N;
	
	std::vector<double> colQ = transpose(m);
	   
	lda = n;	
    int iw[n];
    double w[4*n];
	char f = '1';
    /* Computes the norm of m.Q */
    anorm = dlange_(&f, &n, &n,colQ.data(), &lda, w);
    /* Modifies m.Q in place with a LU decomposition */
    dgetrf_(&n, &n, colQ.data(), &lda, iw, &info);
    if (info < 0) fprintf(stderr, "LU failure with error %d\n", info);
    /* Computes the reciprocal norm */
    dgecon_(&f, &n,colQ.data(), &lda, &anorm, &rcond, w, iw, &info);
    if (info < 0) fprintf(stderr, " con failure with error %d\n", info);
	double err = 0;
	if(rcond < 1e-19){
		double mag = rcond*1e19;
		
		err = log((1/mag))/log(10);
	}
	

    return err; 
}

double model_penality(Model& m){
  double rcond, anorm, penalty = 0;
  int N = m.G.N, E = m.G.E;


  int idmax, idmin;

  for (double vm = -80; vm <= 60; vm += 20) {
    m.transition_matrix(vm);
	penalty+= calc_rcond(m);
	
	

  }
	
	penalty = penalty/80;
  return penalty;
}



////main cost function
double cost_main(Model& m, const std::vector<ProtocolParameter>& protos, bool export_vals,
                 Expm& QexpMM){
  m.cost = 0;

  for ( int i = 0; i < protos.size(); i++ ) {
    m.cost += (cost(m, protos[i], 0, QexpMM, nullptr, export_vals)*(protos[i].weight));
  }
  return  m.cost;
}

// Owns the scratch for callers that evaluate once and have nowhere to keep it.
// Every existing caller lands here, so their behaviour is unchanged: one Expm
// constructed and destroyed per evaluation, exactly as before.
double cost_main(Model& m, const std::vector<ProtocolParameter>& protos, bool export_vals){
  Expm QexpMM(m.G.N);
  return cost_main(m, protos, export_vals, QexpMM);
}

double cost_validation(Model& m, const std::vector<ProtocolParameter>& protos, bool export_vals){

  Expm QexpMM(m.G.N);
  double val = 0;
  for(int i = 0; i < protos.size(); i++){
		  val +=  (cost(m, protos[i], 1, QexpMM, nullptr, export_vals)*protos[i].weight);
  }
//   for ( int i = 0; i < valids.size(); i++ ) {
//     val +=  (cost(m, valids[i], 0, QexpMM,export_vals)*valids[i].weight);
//   }
 
  return  val;
}

 std::vector<double> cost_validation_comp(Model& m, std::vector<ProtocolParameter> protos,std::vector<ProtocolParameter> valids){
  std::vector<double> cost_val_vec;
  Expm QexpMM(m.G.N);
  double val = 0;
  for(int i = 0; i < protos.size(); i++){
	  if(protos[i].has_validation_points){
		  
		  val =  (cost(m, protos[i], 1, QexpMM, nullptr, false)*protos[i].weight);
		   cost_val_vec.push_back(val);
	  }
	 
  }
  for ( int i = 0; i < valids.size(); i++ ) {
    val =  (cost(m, valids[i], 0, QexpMM, nullptr, false)*valids[i].weight);
	cost_val_vec.push_back(val);
  }

  return  cost_val_vec;
} 

std::vector<double> cost_comp(Model& m, const std::vector<ProtocolParameter>& protos){
  std::vector<double> cost_vec (protos.size());
  Expm QexpMM(m.G.N);
  for ( int i = 0; i < protos.size(); i++ ) {
    cost_vec[i] =  (cost(m, protos[i], 0, QexpMM, nullptr, false)*protos[i].weight);
  }
  return  cost_vec;
}

