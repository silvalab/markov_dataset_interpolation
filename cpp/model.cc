#include <iostream>
#include "model.hpp"
#include <random>
#include <iomanip>
#include "helper.hpp"
#include <iomanip>
#include "mkl_compat.h"

void vdAdd(int n, double * a, double * b, double * y)
{
	for(int i=0; i<n; i++)
	{
		y[i] = a[i]+b[i];
	}
}

void vdSub(int n, double * a, double * b, double * y)
{
	for(int i=0; i<n; i++)
	{
		y[i] = a[i]-b[i];
	}
}

int in_bounds(double val, double lower, double higher){
	
	if (val > lower && val < higher)
	return 1;
	
	return 0;
}

Model::Model(int id, int N, std::vector<int> edgelist,int root){
	this->id = id;
	G.set_topology_simple(N,root,edgelist);
	rs.resize(P*(G.N),0); 
	rs[0] = 0;
	rs[1] = 0;
    rk.resize(P*G.E,0);
    C.resize(G.N);
	F.resize(G.N);
	s.resize(G.N);
    C[root] = 1.0; F[root] = 1.0; 
	r_vec.resize(2*G.E*P);
	//disp(r_vec);
	
  
    nargs = 2*(P-1);
	
	args.resize(nargs,0);
	vars.resize(nargs);
	Q.resize(G.N*G.N,0);
    cost = 0; 
	
}

void Model::find_missing(std::vector<int> edgelist,int N){
	
	disp(edgelist);
	std::vector<int> counter_vec(N,0);
	for (int i = 0; i< edgelist.size(); i++){
		counter_vec[edgelist[i]]++;
		
	}
	disp(counter_vec);
	for(int i = 0; i < counter_vec.size(); i++){
		if(counter_vec[i] == 0) missing.push_back(i);
		
	}
	
}

Model::Model(int id, int N, int R5A, std::vector<int> edgelist,int root, const SimulationParameters& sim_params){
	this->R5A = R5A;
	//find missing
	find_missing(edgelist,N);
	//std::cout << "missing" << std::endl;
	disp(missing);
	this->id = id;
	
    G.set_topology(N,root,edgelist);
	
	//G.big_model();
	rs.resize(P*(G.N),0); 
	rs[0] = 0;
	rs[1] = 0;
    rk.resize(P*G.E,0);
    C.resize(G.N);
	F.resize(G.N);
	s.resize(G.N);
    C[root] = 1.0; F[root] = 1.0; 
	r_vec.resize(2*G.E*P);
	//disp(r_vec);
	
  
    nargs = 2*(P-1);
	
	args.resize(nargs,0);
	vars.resize(nargs);
	Q.resize(G.N*G.N,0);
    cost = 0;  	

}	
Model::Model(int id, int N, std::vector<int> edgelist,int root, const SimulationParameters& sim_params){
	this->id = id;
	
    G.set_topology(N,root,edgelist);
	
	//G.big_model();
	rs.resize(P*(G.N),0); 
	rs[0] = 0;
	rs[1] = 0;
    rk.resize(P*G.E,0);
    C.resize(G.N);
	F.resize(G.N);
	s.resize(G.N);
    C[root] = 1.0; F[root] = 1.0; 
	r_vec.resize(2*G.E*P);
	//disp(r_vec);
	
  
    nargs = 2*(P-1);
	
	args.resize(nargs,0);
	vars.resize(nargs);
	Q.resize(G.N*G.N,0);
    cost = 0;  	
	
}

Model::Model(int id, int N, int R5A, std::vector<int> edgelist, int root,std::vector<double> rs, std::vector<double> rk, std::vector<double> args, const SimulationParameters& sim_parms){
	
	
	this->R5A = R5A;
	//find missing
	find_missing(edgelist,N);
	//std::cout << "missing" << std::endl;
	disp(missing);
	this->id = id;
	
    G.set_topology(N,root,edgelist);
	
	//G.big_model();
	rs.resize(P*(G.N),0); 
	this->rs = rs;
    rk.resize(P*G.E,0);
	this->rk = rk;
    C.resize(G.N);
	F.resize(G.N);
	s.resize(G.N);
    C[root] = 1.0; F[root] = 1.0; 
	r_vec.resize(2*G.E*P);
	//disp(r_vec);
	
  
    nargs = 2*(P-1);
	
	args.resize(nargs,0);
	this->args = args;
	vars.resize(nargs);
	Q.resize(G.N*G.N,0);
    cost = 0;  	
	  

}  
  
Model::Model(int id, int N, std::vector<int> edgelist, int root,std::vector<double> rs, std::vector<double> rk, std::vector<double> args, const SimulationParameters& sim_parms){
	
	
	this->id = id;
	
	G.set_topology_hERG_add(N,root,edgelist);
	//std::cout << G << std::endl;
	//std::cout << G.N << std::endl;
	rs.resize(P*(G.N),0); 
	rk.resize(P*(G.E),0);
	nargs = 2*(P-1);
	args.resize(nargs,0);
	vars.resize(nargs,0);
	this->rs =rs;
    this->rk = rk;
	this->args = args;
	//disp(rs);
	//disp(rk);
	//disp(args);
	
	C.resize(G.N);
	F.resize(G.N);
    C[G.root] = 1.0; F[G.root] = 1.0; 
	s.resize(G.N,0);
	//disp(s);
	r_vec.resize(2*G.E*P,0);
	//disp(r_vec);
	
	Q.resize(G.N*G.N,0);
    cost = 0;  	
	  

}


  

Model::Model(){
	nargs = 0;
    cost = 0;
}

Model::Model(const Model& m){
	//std::cout << "copy called" << std::endl;
	this->id = m.id;
	//std::cout << G << std::endl;
	/* G.edges = m.G.edges; 
	G.N = m.G.N;
	G.E = m.G.E;
	G.root = m.G.root; */
	G = m.G;
	// std::cout << " after copy" << std::endl;
	//std::cout << G << std::endl;
	/* std::cout << "original" << std::endl;
	std::cout << m.G << std::endl; */ 
	this->rs = m.rs;
    this->rk = m.rk;
	this->C = m.C;
	this->F = m.F;
	this->s = m.s;
    C[m.G.root] = 1.0; F[m.G.root] = 1.0; 
	this->r_vec = m.r_vec;
	
	args = m.args;
	vars = m.vars;
    nargs = m.nargs;
	this->Q = m.Q;
    cost = m.cost;  	
	this->R5A = m.R5A;
	inactivated_states = m.inactivated_states;
	
}

HH_MM::HH_MM(){
    cost = 0;
	HH = Model();
	//HH2 = Model();
	MM = Model();
}

HH_MM::HH_MM(const HH_MM& m){
	  HH = m.HH;
	//  HH2 = m.HH2;
	  MM = m.MM;
	  
}

std::ostream& operator<<(std::ostream& os, HH_MM& m){
	
	os << m.HH << std::endl;
	//os << m.HH2 << std::endl;
	os << m.MM << std::endl;
	
	return os;
	
}

std::ostream& operator<<(std::ostream& os, Model& m){
   int P=2;
   int N=m.G.N;
   //os << "Model ID:" << "\t" << m.id << std::endl;
   os << "Num_Nodes:" << "\t" << N << std::endl;
   int E = m.G.E;
   os << "Num_Edges:" << "\t" << E << std::endl;
   //int root = m.G.root;
   os << "Num Roots:" << "\t" << m.G.roots.size() << std::endl;
   print(m.G.roots,os);
   std::vector<int> ic (2*(E*N),0);
	
	
	for(int i=0; i<m.G.E; i++) {
		int e1 = m.G.edges[i].V1; 
		int e2 = m.G.edges[i].V2;
		ic[2*m.G.E*(e1) + 2*i] = -1;
		ic[2*m.G.E*(e2) + 2*i] = 1;
		ic[2*m.G.E*(e1) + 2*i+1] = 1;
		ic[2*m.G.E*(e2) + 2*i+1] = -1;
	}
	os << "ic = [\n";
	for (int i=0; i<m.G.N; i++) {
		os << "[";
		for (int j=0; j<2*m.G.E; j++) {
			os << ic[i*2*m.G.E+j] << "\t";
		}
		os << "]\n";
	}
	os << (" ] \n"); 
	
	os << "rs =" << "[" << std::endl;
    for (int i=0; i<N; i++) {
		os << " ["; 
      for (int j=0; j<P; j++) {
        os << std::setprecision(18) << m.rs[i*P+j] << "\t";
      }
      os << " ] \n"; 
    }
   os << " ]" << std::endl;
    
	os << "rk = [" << std::endl;
    for (int i=0; i<E; i++) {
		os << " ["; 
      for (int j=0; j<P; j++) {
       os << std::setprecision(18) << m.rk[i*P+j] << "\t";
      }
      os << " ] \n";
    }
	os << " ]" << std::endl;
	
    os << "G = [ " << std::endl;
    for (int i=0; i<N; i++) {
      os << m.C[i] << "\t";
    }

  os << " ] \n" <<std::endl;

	os << "args = [" <<std::endl;
	for (int i = 0; i < 2; i++){
	   os << std::setprecision(18) << m.args[i] << "\t";


			}
	os << " ] " << std::endl;
	
	
   
   
	return os;
}

void Model::vfunc(double vm){
   
    vars[0] = 1.0;
    
    double b = args[1];
    double a = args[0];
    vars[1] = tanh((vm+a)/b);
   
 
}

void Model::initial_state(double vm){

   
	
    vfunc(vm);
	//disp(rs);
	//disp(vars);
	//disp(s);
	cblas_dgemv(CblasRowMajor, CblasNoTrans, s.size(), P,1.0, rs.data(), P, vars.data(), 1, 0.0, s.data(), 1);
	
	
	for (int i=0; i<s.size(); i++) s[i] = exp(s[i]); 
		 
		//disp(s);
		double scale = 1.0/cblas_dasum(s.size(), s.data(), 1);
		//std::cout << scale << std::endl;
		cblas_dscal(s.size(), scale, s.data(), 1); 
		
  }
  
void Model::initial_state_R5A(double vm){

   
   
	
    vfunc(vm);
	//disp(rs);
	//disp(vars);
	//disp(s);
	cblas_dgemv(CblasRowMajor, CblasNoTrans, s.size(), P,1.0, rs.data(), P, vars.data(), 1, 0.0, s.data(), 1);
	
	
	for (int i=0; i<s.size(); i++) s[i] = exp(s[i]); 
	double scale = 0;	 
	for (int i=0; i<s.size(); i++){
		if(!contains(missing,i)) scale = scale+s[i];

	}
		
	cblas_dscal(s.size(), 1/scale, s.data(), 1); 
		
  } 
  
  
std::vector<double> Model::initial_state_temp(double vm){

   
	std::vector<double> temp_s (G.N,0);
    vfunc(vm);
	cblas_dgemv(CblasRowMajor, CblasNoTrans, temp_s.size(), P,1.0, rs.data(), P, vars.data(), 1, 0.0, temp_s.data(), 1);
	
	for (int i=0; i<temp_s.size(); i++) temp_s[i] = exp(temp_s[i]); 
		 
		
		double scale = 1.0/cblas_dasum(temp_s.size(), temp_s.data(), 1);
		cblas_dscal(temp_s.size(), scale, temp_s.data(), 1); 
		
		
	return temp_s;	
		
}



void Model::rate_vector(){
    
	int N=G.N;
	int E=G.E;
	double* p_rs = rs.data(); //returns pointer to the contiguous memory that the vector owns
	double* p_rk = rk.data(); //returns pointer to the contiguous memory that the vector owns
    std::vector<double> b(2*E*P,0);   //create storage for computation
	double* p_b = b.data();
	std::fill(r_vec.begin(), r_vec.end(), 0);
	double* p_rvec = r_vec.data();
	//**************see equation 16 in Teed et al. for the following computations******************
    for ( int i=0; i<E; i++ ) {
        int e1=G.edges[i].V1, e2=G.edges[i].V2;
			//vdSub(num_params, vector a, vector b, storage) =a-b
			vdSub(P, &p_rs[e2*P], &p_rs[e1*P], &p_b[i*P]); //equivalent  to the (I_e)^T*rs
    }
	std::copy(rk.begin(),rk.end(),&p_b[P*E]); //append on rk    =[(I_e)^T*rs; rk]
	
    for ( int i=0; i<E; i++ ) { //after creating [D;abs(D)] matrix has in Teed et al. and inverting, the following vector
								 //additions/subtractions are the equivalent to the action of [D ;abs(D)]^-1*[(I_e)^T*rs; rk]. 
								 //For D formation in Teed, use vdAdd then vdSub, 
								 //assign parameters with D matrix formation as in Menon vdSub then vdAdd.
        vdAdd(P, &p_b[P*(i+E)], &p_b[P*i], &p_rvec[P*(2*i+0)]);
        vdSub(P, &p_b[P*(i+E)], &p_b[P*i], &p_rvec[P*(2*i+1)]);
      }


      cblas_dscal(2*E*P, .5, p_rvec, 1);  //when adding the sum and difference equations each rate is the form of 2(r_ij)
	 
     
    
 }

void Model::transition_matrix(double vm){
	//completes equation 17 in Teed et al.
    int N=G.N, E=G.E;
	std::fill(Q.begin(), Q.end(), 0);
	//memset(Q.data(), 0, N*N*sizeof(double));
	/* for (int i = 0; i < (G.N); i++){	
		for (int j = 0; j < G.N; j++){
				std::cout << std::setw(25) << Q[(i*G.N)+j] << std::setw(25);
		}
		std::cout << std::endl;
	} */
    vfunc(vm); //get voltage dependence
	rate_vector(); //calculate rate rector
	
	/* for (int i = 0; i < (G.N); i++){	
		for (int j = 0; j < G.N; j++){
				std::cout << std::setw(25) << Q[(i*G.N)+j] << std::setw(25);
		}
		std::cout << std::endl;
	} */
	
	
	std::vector<double> e_vec (2*E,0);
    cblas_dgemv(CblasRowMajor, CblasNoTrans, 2*E, P, 1.0,
        r_vec.data(), P, vars.data(), 1, 0.0, e_vec.data(), 1); //apply voltage dependence to rates

    for (int i=0; i<2*E; i++) {
		e_vec[i] = exp(e_vec[i]); //exponenate the rates
		//std::cout << e_vec[i] << std::endl;
	}

     for (int i=0; i<E; i++) { //populate the Q matrix with the rates. Q(i,i) is the negative sum of Q(:,i)
      int e1 = G.edges[i].V1; 
	  int e2 = G.edges[i].V2;
	  //std::cout << "e1" << "\t" << e1 << std::endl;
	  //std::cout << "e2" << "\t" <<  e2 << std::endl;
	  Q[N*e1+e1] -= e_vec[2*i];  //subtract rate from  Q(e1,e1) 
	  Q[N*e2+e2] -= e_vec[2*i+1]; //subtract rate from  Q(e2,e2) 
	  Q[N*e2+e1] += e_vec[2*i]; 	//populate Q(e2,e1)
	  Q[N*e1+e2] += e_vec[2*i+1]; //populate Q(e1,e2)
    } 
}
	  	  
	 	  
double Model::sumopen_states(const std::vector<double>& y) const{
    double sum = 0;
	for(int i = 0; i < G.roots.size(); i++){
		sum += y[G.roots[i]];
	}

	return sum;
}


std::vector<int> Model::find_inactivated(){
	
	
	inactivated_states.clear();
	auto plus_60 = initial_state_temp(60);
	auto minus_80 = initial_state_temp(-80);
	
	for (int i = 0; i < plus_60.size(); i++){
		
		if(plus_60[i] >= .9 && minus_80[i] < .2 && !contains(G.roots,i))
			inactivated_states.push_back(i);
	}
	if(!contains(G.roots,5)){
		inactivated_states.push_back(5); //when we add an inactivated state
		
	}
	if(!contains(G.roots,2)){
		inactivated_states.push_back(2); //from R5A orign
		
	}
	return inactivated_states;
	
	
}
double Model::sumopen_inactivated_states(const std::vector<double>& y) const{
    double sum = 0;
	for(int i = 0; i < G.roots.size(); i++){
		sum += y[G.roots[i]];
	}
	
	for(int i = 0; i < inactivated_states.size(); i++){
		sum += y[inactivated_states[i]];
	}

	return sum;
}	
	  
void Model::sobol(Math& math_params,SimulationParameters& sim_params){
	
	double rate_min = sim_params.rate_min;
	double rate_max = sim_params.rate_max;	
	double arg_min = sim_params.arg_min;
	double arg_max = sim_params.arg_max;
	int N = G.N;
	int E = G.E;
	

	std::vector<double> Sobol_nums = math_params.sobol();
	//std::cout << "Sobol nums" << std::endl;
	for(int i = 0; i < (math_params.get_dim()); i++){
		
		//std::cout << Sobol_nums[i] << "\t";
	}
	//std::cout << std::endl;
	for(int i = 0; i < (((N-1)*P)); i++){
		rs[i+2] = (Sobol_nums[i]*(rate_max-rate_min))+ rate_min;
		
		
	}
	
	for(int i = ((N-1)*P); i < (((N-1)+E)*P); i++){
		rk[i-((N-1)*P)] = (Sobol_nums[i]*(rate_max-rate_min))+ rate_min;
		
		
	}
	
	for(int i = (((N-1)+E)*P); i < ((((N-1)+E)*P) + nargs); i++){
		args[i-(((N-1)+E)*P)] = (Sobol_nums[i]*(arg_max-arg_min))+ arg_min;
		
	}

	
	//memory dynamically allocated in modified_sobol.cc
}	

void Model::reset(Math& math_params, double scale_fac){
	int N = G.N;
	int E = G.E;
	double u1 = math_params.uni_dist();
	double u2 = math_params.uni_dist();
	double u3 = math_params.uni_dist();
	for(int i = 2; i<(P*N); i++){
		if(u1 > 0.5){
			
			rs[i] = rs[i] + ((u1-0.5)/(0.5))*(scale_fac);
		}
		else{
			
			rs[i] = rs[i] - (u1/(0.5))*(scale_fac);
		}
	}
	for(int i = 0; i<(P*E); i++){
		if(u2 > 0.5){
			
			rk[i] = rk[i] + ((u2-0.5)/(0.5))*(scale_fac);
		}
		else{
			
			rk[i] = rk[i] - (u2/(0.5))*(scale_fac);
		}
	}
	/* for(int i = 0; i< nargs; i++){
		if(u3 > 0.5){
			
			args[i] = args[i] + ((u3-0.5)/(0.5))*(scale_fac);
		}
		else{
			
			args[i] = args[i] - (u3/(0.5))*(scale_fac);
		}
	} */
}

	  
Model Model::perturb(Math& math_params,const SimulationParameters& sim_params){
	
	Model n = Model(*this);
    int N = G.N;
	int E = G.E;
	

	
	
	std::vector<double> r (P*(N+E),0);
	std::vector<double> ra (nargs,0);
	
	math_params.norm_dist(r,sim_params.update_mu_rates,sim_params.update_std_rates);
    
	
	
    for(int i=2; i<(P*N); i++) {
		n.rs[i] += r[i];
		
    }
	 for(int i=(P*N); i<(P*(N+E)); i++) {
		n.rk[i-(P*N)] += r[i];
		
    }
	math_params.norm_dist(ra,sim_params.update_mu_args,sim_params.update_std_args);
  
	  
    for (int i = 0; i < nargs; i++) {
		if(in_bounds(n.args[i] + ra[i], sim_params.arg_min, sim_params.arg_max)){
			n.args[i] += ra[i];
		}
    } 
	
    return n;
	
}

void Model::print_Q(){
	for (int i = 0; i < (G.N); i++){	
		for (int j = 0; j < G.N; j++){
				//std::cout << std::setw(25) << Q[(i*G.N)+j] << std::setw(25);
		}
		//std::cout << std::endl;
	}
}

void Model::printQexp(double* Qm){

	for (int i = 0; i < (G.N); i++){
		for (int j =0; j < (G.N); j++){
			//std::cout << Qm[(i*G.N)+j] << "\t";
		}
	//std::cout << std::endl;
	}
}
