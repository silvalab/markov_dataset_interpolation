#ifndef MODEL_HPP_
#define MODEL_HPP_
#include "graph.hpp"
#include <vector>
#include <string>
#include <iostream>
#include <cstdlib>
#include <cstring>
#include <stdio.h>
#include "MarkovChannel.hpp"
#include "math.hpp"

class Model {
	private:
	int P =2; //number of voltage dependent arguments, need to change to explore other vfuncs
	int id;
	int nargs;
	
	public:
    Model(int id, int N, std::vector<int> edgelist, int root, const SimulationParameters& sim_parms);
	Model(int id, int N, int R5A, std::vector<int> edgelist, int root, const SimulationParameters& sim_parms);
	Model(int id, int N, std::vector<int> edgelist, int root);
	Model(int id, int N, std::vector<int> edgelist, int root,std::vector<double> rs, std::vector<double> rk, std::vector<double> args, const SimulationParameters& sim_parms);
    Model();
	Model(int id, int N, int R5A, std::vector<int> edgelist, int root,std::vector<double> rs, std::vector<double> rk, std::vector<double> args, const SimulationParameters& sim_parms);
	Model(const Model& m);
	//Model(Model&&) = default;

   
    Graph G;
	
	std::vector<double> rs;
	std::vector<double> rk;
	std::vector<double> vars;
    std::vector<int> C;
	std::vector<int> F;
    std::vector<double> r_vec;
	std::vector<double> s;
    std::vector<double> args;
	std::vector<double> Q;
    
	int n_states() {return G.N;};
    int n_edges() {return G.E;};
	int get_P() {return P;}
	int get_id() {return id;}
    double cost;
	void sobol(Math& math_params,SimulationParameters& sim_parms);
	std::vector<int> in_bounds_rates();
	double mot(double vm);
	double sumopen_states(const std::vector<double>& y) const;
	std::vector<int> inactivated_states;
	std::vector<int> find_inactivated();
	double sumopen_inactivated_states(const std::vector<double>& y) const;
	void transition_matrix(double vm);
	void rate_vector();
	void initial_state(double vm);
	void initial_state_R5A(double vm);
	std::vector<double> initial_state_temp(double vm);
	void vfunc(double vm);
	void print_Q(); 
	void printQexp(double*);
	Model perturb(Math& math_params, const SimulationParameters& sim_parms);
	void reset(Math& math_params,double scale_fac);
	friend std::ostream& operator<<(std::ostream& os, Model& m);
	int R5A = 0;
	std::vector<int> missing;
	void find_missing(std::vector<int> edgelist,int N);
  };


  
  class HH_MM{
	  
	  public:
	  Model HH;
	  //Model HH2;
	  Model MM;
	  HH_MM();
	  HH_MM(Model HH, Model MM):HH(HH), MM(MM){}
	  HH_MM(const HH_MM& m);
	  friend std::ostream& operator<<(std::ostream& os, HH_MM& m);
	  
	  double cost = 0;
	  
  };

  



#endif
