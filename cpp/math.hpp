#ifndef MATH_HPP_
#define MATH_HPP_

#include <fstream>
#include <iostream>
#include <random>
#include <algorithm>
#include <iterator>
#include <cassert>
#include <vector>
#include <cstdlib>
//#include "gsl/gsl_qrng.h"
#include <string>
#include <cblas.h>
#include <cmath>
#include "modified_sobol.hpp"
#include <math.h>

class Math {
private:
	int random_counter_uni_real;
	int sobol_indx;
	int dim;
	char* dir_num_file;
	std::mt19937 mt_uni_real;
public:
	Math() {};
	Math(int dim,char* dir_num_file);
	Math(int counter, int sobol_indx, int dim, char* dir_num_file);
	void norm_dist(std::vector<double>& r,double mu, double sigma); 
	void uni_dist(std::vector<double>& r);
	double uni_dist();
	int uni_dist(int lb, int ub);
	double uni_dist(double lb, double ub);
	double norm_dist();
	void shuffle(std::vector<int>&);
	std::vector<double> sobol();
	int get_sobol_indx() {return sobol_indx;}
	int get_random_counter_uni_real() {return random_counter_uni_real;}
	int get_dim() {return dim;}
};

#endif