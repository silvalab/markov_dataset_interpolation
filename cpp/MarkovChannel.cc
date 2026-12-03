#include "MarkovChannel.hpp"
#include <sstream>
#include <stdlib.h>
#include <limits.h>
#include <cstdlib>
#include <cerrno>
#include <cctype>
#include <cmath>
#include "helper.hpp"

std::string proto_parse(std::string line){
	int pos = line.find(":");
	int i = 0;
	while(std::isspace(line[i])) i++;
	std::string parsed = line.substr(i,pos-i);
	return parsed;
	
}

// Returns the key of a `key: value` line, or "" if the line is not one.
// Used to read prototxt headers by key rather than by position.
std::string header_key(std::string line){
	std::size_t pos = line.find(":");
	if (pos == std::string::npos) return "";
	std::size_t i = 0;
	while (i < pos && std::isspace(line[i])) i++;
	std::size_t end = pos;
	while (end > i && std::isspace(line[end-1])) end--;
	if (end == i) return "";
	for (std::size_t j = i; j < end; j++){
		if (!std::isalnum(line[j]) && line[j] != '_') return "";
	}
	return line.substr(i, end-i);
}

// Parses the whole trimmed value as a number, or aborts naming the file and
// key. atoi/atof return 0 on garbage, so `FLAG: O` used to select the FLAG 0
// branch and `erev: 6O` used to mean 0 mV, both without a word of complaint.
// The trailing-whitespace skip is required, not cosmetic: var_parse leaves a
// trailing \r on a CRLF checkout, and without it every prototxt would abort.
static double header_num(const std::string& path, const std::string& key,
                         const std::string& value){
	const char* s = value.c_str();
	char* end = nullptr;
	errno = 0;
	double v = std::strtod(s, &end);
	while (end && std::isspace((unsigned char)*end)) end++;
	if (end == s || (end && *end != '\0') || errno == ERANGE){
		std::cerr << "prototxt " << path << ": key '" << key
		          << "' has a non-numeric value: '" << value << "'" << std::endl;
		exit(1);
	}
	return v;
}

std::string var_parse(std::string line){
	int pos = line.find(":");
	pos++;
	while(std::isspace(line[pos])) pos++;
	auto parsed = line.substr(pos);
	return parsed;
}


std::string populate_var(std::ifstream& txtfile,std::string line){
	std::getline(txtfile, line);
	std::string parsed = var_parse(line);
	return parsed;
}



StepType string2StepType(std::string line){
												//NONE,PEAK,TAU,TRACE,MIN,TAUD,TAUDD,LATEINA
	std::vector<std::pair<std::string, StepType>> pairs={{ "NONE", NONE}, { "PEAK", PEAK }, 
	{ "TAU", TAU } , {"TRACE", TRACE}, {"MIN", MIN}, {"TAUD", TAUD}, {"TAUDD", TAUDD}, {"LATEINA", LATEINA},
	{"MOT", MOT},{"MAXPO",MAXPO}, {"FLUOR_Act", FLUOR_Act}, {"FLUOR_Deact", FLUOR_Deact},{"SUMOPEN", SUMOPEN}, {"KCURRENT", KCURRENT},{"TRACE_SAVE", TRACE_SAVE},{"KNORMALIZE", KNORMALIZE}}; //look up mapping
	
	for (int i = 0; i < pairs.size(); i++){

		if (pairs[i].first == line){
			
			return pairs[i].second;
		}
		
	}	
	//std::cout << "Warning StepType not converted!" << std::endl;
	return pairs[0].second;
}

SimulationParameters::SimulationParameters(std::ifstream& txtfile){
	
	std::string line;
	if (txtfile.is_open()){
		
		this->init_mu = atof(populate_var(txtfile,line).c_str());
		
		this->init_std = atof(populate_var(txtfile,line).c_str());
		
		this->mut_prob = atof(populate_var(txtfile,line).c_str());
			
		this->update_mu_rates = atof(populate_var(txtfile,line).c_str());
		
		this->update_std_rates = atof(populate_var(txtfile,line).c_str());
		
		this->update_mu_args = atof(populate_var(txtfile,line).c_str());
		
		this->update_std_args = atof(populate_var(txtfile,line).c_str());
		
		this->gamma = atof(populate_var(txtfile,line).c_str());
			
		this->t0 = atof(populate_var(txtfile,line).c_str());
		
		this->rate_min = atof(populate_var(txtfile,line).c_str());
		
		this->rate_max = atof(populate_var(txtfile,line).c_str());
		
		this->arg_min = atof(populate_var(txtfile,line).c_str());
		
		this->arg_max = atof(populate_var(txtfile,line).c_str());
		
		this->k_max = atoi(populate_var(txtfile,line).c_str());
			
		this->step = atoi(populate_var(txtfile,line).c_str());
			
		this->display = atoi(populate_var(txtfile,line).c_str());
			
		this->n_chains = atoi(populate_var(txtfile,line).c_str());
			
		this->restart = atoi(populate_var(txtfile,line).c_str()); 
		
		this->AWS_S3_path = populate_var(txtfile,line);
		
		this->snapshot = atoi(populate_var(txtfile,line).c_str()); 
				
		
	}
}


ProtocolStep ProtocolParameter::get_step(std::ifstream& prototxt){
	has_dt = 0;
	has_vm = 0;
	has_dt_vm = 0;
	has_extra_args = 0;
	has_stepsize = 0;
	//first place is dt, second vm,third both dt and vm,fourth extra_args,5th stepsize  
	std::vector<double> args_storage;
	double dt, vm,stepsize;
	//stepsize = 0.05;
	StepType stype;
	std::string line;
	// The getline is the loop condition: at EOF it fails and clears line, so a
	// block missing its '}' used to spin here forever, silently.
	while(std::getline(prototxt, line) && line.compare(0,1,"}") != 0){
		std::string parsed = proto_parse(line); //need to get rid of white space for flexibility here
		//std::cout << parsed << std::endl;
		if(parsed == "dt"){ //dt and vm needs to be provided for Main Step storage
		
			dt = atof((var_parse(line)).c_str());	
			//indicator[0]++;
			has_dt = 1;
		}
		else if(parsed == "vm"){ //dt and vm needs to be provided

			vm = atof((var_parse(line)).c_str());	
			//std::cout << "vm" << vm << std::endl;
			//indicator[1]++;
			has_vm = 1;
		}
		else if(parsed == "stype"){ //required
		
			std::string parsed_step = var_parse(line);
			stype = string2StepType(parsed_step);
		}
		else if (parsed == "stepsize") { //optinal but default is defined in class
		
			stepsize = atof((var_parse(line)).c_str());
			has_stepsize = 1;
		}
	}
	if (!prototxt){
		std::cerr << "prototxt: unterminated step block (EOF before '}')" << std::endl;
		exit(1);
	}

	if(has_stepsize) return ProtocolStep(dt,stepsize,stype,vm);

	else return ProtocolStep(dt,stype,vm);
	
			
	
}


ProtocolParameter::ProtocolParameter(std::string prototxt_path){
	
	std::ifstream prototxt;
	prototxt.open(prototxt_path);
	std::string line;
	
	int i = prototxt_path.length()-1;
	while (prototxt_path[i] != '/') i--;
	std::string pth = prototxt_path.substr(0, i+1);
	
	//extract base path
	if (prototxt.is_open()){
		// The header is read by key, not by position. Reading it positionally
		// meant a missing or reordered field shifted every later field
		// silently -- v0, normalize, FLAG, weight and has_validation are all
		// numeric, so the run looked valid. Consume lines only while they
		// parse as `key: value`, and leave the first line that does not
		// (blank line, or `step {` in files written without one) unread for
		// the step scanner below.
		//
		// Unknown keys are ignored rather than fatal, so adding a new
		// optional key is safe for any binary built at or after this change.
		// It is NOT safe for older ones: every binary predating this keyed
		// parser reads the header positionally, consuming exactly 8 lines (7
		// populate_var calls plus a bare getline that discards the 8th), and
		// cannot ignore anything. The cluster checkout lags this repo, so the
		// convention is to APPEND a new header key as the LAST header line --
		// that is the one an old positional reader throws away, and anything
		// inserted above it shifts every field the old reader sees.
		// Duplicate keys take the last value.
		bool has_name = false, has_source = false, has_v0 = false;
		bool has_normalize = false, has_FLAG = false, has_weight = false;
		this->has_validation_points = 0;   // optional; 78 *_val.prototxt omit it

		std::streampos header_pos = prototxt.tellg();
		while (std::getline(prototxt, line)){
			std::string key = header_key(line);
			if (key.empty()){
				prototxt.seekg(header_pos);
				break;
			}
			std::string value = var_parse(line);
			if      (key == "name")           { this->name = value;                        has_name = true; }
			else if (key == "source")         { this->source = value;                      has_source = true; }
			else if (key == "v0")             { this->v0 = header_num(prototxt_path, key, value);                   has_v0 = true; }
			else if (key == "normalize")      { this->normalize = (int)header_num(prototxt_path, key, value);      has_normalize = true; }
			else if (key == "FLAG")           { this->FLAG = (int)header_num(prototxt_path, key, value);           has_FLAG = true; }
			else if (key == "weight")         { this->weight = header_num(prototxt_path, key, value);              has_weight = true; }
			else if (key == "has_validation") { this->has_validation_points = (int)header_num(prototxt_path, key, value); }
			else if (key == "erev")           { this->erev = header_num(prototxt_path, key, value); }
			header_pos = prototxt.tellg();
		}

		if (!(has_name && has_source && has_v0 && has_normalize && has_FLAG && has_weight)){
			std::cerr << "prototxt " << prototxt_path << ": missing required header field(s):";
			if (!has_name)      std::cerr << " name";
			if (!has_source)    std::cerr << " source";
			if (!has_v0)        std::cerr << " v0";
			if (!has_normalize) std::cerr << " normalize";
			if (!has_FLAG)      std::cerr << " FLAG";
			if (!has_weight)    std::cerr << " weight";
			std::cerr << std::endl;
			exit(1);
		}
		
		std::ifstream data;
		std::string data_path = pth+source;
		data.open(data_path);
		//std::cout << pth+source << std::endl;
		
		if(FLAG > 0){ //data brought in matrix 
			std::getline(data, line); //voltage line
			//std::cout << line << std::endl;
			 std::istringstream iss(line);
			std::vector<double> data_col_read_in;
			double x;
			while(iss >> x) data_col_read_in.push_back(x);
			//disp(data_col_read_in);			
			int columns = data_col_read_in.size();
			//std::cout << "columns" << "\t" << columns << std::endl;
			int rows = 0;
			
			while(std::getline(data, line)){
				rows++;
				std::istringstream iss(line);
			}
			//std::cout << "rows" << "\t" << rows << std::endl; 
			data.clear();
			data.seekg(0, std::ios::beg);
			std::getline(data, line);
			//std::cout << "headers" << "\t" << line << std::endl;
			data_m = new Matrix(rows,columns,0);
			data_m_eigen = MatrixXd::Zero(rows,columns);
			//std:: cout << (*data_m) << std::endl;
			//data_m.populate_Matrix(rows,columns,0); 
			for(int j = 0; j < rows; j++){
				//std::cout << "j" << j << std::endl;
				std::getline(data, line);
				std::vector<double> line_read_in;
				std::istringstream iss(line);
				double x;  
				while(iss >> x) line_read_in.push_back(x);
				if(FLAG ==5){ //new raw activation traces with exponential sampling (time column included)
					
					for(int k = 0; k < line_read_in.size(); k++){

							if(k == 0)
							{ 
								times.push_back(line_read_in[k]);
							}
							else
							{
								(*data_m)(j,k-1) = line_read_in[k];		
								data_m_eigen(j,k-1) = line_read_in[k];	
							}
					}
					
				}
				else if(FLAG ==6 || FLAG == 7 || FLAG == 8 || FLAG == 9){ //new R5A inactivation traces with exponential sampling (time column included)
					
					for(int k = 0; k < line_read_in.size(); k++){
							if(k == 0)
							{
								times.push_back(line_read_in[k]);
							}
							else
							{
								(*data_m)(j,k-1) = line_read_in[k];			
								data_m_eigen(j,k-1) = line_read_in[k];		
							}
					}
					
				}
				else{
					for(int k = 0; k < line_read_in.size(); k++){
						//std::cout << "k" << k << "\t" << line_read_in[k] << std::endl;
						//if(k == 0) times.push_back(line_read_in[k]);
						//else
						(*data_m)(j,k) = line_read_in[k];	
						data_m_eigen(j,k) = line_read_in[k];				
					}
				}
			}
			//std::cout << "display times" << std::endl;
			//disp(times); 
			//std:: cout << (*data_m) << std::endl;
			
			 if(has_validation_points){
				
				//std::cout << "has validation points" << std::endl;
				 int i = source.length()-1;
				while (source[i] != '.') i--;
				name = source.substr(0, i);
				//std::cout << name << std::endl;
				std::string data_path = pth+name+"_val.dat";
				//std::cout << data_path << std::endl;
				std::ifstream data2;
				data2.open(data_path);
				std::string line; 
				
				std::getline(data2, line); //voltage line
				//std::cout << line << std::endl;
				std::istringstream iss(line);
				std::vector<double> data_col_read_in;
				double x;
				while(iss >> x) data_col_read_in.push_back(x);
				//disp(data_col_read_in);			
				int columns = data_col_read_in.size();
				//std::cout << "columns" << "\t" << columns << std::endl;
				int rows = 0;
				std::vector<double> times;
				while(std::getline(data2, line)){
					rows++;
					std::istringstream iss(line);
				}
				//std::cout << "rows" << "\t" << rows << std::endl;
				data2.clear();
				data2.seekg(0, std::ios::beg);
				std::getline(data2, line);
				//std::cout << "headers" << "\t" << line << std::endl;
				//data_val.populate_Matrix(rows,columns,0); 
				data_val = new Matrix(rows,columns,0);
				data_val_eigen = MatrixXd::Zero(rows,columns);
				for(int j = 0; j < rows; j++){
				//std::cout << "j" << j << std::endl;
					std::getline(data2, line);
					std::vector<double> line_read_in;
					std::istringstream iss(line);
					double x;  
					while(iss >> x) line_read_in.push_back(x);
						
						if(FLAG ==6 ||FLAG ==9){ //new R5A inactivation traces with exponential sampling (time column included)
						
							for(int k = 0; k < line_read_in.size(); k++){
									if(k == 0) 
									{
										times_val.push_back(line_read_in[k]);
									}
									else
									{
										(*data_val)(j,k-1) = line_read_in[k];	
										data_val_eigen(j,k-1) = line_read_in[k];				
									}
							}
						
						}
						
						else{
							for(int k = 0; k < line_read_in.size(); k++){
								//std::cout << "k" << k << "\t" << line_read_in[k] << std::endl;
								//if(k == 0) times.push_back(line_read_in[k]);
								//else
								(*data_val)(j,k) = line_read_in[k];	
								data_val_eigen(j,k) = line_read_in[k];				
							}
						} 
				}
			   
			   data2.close();
			 
			
			
			//std::cout << "display times_val" << std::endl;
			//disp(times_val); 
			
			
			//std:: cout << (*data_val) << std::endl;
			
			
		
           std::vector<double> pulse_values;
           for(int y = 0; y < data_m->getrows(); y++){
                pulse_values.push_back((*data_m)(y,4));
           }
           for(int y = 0; y < data_val->getrows(); y++)  
           this->trace_val_indxs.push_back(find(pulse_values,((*data_val)(y,4))));
		   
			
			
			//disp(trace_val_indxs);
			//end read in data for matrices
			}
		 	std::vector<ProtocolStep> Main_storage;
			double dt = 0;
			double vm = 0;
			double stepsize = 0;
			StepType stype;  
			std::vector<double> args_storage;
			 while(std::getline(prototxt, line)){ //cycle of over prototxt files read all steps in...store main_storage steps and get the parameters for the variable step
				 if (line.compare(0,1,"M") == 0){ //in a main step need to 
					//std::cout << "M" << std::endl;
					Main_storage.push_back(get_step(prototxt));
				} 
				 else if(line.compare(0,1,"V") == 0){
					//std::cout << "V" << std::endl;
					has_dt = 0;
					has_vm = 0;
					has_dt_vm = 0;
					has_extra_args = 0;
					has_stepsize = 0;
					
					//double dt, vm,stepsize;
					// The getline is the loop condition: at EOF it fails and
					// clears line, so a block missing its '}' used to spin
					// here forever, silently.
					while(std::getline(prototxt, line) && line.compare(0,1,"}") != 0){
						std::string parsed = proto_parse(line); //need to get rid of white space for flexibility here
						if(parsed == "dt"){ //optional but either or dt or vm needs to be provided
						
							dt = atof((var_parse(line)).c_str());	
							has_dt = 1;
						}
						else if(parsed == "vm"){ //optional but either dt or vm needs to be provided

							vm = atof((var_parse(line)).c_str());	
							has_vm = 1;
						}
						else if(parsed == "stype"){ //required
						
							std::string parsed_step = var_parse(line);
							stype = string2StepType(parsed_step);
						}
						else if (parsed == "stepsize") { //optinal but default is defined in class
						
							stepsize = atof((var_parse(line)).c_str());
							has_stepsize = 1;
						}
						else{ //extra_args optional
					
							args_storage.push_back(atof((var_parse(line)).c_str()));
							has_extra_args = 1;
						}
					}
					if (!prototxt){
						std::cerr << "prototxt " << prototxt_path << ": unterminated step block (EOF before '}')" << std::endl;
						exit(1);
					}
				} 
			} 	
			//std::cout << "args_storage" << std::endl;
			//disp(args_storage);
			this->n_traces = columns; //number of voltages or activation times
			this->sweeps = columns;
			
			 if(has_validation_points){
				this->sweeps_full = columns;
				this->full_steps.resize(columns);
				if(FLAG == 1 || FLAG ==3){ //rateinact protocol 
					 for (int i= 0; i < n_traces; i++){
						 //std::cout << "i in flag 1 or 3" << std::endl;
						for(int j = 0; j < Main_storage.size(); j++){
							//std::cout << Main_storage[j] << std::endl;
							full_steps[i].push_back(Main_storage[j]);
						}
						if (has_extra_args){	
							//std::cout << "new args step put in" << std::endl;
							full_steps[i].push_back(ProtocolStep(dt,stepsize,stype,data_col_read_in[i],args_storage));
						}
						else{
							full_steps[i].push_back(ProtocolStep(dt,stepsize,stype,data_col_read_in[i]));
						}
					 }
				}
				else if(FLAG == 2){ //rateDeactTauAnalytical
					for (int i= 0; i < n_traces; i++){
						full_steps[i].push_back(ProtocolStep(data_col_read_in[i],stype,vm));
						for(int j = 0; j < Main_storage.size(); j++){
							//std::cout << Main_storage[j] << std::endl;
							full_steps[i].push_back(Main_storage[j]);
						}			
										
					 }
				}
				
				else if(FLAG == 4){ //kinetics
					for (int i= 0; i < n_traces; i++){
						full_steps[i].push_back(ProtocolStep(dt,stepsize,stype,data_col_read_in[i]));							
					 }
				}
				else if(FLAG == 5){ //newtraces
					for (int i= 0; i < n_traces; i++){
						
						/* full_steps[i].push_back(Main_storage[0]);
						full_steps[i].push_back(Main_storage[1]);
						full_steps[i].push_back(ProtocolStep(dt,stepsize,stype,data_col_read_in[i]));
						full_steps[i].push_back(Main_storage[2]);
						full_steps[i].push_back(Main_storage[3]); */
						
						
						
						
						
						/* full_steps[i].push_back(Main_storage[0]);
						full_steps[i].push_back(Main_storage[1]);
						full_steps[i].push_back(ProtocolStep(dt,stepsize,stype,data_col_read_in[i]));
						full_steps[i].push_back(Main_storage[2]);
						//full_steps[i].push_back(Main_storage[3]); */
						
						full_steps[i].push_back(ProtocolStep(dt,stepsize,stype,data_col_read_in[i]));
						full_steps[i].push_back(Main_storage[0]);
					 }
				}
				
				else if(FLAG == 6 || FLAG == 7 || FLAG == 8){ //expsampleR5A
					for (int i= 0; i < n_traces; i++){
						
						/* full_steps[i].push_back(Main_storage[0]);
						full_steps[i].push_back(Main_storage[1]);
						full_steps[i].push_back(ProtocolStep(dt,stepsize,stype,data_col_read_in[i]));
						full_steps[i].push_back(Main_storage[2]);
						full_steps[i].push_back(Main_storage[3]); */
						
						
						
						
						
						/* full_steps[i].push_back(Main_storage[0]);
						full_steps[i].push_back(Main_storage[1]);
						full_steps[i].push_back(ProtocolStep(dt,stepsize,stype,data_col_read_in[i]));
						full_steps[i].push_back(Main_storage[2]);
						//full_steps[i].push_back(Main_storage[3]); */
						full_steps[i].push_back(Main_storage[0]);
						full_steps[i].push_back(ProtocolStep(dt,stepsize,stype,data_col_read_in[i]));
						
					 }
				}
                else if(FLAG == 9){ //exp sample long deact
					for (int i= 0; i < n_traces; i++){
						
						/* full_steps[i].push_back(Main_storage[0]);
						full_steps[i].push_back(Main_storage[1]);
						full_steps[i].push_back(ProtocolStep(dt,stepsize,stype,data_col_read_in[i]));
						full_steps[i].push_back(Main_storage[2]);
						full_steps[i].push_back(Main_storage[3]); */
						
						
						
						
						
						/* full_steps[i].push_back(Main_storage[0]);
						full_steps[i].push_back(Main_storage[1]);
						full_steps[i].push_back(ProtocolStep(dt,stepsize,stype,data_col_read_in[i]));
						full_steps[i].push_back(Main_storage[2]);
						//full_steps[i].push_back(Main_storage[3]); */
						
						full_steps[i].push_back(ProtocolStep(data_col_read_in[i],stepsize,stype,vm));
                        full_steps[i].push_back(Main_storage[0]);
					 }
				}
				else{
					//std::cout << "WARNING: protocol unknown to create step vector" << std::endl;
				}
			} 	
			
			else{
				steps.resize(columns);	
				if(FLAG == 1){ //rateinact protocol 
					 for (int i= 0; i < n_traces; i++){
						 //std::cout << i << std::endl;
						for(int j = 0; j < Main_storage.size(); j++){
							//std::cout << Main_storage[j] << std::endl;
							steps[i].push_back(Main_storage[j]);
						}			
						steps[i].push_back(ProtocolStep(dt,stepsize,stype,data_col_read_in[i]));				
					 }
				}
				else if(FLAG == 2){ //rateDeactTauAnalytical
					for (int i= 0; i < n_traces; i++){
						steps[i].push_back(ProtocolStep(data_col_read_in[i],stype,vm));
						for(int j = 0; j < Main_storage.size(); j++){
							//std::cout << Main_storage[j] << std::endl;
							steps[i].push_back(Main_storage[j]);
						}			
										
					 }
				}
				else if(FLAG == 4){ //kinetics
				this->full_steps.resize(columns);
					for (int i= 0; i < n_traces; i++){
						full_steps[i].push_back(ProtocolStep(dt,stepsize,stype,data_col_read_in[i]));
						steps[i].push_back(ProtocolStep(dt,stepsize,stype,data_col_read_in[i]));							
					 }
				}
				else if(FLAG == 5){ //kinetics
				this->full_steps.resize(columns);
					for (int i= 0; i < n_traces; i++){
						 //full_steps[i].push_back(Main_storage[0]);
						//full_steps[i].push_back(Main_storage[1]);
						full_steps[i].push_back(ProtocolStep(dt,stepsize,stype,data_col_read_in[i]));
						full_steps[i].push_back(Main_storage[0]);
						//full_steps[i].push_back(Main_storage[3]); 
						
						steps[i].push_back(ProtocolStep(dt,stepsize,stype,data_col_read_in[i]));
						steps[i].push_back(Main_storage[0]);	
						
						/* full_steps[i].push_back(Main_storage[0]);
						full_steps[i].push_back(Main_storage[1]);
						full_steps[i].push_back(ProtocolStep(dt,stepsize,stype,data_col_read_in[i]));
						full_steps[i].push_back(Main_storage[2]);
						full_steps[i].push_back(Main_storage[3]);
						
						
						steps[i].push_back(Main_storage[0]);
						steps[i].push_back(Main_storage[1]);
						steps[i].push_back(ProtocolStep(dt,stepsize,stype,data_col_read_in[i]));
						steps[i].push_back(Main_storage[2]);
						steps[i].push_back(Main_storage[3]); */

											
					 }
				}
				else if(FLAG == 6 || FLAG == 7 || FLAG == 8){ //R5A inactivatoin exp samples
					for (int i= 0; i < n_traces; i++){
						
						/* full_steps[i].push_back(Main_storage[0]);
						full_steps[i].push_back(Main_storage[1]);
						full_steps[i].push_back(ProtocolStep(dt,stepsize,stype,data_col_read_in[i]));
						full_steps[i].push_back(Main_storage[2]);
						full_steps[i].push_back(Main_storage[3]); */
						
						
						steps[i].push_back(Main_storage[0]);
						steps[i].push_back(ProtocolStep(dt,stepsize,stype,data_col_read_in[i]));
						
						
						/* full_steps[i].push_back(Main_storage[0]);
						full_steps[i].push_back(Main_storage[1]);
						full_steps[i].push_back(ProtocolStep(dt,stepsize,stype,data_col_read_in[i]));
						full_steps[i].push_back(Main_storage[2]);
						//full_steps[i].push_back(Main_storage[3]); */
						full_steps[i].push_back(Main_storage[0]);
						full_steps[i].push_back(ProtocolStep(dt,stepsize,stype,data_col_read_in[i]));
						
					 }
				}
                else if(FLAG == 9){ //exp sample long deact
					for (int i= 0; i < n_traces; i++){
						
						/* full_steps[i].push_back(Main_storage[0]);
						full_steps[i].push_back(Main_storage[1]);
						full_steps[i].push_back(ProtocolStep(dt,stepsize,stype,data_col_read_in[i]));
						full_steps[i].push_back(Main_storage[2]);
						full_steps[i].push_back(Main_storage[3]); */
						
						
						steps[i].push_back(Main_storage[0]);
						steps[i].push_back(ProtocolStep(dt,stepsize,stype,data_col_read_in[i]));
						
						
						/* full_steps[i].push_back(Main_storage[0]);
						full_steps[i].push_back(Main_storage[1]);
						full_steps[i].push_back(ProtocolStep(dt,stepsize,stype,data_col_read_in[i]));
						full_steps[i].push_back(Main_storage[2]);
						//full_steps[i].push_back(Main_storage[3]); */
                        full_steps[i].push_back(ProtocolStep(data_col_read_in[i],stepsize,stype,vm));
						full_steps[i].push_back(Main_storage[0]);
						
						
					 }
				}
				else{
					//std::cout << "WARNING: protocol unknown to create step vector" << std::endl;
				}
			} 
		} //end routine if protocol has a flag
 		else{
			while(std::getline(data, line)){
				//std::cout << line << std::endl;
				std::istringstream iss(line);
				std::vector<double> v_read;
				double x;
				while(iss >> x) v_read.push_back(x);
				if(v_read.size() == 3){ //SEM included
					this->vars.push_back(v_read[0]);
					this->data.push_back(v_read[1]); 
					this->SE.push_back(v_read[2]);
				}
				else if(v_read.size() == 2){
					this->vars.push_back(v_read[0]);
					this->data.push_back(v_read[1]); 
					this->SE.push_back(0);
				}
				else{
					
					//std::cout << "Error: data not read in" << std::endl;
				}
			}
			
			 if(has_validation_points){
				
				
				int i = source.length()-1;
				while (source[i] != '.') i--;
				name = source.substr(0, i);
				//std::cout << name << std::endl;
				std::string data_path = pth+name+"_val.dat";
				//std::cout << data_path << std::endl;
				std::ifstream data2;
				data2.open(data_path);
				std::string line;
				this->full_vars = this->vars;
				this->full_data = this->data;
				this->full_SE = this->SE;
				//populate full_data,full_vars,full_SE
				while(std::getline(data2, line)){
					
					//std::cout << line << std::endl;
					std::istringstream iss(line);
					std::vector<double> v_read;
					double x;
					while(iss >> x) v_read.push_back(x);
					if(v_read.size() == 3){ //SEM included
						this->full_vars.push_back(v_read[0]);
						this->full_data.push_back(v_read[1]); 
						this->full_SE.push_back(v_read[2]);
					}
					else if(v_read.size() == 2){
						this->full_vars.push_back(v_read[0]);
						this->full_data.push_back(v_read[1]); 
						this->full_SE.push_back(0);
					}
					else{
						
						//std::cout << "Error: full data not read in" << std::endl;
					}
				}
				data2.close();
				
			}
			
			
			if(has_validation_points){
				this->n_traces_full = full_data.size();
				//std::cout << "n_traces_full" << n_traces_full << std::endl;
			}
			
				
			this->n_traces = this->data.size();
			//std::cout << "n_traces" << n_traces << std::endl;


			// The peak invariant below is a property of the PROTOCOL, but
			// `stype` is scoped to one step block and every block
			// reassigns has_vm.  Carry the last block's values out so the
			// check can run once, against the same block the `sweeps`
			// assignment uses.
			StepType last_stype = NONE;
			int last_has_vm = 0;
			int last_has_dt = 0;
			int n_step_blocks = 0;
			while(std::getline(prototxt, line)){
				if (line.compare(0,1,"s") == 0){ // we are in a step, either dt or vm is not given
					has_dt = 0;
					has_vm = 0;
					has_dt_vm = 0;
					has_extra_args = 0;
					has_stepsize = 0;
					//first place is dt, second vm,third both dt and vm,fourth extra_args,5th stepsize  
					std::vector<double> args_storage;
					// Initialized, not just declared: the step builder below
					// reads `vm` on the dt-from-vars branches and `dt` on the
					// vm-from-vars branches, i.e. on paths where the parse loop
					// never assigned the one it reads.  Zero is a wrong-but-
					// deterministic voltage rather than a stack value.
					double dt = 0, vm = 0, stepsize = 0;
					//stepsize = 0.05;
					StepType stype;
					// The getline is the loop condition: at EOF it fails and
					// clears line, so a block missing its '}' used to spin
					// here forever, silently.
					while(std::getline(prototxt, line) && line.compare(0,1,"}") != 0){
						std::string parsed = proto_parse(line); //need to get rid of white space for flexibility here
						//std::cout << parsed << std::endl;
						if(parsed == "dt"){ //optional but either or dt or vm needs to be provided
						
							dt = atof((var_parse(line)).c_str());	
							//indicator[0]++;
							has_dt = 1;
						}
						else if(parsed == "vm"){ //optional but either dt or vm needs to be provided

							vm = atof((var_parse(line)).c_str());	
							//std::cout << "vm" << vm << std::endl;
							//indicator[1]++;
							has_vm = 1;
						}
						else if(parsed == "stype"){ //required
						
							std::string parsed_step = var_parse(line);
							stype = string2StepType(parsed_step);
						}
						else if (parsed == "stepsize") { //optinal but default is defined in class
						
							stepsize = atof((var_parse(line)).c_str());
							has_stepsize = 1;
						}
						else if (parsed == "extra_args") {
							// Positional extra args.  Order matters: cost.cc
							// indexes extra_args[0] and [1] directly (see the
							// TAU branch, which gates on size() == 2).
							args_storage.push_back(atof((var_parse(line)).c_str()));
							has_extra_args = 1;
						}
						else if (!parsed.empty()) {
							// This was a catch-all that pushed ANY unrecognized
							// key's value through atof() into args_storage --
							// silently 0.0 for non-numeric text, and silently
							// changing extra_args.size(), which TAU gates its
							// objective on.  So a misspelled step key changed
							// what a protocol computed and reported nothing.
							std::cerr << "prototxt " << prototxt_path
							          << ": unrecognized step key '" << parsed
							          << "'. Recognized: dt, vm, stype, stepsize,"
							          << " extra_args." << std::endl;
							exit(1);
						}
					}
					if (!prototxt){
						std::cerr << "prototxt " << prototxt_path << ": unterminated step block (EOF before '}')" << std::endl;
						exit(1);
					}
					//std::cout << "stype" << stype << std::endl;
					last_stype = stype;
					last_has_vm = has_vm;
					last_has_dt = has_dt;
					n_step_blocks++;
					if( stype == TRACE ){
						// A vm-unset TRACE sweeps one trace per datapoint,
						// drawing each trace's vm from the .dat x column
						// (vars[i]) in the step-builder below -- that is how
						// the peak protocol (FLAG:-5) gets its test voltages.
						// A vm-set TRACE stays single, as before.
						//
						// This is a no-op for every protocol in datasets/ as
						// of this change: all 57 vm-unset TRACE protocols hold
						// exactly one data row, so data.size() == 1.
						this->sweeps = has_vm ? 1 : (int)this->data.size();
						this->steps.resize(sweeps);
						if(has_validation_points){
							// A vm-unset TRACE sweeps one trace per datapoint,
							// so its held-out unit is a whole SWEEP -- a trace
							// at one voltage -- not a point inside a trace.
							// full_vars/full_data hold the training rows first
							// and the held-out rows after, so sizing from
							// full_data.size() gives one full_steps entry per
							// row and the generic step-builder below draws each
							// entry's vm from full_vars[i].  Same form as the
							// non-TRACE branch below.
							//
							// The converse invariant after this loop rejects a
							// vm-UNSET TRACE with validation unless FLAG:-5, so
							// the multi-sweep case here is the peak protocol.
							// But a vm-SET TRACE with validation is legal and
							// reaches this body: the three ItoValidationTraces
							// WTtrace protocols are FLAG:0, vm-set, and
							// has_validation:1.  Those must stay at ONE sweep,
							// gated exactly as `sweeps` is above -- otherwise
							// full_steps holds one identical copy per data row
							// (61 for WTtrace20) and cost.cc concatenates them
							// all into `output`, scoring held-out rows against
							// samples from the wrong copy of the trace.
							//
							// trace_val_indxs is deliberately NOT built here:
							// a held-out voltage is by construction absent from
							// vars, find() returns v.size() on a miss, and no
							// negative-FLAG path in cost.cc reads the vector.
							this->sweeps_full = has_vm ? 1 : (int)this->full_data.size();
							this->full_steps.resize(sweeps_full);
						}
					}
					else{
						this->sweeps = this->data.size();
				
						this->steps.resize(sweeps);
						//std::cout << "sweeps" << sweeps << std::endl;
						if(has_validation_points){
							this->sweeps_full = full_data.size();
							this->full_steps.resize(sweeps_full);						
						}
						
					}
					//for i < sweeps create new protocolsteps with missing compnent drawn from vars
					
					if(has_validation_points){
						
						
						
						if (has_dt && has_vm) has_dt_vm =1;
						
							for (int i= 0; i < sweeps_full; i++){
							
								if(has_extra_args){ //extra arg present 
									if(has_dt_vm && has_stepsize) //dt,vm,stepsize populated
										full_steps[i].push_back(ProtocolStep(dt,stepsize,stype,vm,args_storage));
									else if(has_dt_vm) //dt vm populated but stepsize is missing (fall back on class default)
										full_steps[i].push_back(ProtocolStep(dt,stype,vm,args_storage));
									else{ //either dt or vm is missing
										if(has_dt && has_stepsize){ //dt is present, stepsize is present, import voltage
											full_steps[i].push_back(ProtocolStep(dt,stepsize,stype,this->full_vars[i],args_storage));
										}
										else if(has_dt) //only dt is present
											full_steps[i].push_back(ProtocolStep(dt,stype,this->full_vars[i],args_storage));
										else if(has_stepsize) //import dt and specify stepsize
											full_steps[i].push_back(ProtocolStep(this->full_vars[i],stepsize,stype,vm,args_storage));
										else{ //dt is missing so input from vars
											full_steps[i].push_back(ProtocolStep(this->full_vars[i],stype,vm,args_storage));
											
										}
									}
								}
								else{ // no extra args present
									if(has_dt_vm && has_stepsize) //dt,vm,stepsize populated
										full_steps[i].push_back(ProtocolStep(dt,stepsize,stype,vm));
									else if(has_dt_vm) //dt vm populated but stepsize is missing (fall back on class default)
										full_steps[i].push_back(ProtocolStep(dt,stype,vm));
									else{ //either dt or vm is missing
										if(has_dt && has_stepsize){ //dt is present, stepsize is present, import voltage
											full_steps[i].push_back(ProtocolStep(dt,stepsize,stype,this->full_vars[i]));
										}
										else if(has_dt) //only dt is present
											full_steps[i].push_back(ProtocolStep(dt,stype,this->full_vars[i]));
										else if(has_stepsize) //import dt and specify stepsize
											full_steps[i].push_back(ProtocolStep(this->full_vars[i],stepsize,stype,vm));
										else{ //dt is missing so input from vars
											full_steps[i].push_back(ProtocolStep(this->full_vars[i],stype,vm));
											
										}
									}
								}
						}
						
					}
					
					if(!has_validation_points){
						if (has_dt && has_vm) has_dt_vm = 1;
					}
					for (int i= 0; i < sweeps; i++){
						//std::cout << "hello from dta nd vm" << std::endl;
						if(has_extra_args){ //extra arg present 
							if(has_dt_vm && has_stepsize) //dt,vm,stepsize populated
									steps[i].push_back(ProtocolStep(dt,stepsize,stype,vm,args_storage));
								else if(has_dt_vm) //dt vm populated but stepsize is missing (fall back on class default)
									steps[i].push_back(ProtocolStep(dt,stype,vm,args_storage));
								else{ //either dt or vm is missing
									if(has_dt && has_stepsize){ //dt is present, stepsize is present, import voltage
										steps[i].push_back(ProtocolStep(dt,stepsize,stype,this->vars[i],args_storage));
									}
									else if(has_dt) //only dt is present
										steps[i].push_back(ProtocolStep(dt,stype,this->vars[i],args_storage));
									else if(has_stepsize) //import dt and specify stepsize
										steps[i].push_back(ProtocolStep(this->vars[i],stepsize,stype,vm,args_storage));
									else{ //dt is missing so input from vars
										steps[i].push_back(ProtocolStep(this->vars[i],stype,vm,args_storage));
										
									}
								}
						}
						else{ // no extra args present
							if(has_dt_vm && has_stepsize) //dt,vm,stepsize populated
									steps[i].push_back(ProtocolStep(dt,stepsize,stype,vm));
								else if(has_dt_vm) //dt vm populated but stepsize is missing (fall back on class default)
									steps[i].push_back(ProtocolStep(dt,stype,vm));
								else{ //either dt or vm is missing
									if(has_dt && has_stepsize){ //dt is present, stepsize is present, import voltage
										steps[i].push_back(ProtocolStep(dt,stepsize,stype,this->vars[i]));
									}
									else if(has_dt) //only dt is present
										steps[i].push_back(ProtocolStep(dt,stype,this->vars[i]));
									else if(has_stepsize) //import dt and specify stepsize
										steps[i].push_back(ProtocolStep(this->vars[i],stepsize,stype,vm));
									else{ //dt is missing so input from vars
										steps[i].push_back(ProtocolStep(this->vars[i],stype,vm));
										
									}
								}
							}
					}
				}
			}
			// Peak invariant, narrowed from upstream ADR-0019.  Checked
			// once per protocol, against the LAST step block -- the same
			// block the `sweeps` assignment above uses -- so a leading
			// conditioning step (e.g. a 10 ms stype:NONE at v0, per
			// CLAUDE.md's house convention) does not trip it.
			//
			// Forward direction, always checked: a FLAG:-5 protocol
			// MUST be a vm-unset TRACE.  With vm set, sweeps stays 1
			// and cost.cc's peak branch silently scores a single
			// trace against whatever data[0] happens to be.
			if (n_step_blocks > 0 && this->FLAG == -5
			    && !(last_stype == TRACE && !last_has_vm)) {
				std::cerr << "prototxt " << prototxt_path
				          << ": FLAG:-5 (peak) must be authored as a TRACE step"
				             " with no vm -- the test voltage comes from the"
				             " .dat V column. Got stype=" << (int)last_stype
				          << " (TRACE==" << (int)TRACE << "), has_vm="
				          << last_has_vm << ". See docs/adr/0006." << std::endl;
				exit(1);
			}
			// Same forward direction, dt half: a FLAG:-5 TRACE must set dt.
			// With stype+stepsize and no dt, the step builder above takes its
			// `has_stepsize` branch, which is the "import dt from vars" one --
			// so the .dat V column is handed to ProtocolStep as the step
			// DURATION and the voltage falls back to `vm`, which nothing on
			// that path assigned.  cost.cc reads vm straight off the step, so
			// the protocol runs, at a bogus duration and one fixed voltage.
			if (n_step_blocks > 0 && this->FLAG == -5 && !last_has_dt) {
				std::cerr << "prototxt " << prototxt_path
				          << ": FLAG:-5 (peak) must set dt on its TRACE step"
				             " -- the .dat V column supplies the voltage, so"
				             " with no dt it is read as the step duration"
				             " instead and the voltage is left unset."
				             " See docs/adr/0006." << std::endl;
				exit(1);
			}
			// Every peak T must land inside the simulated trace.  cost.cc's
			// peak_ttp_err clamps k = lround(T/stepsize) into [0, per) purely
			// so it cannot read out of bounds; a T past the end would then be
			// scored against the LAST sample and return a plausible-looking
			// residual forever.  Reject it once, here, where the prototxt path
			// is still in hand.  `per` mirrors the TRACE branch in cost.cc,
			// which emits vals[1..n_steps-1] for n_steps = ceil(dt/stepsize).
			{
				// full_data/full_steps exist only under has_validation:1; with
				// validation off they are empty and data/steps are the whole
				// protocol.  Check whichever pair the peak branch will score.
				const std::vector<double>& T_col =
					has_validation_points ? this->full_data : this->data;
				const std::vector<std::vector<ProtocolStep>>& blocks =
					has_validation_points ? this->full_steps : this->steps;
				if (n_step_blocks > 0 && this->FLAG == -5
				    && !blocks.empty() && !blocks[0].empty()) {
					const double stepsize = blocks[0].back().get_stepsize();
					const double dt_last  = blocks[0].back().get_dt();
					const long   per      = (long)std::ceil(dt_last / stepsize) - 1;
					for (size_t i = 0; i < T_col.size(); i++) {
						const long k = std::lround(T_col[i] / stepsize);
						if (k < 0 || k >= per) {
							std::cerr << "prototxt " << prototxt_path
							          << ": FLAG:-5 (peak) row " << i << " has T="
							          << T_col[i] << " ms, which maps to"
							             " sample " << k << " of " << per
							          << " (dt=" << dt_last << ", stepsize=" << stepsize
							          << "). Require 0 <= lround(T/stepsize) <"
							             " ceil(dt/stepsize)-1; raise dt or fix the"
							             " .dat. See docs/adr/0006." << std::endl;
							exit(1);
						}
					}
				}
			}
			// Converse direction, checked ONLY under validation.
			// Upstream asserts it unconditionally; this repo has 57
			// legitimate FLAG:0 vm-unset TRACE protocols (the
			// EINaTraces / ItoTraces single-row trace sets), all with
			// has_validation: 0, and an unconditional check rejects
			// every one of them.  The hazard the converse guards --
			// full_steps built as held-out whole traces and then read
			// by the generic valid-run SSE loop, out of bounds -- is
			// only reachable when validation points exist.
			if (n_step_blocks > 0 && has_validation_points
			    && last_stype == TRACE && !last_has_vm
			    && this->FLAG != -5) {
				std::cerr << "prototxt " << prototxt_path
				          << ": a vm-unset TRACE with has_validation:1 must be"
				             " FLAG:-5. A vm-unset TRACE sweeps one trace per"
				             " datapoint, so its validation rows are held-out"
				             " traces, which only the FLAG:-5 path scores."
				             " Got FLAG=" << this->FLAG
				          << ". See docs/adr/0006." << std::endl;
				exit(1);
			}
		} 
	}
	else{
		// Every member below the header is left at its in-class initializer if
		// we return here, and main.cc pushes the ProtocolParameter regardless,
		// so a typo in a .lst path used to run as a silently empty protocol.
		std::cerr << "prototxt " << prototxt_path << ": cannot be opened" << std::endl;
		exit(1);
	}
}


void SimulationParameters::print_sim_params(std::ofstream& out){
	
	out << "k_max" << "\t" << k_max << std::endl;
	out << "step" << "\t" << step << std::endl;
	out << "n_chains" << "\t" << n_chains << std::endl;
	out << "T0" << "\t" << t0 << std::endl;
	out << "gamma" << "\t" << gamma << std::endl;
	out << "mut_prob" << "\t" << mut_prob << std::endl;
	out << "update_mu_rates" << "\t" << update_mu_rates << std::endl;
	out << "update_std_rates" << "\t" << update_std_rates << std::endl;
	out << "update_mu_args" << "\t" << update_mu_args << std::endl;
	out << "init_std_args" << "\t" << update_std_args << std::endl;
	out << "display" << "\t" << display << std::endl;
	out << "snapshot" << "\t" << snapshot << std::endl;
	out << "rate_min"  << "\t" << rate_min << std::endl;
	out << "rate_max"  << "\t" << rate_max << std::endl;
	out << "arg_min"  << "\t" << arg_min << std::endl;
	out << "arg_max"  << "\t" << arg_max << std::endl;
}


std::ostream& operator<< (std::ostream &os,ProtocolStep protostep){
  os << "dt:\t" << protostep.dt << std::endl;
  os << "vm:\t" << protostep.vm << std::endl;
  os << "stepsize:\t" << protostep.stepsize << std::endl;
  
  if (protostep.extra_args.size() > 0){
	  
	  os << "extra_args:\t" << protostep.extra_args[0] << std::endl;
	  os << "extra_args:\t" << protostep.extra_args[1] << std::endl;
  }
  //{NONE,PEAK,TAU,TRACE,MIN,TAUD,TAUDD,LATEINA};

 // os << "StepType:\t" << protostep.stype << std::endl;
  switch ( protostep.stype ) {
    case 0: os << "NONE " << std::endl; break;
    case 1: os << "PEAK " << std::endl; break;
    case 2: os << "TAU  " << std::endl; break;
    case 3: os << "TRACE" << std::endl; break;
	case 4: os << "MIN" << std::endl; break;
	case 5: os << "TAUD" << std::endl; break;
	case 6: os << "TAUDD" << std::endl; break;
	case 7: os << "LATEINA" << std::endl; break;
	case 8: os << "MOT" << std::endl; break;
	case 9: os << "MAXPO" << std::endl; break;
	case 10: os << "SUMOPEN" << std::endl; break;
	case 11: os << "KCURRENT" << std::endl; break;
	case 12: os << "FLUOR_Act" << std::endl; break;
	case 13: os << "FLUOR_Deact" << std::endl; break;
	case 14: os << "TRACE_SAVE" << std::endl; break;
	case 15: os << "KNORMALIZE" << std::endl; break;
  }

  return os;
}

std::ostream& operator<<(std::ostream &os,ProtocolParameter protoparam){
	os << "name:\t" << protoparam.name << std::endl;
	os << "source:\t" << protoparam.source << std::endl;
	os << "v0:\t" << protoparam.v0 << std::endl;
	os << "normalize:\t" << protoparam.normalize << std::endl;
	os << "weight:\t" << protoparam.weight << std::endl;
	os << "has val:\t" << protoparam.has_validation_points << std::endl;
	os << "FLAG:\t" << protoparam.FLAG << std::endl;
	
	
	
	
	if(protoparam.has_validation_points){
		for (int i = 0; i < protoparam.full_steps.size(); i++){

			for (int j = 0; j < protoparam.full_steps[i].size(); j++){
				
				os << protoparam.full_steps[i][j] << std::endl;
			}

		}	
		
		
		
		for(int i = 0; i < protoparam.full_data.size(); i++){
			
			//std::cout << protoparam.full_vars[i] << "\t" << protoparam.full_data[i] << "\t" << protoparam.full_SE[i] << std::endl;
		}
		
	}
	
	else{
		for(int i = 0; i < protoparam.data.size(); i++){
			
			//std::cout << protoparam.vars[i] << "\t" << protoparam.data[i] << "\t" << protoparam.SE[i] << std::endl;
		}
		
		for (int i = 0; i < protoparam.steps.size(); i++){
			
			for (int j = 0; j < protoparam.steps[i].size(); j++){
				
				os << protoparam.steps[i][j] << std::endl;
			}

		}	
	}
	return os;
}


