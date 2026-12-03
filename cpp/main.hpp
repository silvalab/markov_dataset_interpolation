#ifdef __cplusplus
extern "C" double cost_custom_model(int id, int num_states, int num_edges, int * edges, int root, double * params, bool save_output, bool use_scratch, const char* scratch_location);
extern "C" double validation_cost_custom_model(int id, int num_states, int num_edges, int * edges, int root, double * params, bool save_output, bool use_scratch, const char* scratch_location);
extern "C" int num_model_params(int id, int num_states, int num_edges, int * edges, int root);
extern "C" double dropout_cost_custom_model(int id, int num_states, int num_edges, int * edges, int root, double * params, bool save_output, bool use_scratch, const char* scratch_location);
extern "C" double manual_drop_cost_custom_model(int id, int num_states, int num_edges, int * edges, int root, double * params, int * n_drops, int * reversed_locations, bool save_output);
extern "C" double stiffness_penalty(int id, int num_states, int num_edges, int * edges, int root, double * params, bool save_output, bool use_scratch, const char* scratch_location);
extern "C" double cost_with_sim_outputs(int id, int num_states, int num_edges, int* edges, int root, double* params, bool use_scratch, const char* scratch_location, double** sim_data, int** metadata, double** proto_costs, char** names_buf, int* names_buf_len, int* n_protocols, double** state_data, int** state_metadata);
extern "C" double validation_cost_with_sim_outputs(int id, int num_states, int num_edges, int* edges, int root, double* params, bool use_scratch, const char* scratch_location, double** sim_data, int** metadata, double** proto_costs, char** names_buf, int* names_buf_len, int* n_protocols, double** state_data, int** state_metadata);
extern "C" void free_sim_outputs(double* sim_data, int* metadata, double* proto_costs, char* names_buf, double* state_data, int* state_metadata);
extern "C" void batch_init(const char* protocols_path, const char* solver_path);
extern "C" void batch_cost(int id, int num_states, int num_edges, int* edges, int root, double* all_params, int num_solutions, int params_per_solution, double* results, int num_threads);
extern "C" void batch_cleanup();
#else
double cost_custom_model(int id, int num_states, int num_edges, int * edges, int root, double * params, bool save_output, bool use_scratch, const char* scratch_location);
double validation_cost_custom_model(int id, int num_states, int num_edges, int * edges, int root, double * params, bool save_output, bool use_scratch, const char* scratch_location);
int num_model_params(int id, int num_states, int num_edges, int * edges, int root);
double dropout_cost_custom_model(int id, int num_states, int num_edges, int * edges, int root, double * params, bool save_output, bool use_scratch, const char* scratch_location);
double manual_drop_cost_custom_model(int id, int num_states, int num_edges, int * edges, int root, double * params, int * n_drops, int * reversed_locations, bool save_output);
double stiffness_penalty(int id, int num_states, int num_edges, int * edges, int root, double * params, bool save_output, bool use_scratch, const char* scratch_location);
double cost_with_sim_outputs(int id, int num_states, int num_edges, int* edges, int root, double* params, bool use_scratch, const char* scratch_location, double** sim_data, int** metadata, double** proto_costs, char** names_buf, int* names_buf_len, int* n_protocols, double** state_data, int** state_metadata);
double validation_cost_with_sim_outputs(int id, int num_states, int num_edges, int* edges, int root, double* params, bool use_scratch, const char* scratch_location, double** sim_data, int** metadata, double** proto_costs, char** names_buf, int* names_buf_len, int* n_protocols, double** state_data, int** state_metadata);
void free_sim_outputs(double* sim_data, int* metadata, double* proto_costs, char* names_buf, double* state_data, int* state_metadata);
void batch_init(const char* protocols_path, const char* solver_path);
void batch_cost(int id, int num_states, int num_edges, int* edges, int root, double* all_params, int num_solutions, int params_per_solution, double* results, int num_threads);
void batch_cleanup();
#endif