#include "model.hpp"
#include "cost.hpp"
#include "main.hpp"
#include <chrono>
#include <cstring>
#include <omp.h>
#include <cassert>
#include <cstdio>
#include <cstdlib>

using namespace std;

std::default_random_engine generator(std::chrono::steady_clock::now().time_since_epoch().count());

std::string home_directory = "/storage1/fs1/jonsilva/Active/meschoening/markov_spaces/";

// Batch evaluation cache
static bool                           batch_initialized = false;
static std::vector<ProtocolParameter> batch_protos;

int twod_index(int d1, int d2, int csize)
{
    return d1*csize+d2;
}

//direct pull from kate's code
void load_protocols(char *protolst, std::vector<ProtocolParameter>& ps) {
  char datapath[PATH_MAX+1]; //char array for the path of list file, need to include limits for PATH_MAX
  realpath(protolst, datapath); //retrieve directory path from protolst store in datapath
  std::ifstream protofile; //start an import file stream on list file
  protofile.open(protolst);

  std::string p1(datapath);

  int i = p1.size() - 1;
  while (p1[i] != '/') i--; //remove the .lst name to get ready to append protocol names

  std::string pth = p1.substr(0, i+1); //retrieve the home directory sequence common to al protocols
  std::string line;
  std::string proto_file;
  while ( protofile >> line ) { //now cycle through protcols in the list and import
    //std::cout << pth+line << std::endl;
    proto_file = pth + line;
	//ProtocolParameter p(proto_file);
	ps.push_back(ProtocolParameter(proto_file));
    //ProtocolParameter(proto_file);
   //ps.push_back(p);
	}
}

// Resolves the legacy solver.txt and protocolsWT.lst paths used when batch_init
// has not populated batch_protos. Centralizes the use_scratch / scratch_location
// fallback logic that was previously duplicated across every cost entry point.
static void resolve_legacy_paths(bool use_scratch,
                                 const char* scratch_location,
                                 std::string& solver_loc,
                                 std::string& protocols_loc)
{
    if (use_scratch) {
        std::string location;
        if (scratch_location != nullptr && std::strlen(scratch_location) > 0) {
            location = std::string(scratch_location);
        } else {
            location = "/scratch/meschoening.markovtrainer";
        }
        solver_loc = location + "/solver.txt";
        protocols_loc = location + "/EINaDataset/protocolsWT.lst";
    } else {
        solver_loc = "/home/e.schoening/markov_stochastic_objective/cpp/solver.txt";
        protocols_loc = "/home/e.schoening/markov_stochastic_objective/datasets/EINaDataset/protocolsWT.lst";
    }
}

//Implements stochasticity by omitting set percent of training datapoints from objective

void train_dropout(std::vector<ProtocolParameter>& ps) {
    //grab each protocol, except peak

    for(ProtocolParameter &proto : ps) {
        if(proto.FLAG >= 0) //time to peak has negative flag
        {
            double num_points = proto.vars.size();
            double num_drops = ceil(num_points*0.1);
            

            //std::cout << "Dropping " << num_drops << "points\n";

            for(int i=0; i<num_drops; i++)
            {
                double curr_num_points = proto.vars.size();

                std::uniform_int_distribution<int> dist(0,curr_num_points-1);

                int pt_to_drop = dist(generator);
                //std::cout << i << ":" << pt_to_drop << "\n";

                proto.vars.erase(proto.vars.begin()+pt_to_drop);
                proto.data.erase(proto.data.begin()+pt_to_drop);
                proto.SE.erase(proto.SE.begin()+pt_to_drop);
                proto.steps.erase(proto.steps.begin()+pt_to_drop);

                proto.sweeps--;
                proto.sweeps_full--;
                proto.n_traces--;
                proto.n_traces_full--;
            }
        }
    }
}

//Drops out training points as specified in first array.
//First 2 entries are dropoouts for GV
//Next 4 entries - SSI
//Next 2 entries - TAU
//final 4 entried - Rec
//
//Args: n_drops - array with each element containing the number of pts to be dropped in each protocol
//      locations - indices to be removed. in groups of n_drops[i] entries per protocol. Descending from max index to min
void external_dropout(int * n_drops, int * reversed_locations, std::vector<ProtocolParameter>& ps)
{
    int iterator = 0;
    for(int i=0; i<4; i++) //loop through each of the first four protocols. 5th protocol is tt-peak
    {
        //std::cout << "Starting dropout for protocol " << i << "\n";
        for(int j=0; j<n_drops[i]; j++)
        {
            //std::cout << "Dropping " << reversed_locations[iterator] << "\n";
            ps[i].vars.erase(ps[i].vars.begin()+reversed_locations[iterator]);
            ps[i].data.erase(ps[i].data.begin()+reversed_locations[iterator]);
            ps[i].SE.erase(ps[i].SE.begin()+reversed_locations[iterator]);
            ps[i].steps.erase(ps[i].steps.begin()+reversed_locations[iterator]);

            ps[i].full_vars.erase(ps[i].full_vars.begin()+reversed_locations[iterator]);
            ps[i].full_data.erase(ps[i].full_data.begin()+reversed_locations[iterator]);
            ps[i].full_SE.erase(ps[i].full_SE.begin()+reversed_locations[iterator]);
            ps[i].full_steps.erase(ps[i].full_steps.begin()+reversed_locations[iterator]);
            ps[i].sweeps--;
            ps[i].sweeps_full--;
            ps[i].n_traces--;
            ps[i].n_traces_full--;
            iterator++;
        }
    }
}

void print_vector(std::vector<double>& vector)
{
    for(double& number: vector)
    {
        std::cout << number << " ";
    }
    std::cout << "\n";
}

int num_model_params(int id, int num_states, int num_edges, int * edges, int root)
{
    vector<int> model_edges;
    for(int i=0; i<num_edges*2; i++)
    {
        model_edges.push_back(edges[i]);
    }

    Model model(id,num_states,model_edges,root);

    //double check correct number of edges inserted into model
    // std::cout << "test" << '\n';
    // std::cout << model.G.edge_pairs.size();

    int total_params = model.rs.size()+model.rk.size()+model.args.size();
    return total_params;
}

// double * multi_cost_custom_model(int id, int num_states, int num_edges, int * edges, int root, int num_costs, double * params)
// {
//     std::ifstream sim_txt("/home/e.schoening/markov_spaces_home/cpp/solver.txt");
//     SimulationParameters sim_params(sim_txt);
//     vector<ProtocolParameter> protos;
//     //load_protocols("/home/e.schoening/markov_spaces_home/py/INaHEKDataset/protocolsWT.lst",protos);
//     //load_protocols("/home/e.schoening/markov_spaces_home/py/ItoDataset/protocolsWT.lst",protos);
//     //load_protocols("/home/e.schoening/markov_spaces_home/py/JINaDataset/protocolsWT.lst",protos);
//     load_protocols("/home/e.schoening/markov_spaces_home/py/EINaDataset/protocolsWT.lst",protos);
//     //load_protocols("/storage1/fs1/jonsilva/Active/meschoening/markov_spaces/py/Data/protocolsWT.lst",protos);

//     vector<int> model_edges;
//     for(int i=0; i<num_edges*2; i++)
//     {
//         model_edges.push_back(edges[i]);
//     }

//     Model model(id,num_states,model_edges,root);

//     int total_params = model.rs.size()+model.rk.size()+model.args.size();
//     //cout << total_params;
//     double * output_costs = new double[num_costs];

//     for(int i=0; i<num_costs; i++)
//     {
//         for(int j=0; j<total_params; j++)
//         {
//             int index = twod_index(i,j,total_params);
//             if(j<model.rs.size())
//             {
//                 model.rs[j]=params[index];
//             }
//             else if(j<model.rs.size()+model.rk.size())
//             {
//                 model.rk[j-model.rs.size()]=params[index];
//             }
//             else
//             {
//                 model.args[j-(model.rs.size()+model.rk.size())]=params[index];
//             }
//         }
//         double temp_cost = cost_main(model,protos,false);
//         if(temp_cost > 0)
//         {
//             output_costs[i]=temp_cost;
//         }
//         else{
//             output_costs[i]=500000000;
//         }
//     }
//     return output_costs;
// }

double manual_drop_cost_custom_model(int id, int num_states, int num_edges, int * edges, int root, double * params, int * n_drops, int * reversed_locations, bool save_output)
{
        //DROPOUT IS NOW SET TO 20%
    vector<ProtocolParameter> protos;

    //For RIS train data handling
    //load_protocols("/home/e.schoening/markov_spaces_home/py/EINaDataset/protocolsWT.lst",protos);
    //std::ifstream sim_txt("/home/e.schoening/markov_spaces_home/cpp/solver.txt");

    //For McKelvey Cluster train data handling
    std::string location = "/scratch/meschoening.markovtrainer";
    std::string loc_with_id = location + std::to_string(id);
    std::string solver_loc = loc_with_id + "/solver.txt";
    std::string protocols_loc = loc_with_id + "/EINaDataset/protocolsWT.lst";

    //convert to writable array of chars :(
    char* c_solver_loc = new char[solver_loc.length() +1];
    std::strcpy(c_solver_loc,solver_loc.c_str());

    char* c_protocols_loc = new char[protocols_loc.length() + 1];
    std::strcpy(c_protocols_loc,protocols_loc.c_str());

    //shove dynamically created paths into solver
    std::ifstream sim_txt(c_solver_loc);
    load_protocols(c_protocols_loc,protos);

    //dropout selected training points
    external_dropout(n_drops,reversed_locations,protos);

    SimulationParameters sim_params(sim_txt);

    vector<int> model_edges;
    for(int i=0; i<num_edges*2; i++)
    {
        model_edges.push_back(edges[i]);
    }

    Model model(id,num_states,model_edges,root);

    int total_params = model.rs.size()+model.rk.size()+model.args.size();
    //cout << total_params;
    for(int i=0; i<total_params; i++)
    {
        if(i<model.rs.size())
        {
            model.rs[i]=params[i];
        }
        else if(i<model.rs.size()+model.rk.size())
        {
            model.rk[i-model.rs.size()]=params[i];
        }
        else
        {
            model.args[i-(model.rs.size()+model.rk.size())]=params[i];
        }
    }

    double output = cost_main(model,protos,save_output);

    //delete[] c_solver_loc;
    //delete[] c_protocols_loc;

    return 0; //not implemented for now
}

//Dropout setup guide:
//n_drops = size 4 array, sum of all entries is size of reversed_locations
double dropout_cost_custom_model(int id, int num_states, int num_edges, int * edges, int root, double * params, bool save_output, bool use_scratch, const char* scratch_location)
{
    //DROPOUT IS NOW SET TO 20%
    vector<ProtocolParameter> protos;

    std::string solver_loc, protocols_loc;
    resolve_legacy_paths(use_scratch, scratch_location, solver_loc, protocols_loc);
    std::ifstream sim_txt(solver_loc);

    if (batch_initialized && !batch_protos.empty()) {
        protos = batch_protos;
    } else {
        load_protocols(const_cast<char*>(protocols_loc.c_str()), protos);
    }

    //dropout selected training points
    train_dropout(protos);

    SimulationParameters sim_params(sim_txt);

    vector<int> model_edges;
    for(int i=0; i<num_edges*2; i++)
    {
        model_edges.push_back(edges[i]);
    }

    Model model(id,num_states,model_edges,root);

    int total_params = model.rs.size()+model.rk.size()+model.args.size();
    //cout << total_params;
    for(int i=0; i<total_params; i++)
    {
        if(i<model.rs.size())
        {
            model.rs[i]=params[i];
        }
        else if(i<model.rs.size()+model.rk.size())
        {
            model.rk[i-model.rs.size()]=params[i];
        }
        else
        {
            model.args[i-(model.rs.size()+model.rk.size())]=params[i];
        }
    }

    double output = cost_main(model,protos,save_output);

    return output;
}

void batch_init(const char* protocols_path, const char* solver_path)
{
    batch_protos.clear();

    // load_protocols takes non-const char*, so we need a mutable copy
    char* c_proto_path = new char[strlen(protocols_path) + 1];
    std::strcpy(c_proto_path, protocols_path);
    load_protocols(c_proto_path, batch_protos);
    delete[] c_proto_path;

    batch_initialized = true;
}

void batch_cost(int id, int num_states, int num_edges, int* edges, int root,
                double* all_params, int num_solutions, int params_per_solution,
                double* results, int num_threads)
{
    // Fail closed, not assert().  This check was LIVE before this branch: a
    // bare `cmake .` left CMAKE_CXX_FLAGS empty, so there was no -DNDEBUG and
    // the assert trapped.  Task 2 added -DNDEBUG to CMAKE_CXX_FLAGS_RELEASE
    // and disarmed it in exactly the build that runs the science -- the same
    // trap the params_per_solution check 60 lines below already documents, in
    // this same file, which nobody swept for the asserts above it.
    //
    // The consequence is not a crash, it is silent wrong science.  Without
    // batch_init, batch_protos is empty, cost_main iterates zero protocols,
    // m.cost is never written, and EVERY solution comes back with a cost of
    // exactly 0.0.  CMA-ES sees a perfectly flat landscape, runs its full
    // feval budget without complaint, and optimize.py writes a
    // plausible-looking result file that means nothing.
    if (!batch_initialized) {
        fprintf(stderr,
                "FATAL: batch_cost was called before batch_init.  The protocol "
                "set is empty, so cost_main would score every solution at "
                "exactly 0.0 and the optimizer would fit a flat landscape and "
                "write a meaningless result.  Call batch_init(protocols_path, "
                "solver_path) first.\n");
        fflush(stderr);
        std::abort();
    }

    // Build edge vector once (shared, read-only)
    vector<int> model_edges;
    for (int i = 0; i < num_edges * 2; i++) {
        model_edges.push_back(edges[i]);
    }

    // One Model per *thread*, not per solution. The topology (G, C, F, missing,
    // R5A) is identical for every member of the population -- only rs, rk and
    // args differ -- so the construction was pure repeated work, 50 times per
    // generation, plus a per-thread allocation burst on every one.
    //
    // Reuse is safe only because every mutable field of Model is fully
    // rewritten before it is read on each evaluation:
    //   rs/rk/args -- overwritten below; params_per_solution is
    //                 rs.size()+rk.size()+args.size() by construction
    //                 (see num_model_params), so the assignment loop covers
    //                 all three completely.
    //   cost       -- set to 0 at the top of cost_main.
    //   Q          -- transition_matrix() starts with std::fill(Q, 0).
    //   r_vec      -- rate_vector() starts with std::fill(r_vec, 0).
    //   vars       -- vfunc() writes vars[0] and vars[1]; vars has exactly
    //                 nargs == 2*(P-1) == 2 entries.
    //   s          -- written by initial_state/initial_state_R5A, whose dgemv
    //                 uses beta = 0 and so overwrites rather than accumulates.
    //                 Every read of m.s in cost.cc is preceded, in the same
    //                 loop body, by that call: step_exp_exp_sample,
    //                 step_exp_rev_sample and step_exp_kinectic_normalization
    //                 each call it themselves, and all four step_exp call
    //                 sites in cost() are immediately preceded by it.
    //   inactivated_states -- no longer written or read during an evaluation
    //                 at all; find_inactivated() has no live call site.
    //
    // Anything added later that leaves Model state live across an evaluation
    // becomes an order-dependent cross-solution leak that the single-threaded
    // equivalence harness cannot see. The 1-thread vs 25-thread cost-vector
    // comparison is what catches that class of bug.
    #pragma omp parallel num_threads(num_threads)
    {
        Model model(id, num_states, model_edges, root);
        const int rs_size = model.rs.size();
        const int rk_size = model.rk.size();

        // The Expm scratch is per-thread for the same reason the Model is.  It
        // was constructed and destroyed inside cost_main on every evaluation --
        // ten malloc/free pairs totalling 27*n*n doubles (~26 KB at n = 11),
        // 50 times per generation.  Its buffers are never read before they are
        // written, which is already relied on: one Expm serves every protocol
        // and every step of a single evaluation.  Holding it across evaluations
        // is the same reuse, one level out.
        Expm expm(model.n_states());

        // The assignment loop below is correct only if params_per_solution
        // covers rs, rk and args exactly.  Nothing in the C ABI enforces that:
        // it holds because callers size their parameter vectors with
        // num_model_params(), by convention.  Reusing the Model turns a breach
        // of that convention from benign into silent corruption.
        //
        //   too short -- the tail of args is never assigned.  It used to keep
        //     the constructor's zeros; now it keeps the PREVIOUS solution's
        //     values, so the cost returned for solution i depends on which
        //     solution this thread happened to evaluate before it.
        //   too long  -- args[j - (rs_size + rk_size)] runs past the end of
        //     args and writes into the heap.
        //
        // Deliberately not assert().  CMakeLists.txt puts -DNDEBUG in
        // CMAKE_CXX_FLAGS_RELEASE, so an assert compiles out of exactly the
        // build that runs the optimisation -- the same trap Task 4 hit and
        // solved with a static_assert.  These sizes are not compile-time
        // constants, so this has to be a real runtime check, and it refuses to
        // proceed the way run_gate.sbatch refuses on a bad reference md5:
        // returning a subtly wrong cost is worse than returning none.
        const int expected_params = rs_size + rk_size + (int) model.args.size();
        if (params_per_solution != expected_params) {
            #pragma omp critical
            {
                fprintf(stderr,
                        "FATAL: batch_cost was given params_per_solution=%d, but "
                        "model %d (%d states, %d edges) takes exactly %d "
                        "parameters (rs %d + rk %d + args %d).  Size the "
                        "parameter vector with num_model_params(); a mismatch "
                        "here silently carries parameters between solutions or "
                        "writes past the end of args.\n",
                        params_per_solution, id, num_states, num_edges,
                        expected_params, rs_size, rk_size,
                        (int) model.args.size());
                fflush(stderr);
                std::abort();
            }
        }

        #pragma omp for schedule(dynamic)
        for (int i = 0; i < num_solutions; i++) {
            // Assign parameters -- same logic as cost_custom_model
            double* params = &all_params[i * params_per_solution];

            for (int j = 0; j < params_per_solution; j++) {
                if (j < rs_size) {
                    model.rs[j] = params[j];
                } else if (j < rs_size + rk_size) {
                    model.rk[j - rs_size] = params[j];
                } else {
                    model.args[j - (rs_size + rk_size)] = params[j];
                }
            }

            // cost_main takes batch_protos by const reference, so this vector is
            // SHARED, read-only, across every thread in this loop -- the per-thread
            // deep copy that used to make the sharing safe is gone. What keeps it
            // safe instead: cost() and everything it calls (step_exp,
            // step_exp_exp_sample, step_exp_rev_sample,
            // step_exp_kinectic_normalization, SimOutputCollector::add) take the
            // protocol as `const ProtocolParameter&` and never write through it,
            // which the compiler enforces. The one hole const cannot plug is the
            // raw `Matrix* data_m` / `Matrix* data_val` members, whose pointees stay
            // writable through a const ProtocolParameter. That hole is pre-existing,
            // not new exposure from the const-ref change: ProtocolParameter declares
            // no copy constructor, so the implicit one copied those two pointers by
            // value and the per-thread "deep" copy was always shallow right here --
            // the pointees were shared across every thread before this change too.
            // Every use of them in cost.cc is commented out, and the live code reads
            // the Eigen copies (data_m_eigen / data_val_eigen) instead, which are
            // by-value members and so are genuinely const-protected.
            // Anything added here that
            // writes into a protocol -- including a lazy cache -- reintroduces a
            // data race that the single-threaded equivalence harness cannot see.
            // The Expm passed below is this thread's own, and export_vals=false
            // prevents file I/O races.
            results[i] = cost_main(model, batch_protos, false, expm);
        }
    }
}

void batch_cleanup()
{
    batch_protos.clear();
    batch_protos.shrink_to_fit();
    batch_initialized = false;
}

double cost_custom_model(int id, int num_states, int num_edges, int * edges, int root, double * params, bool save_output, bool use_scratch, const char* scratch_location)
{
    vector<ProtocolParameter> protos;

    std::string solver_loc, protocols_loc;
    resolve_legacy_paths(use_scratch, scratch_location, solver_loc, protocols_loc);
    std::ifstream sim_txt(solver_loc);

    if (batch_initialized && !batch_protos.empty()) {
        protos = batch_protos;
    } else {
        load_protocols(const_cast<char*>(protocols_loc.c_str()), protos);
    }

    //dropout 10% of training points randomly per protocol
    //Number of pts by protcol: GV - 0 , SSA - 0, TAU - 0, REC - 0, PEAK - 0
    //print contents before and after to test
    // std::cout << "Before:\n";
    // for(double var : protos[0].data) std::cout << var << ",";
    // std::cout << "\n";
    //train_dropout(protos); has its own function now!
    // std::cout << "After:\n";
    // for(double var : protos[0].data) std::cout << var << ",";
    
    SimulationParameters sim_params(sim_txt);

    vector<int> model_edges;
    for(int i=0; i<num_edges*2; i++)
    {
        model_edges.push_back(edges[i]);
    }

    Model model(id,num_states,model_edges,root);

    int total_params = model.rs.size()+model.rk.size()+model.args.size();
    //cout << total_params;
    for(int i=0; i<total_params; i++)
    {
        if(i<model.rs.size())
        {
            model.rs[i]=params[i];
        }
        else if(i<model.rs.size()+model.rk.size())
        {
            model.rk[i-model.rs.size()]=params[i];
        }
        else
        {
            model.args[i-(model.rs.size()+model.rk.size())]=params[i];
        }
    }

    double output = cost_main(model,protos,save_output);

    //export q matrix for lucas!
    /*vector<double> filled_q = model.Q;
    ofstream qmatrix_file("/home/e.schoening/markov_spaces_home/py/IPC/qmatrix.txt");
    ostream_iterator<double> output_iterator(qmatrix_file, "\n");
    copy(begin(filled_q), end(filled_q), output_iterator);
    qmatrix_file.close();

    //export rate_vec for me
    vector<double> filled_rates = model.r_vec;
    ofstream rvec_file("/home/e.schoening/markov_spaces_home/py/IPC/r_vec.txt");
    ostream_iterator<double> rvec_output_iterator(rvec_file, "\n");
    copy(begin(filled_rates), end(filled_rates), rvec_output_iterator);
    rvec_file.close();*/

    //std::cout << model.rs.size() << "\n";
    //std::cout << model.rk.size();

    return output;
}

double cost_with_sim_outputs(int id, int num_states, int num_edges, int* edges, int root,
                             double* params,
                             bool use_scratch, const char* scratch_location,
                             double** sim_data, int** metadata, double** proto_costs,
                             char** names_buf, int* names_buf_len, int* n_protocols,
                             double** state_data, int** state_metadata)
{
    vector<ProtocolParameter> protos;

    std::string solver_loc, protocols_loc;
    resolve_legacy_paths(use_scratch, scratch_location, solver_loc, protocols_loc);
    std::ifstream sim_txt(solver_loc);

    if (batch_initialized && !batch_protos.empty()) {
        protos = batch_protos;
    } else {
        load_protocols(const_cast<char*>(protocols_loc.c_str()), protos);
    }

    SimulationParameters sim_params(sim_txt);

    vector<int> model_edges;
    for (int i = 0; i < num_edges * 2; i++) {
        model_edges.push_back(edges[i]);
    }

    Model model(id, num_states, model_edges, root);

    int total_params = model.rs.size() + model.rk.size() + model.args.size();
    for (int i = 0; i < total_params; i++) {
        if (i < model.rs.size()) {
            model.rs[i] = params[i];
        } else if (i < model.rs.size() + model.rk.size()) {
            model.rk[i - model.rs.size()] = params[i];
        } else {
            model.args[i - (model.rs.size() + model.rk.size())] = params[i];
        }
    }

    SimOutputCollector collector;
    double total_cost = cost_main_with_outputs(model, protos, collector);

    // Transfer collector data to malloc'd buffers
    int n = collector.names.size();
    *n_protocols = n;

    // sim_data: flat buffer of all protocol outputs
    *sim_data = (double*)malloc(collector.flat_data.size() * sizeof(double));
    memcpy(*sim_data, collector.flat_data.data(), collector.flat_data.size() * sizeof(double));

    // metadata: [n_protocols, rows0, cols0, rows1, cols1, ...]
    int meta_size = 1 + collector.dimensions.size();
    *metadata = (int*)malloc(meta_size * sizeof(int));
    (*metadata)[0] = n;
    memcpy((*metadata) + 1, collector.dimensions.data(), collector.dimensions.size() * sizeof(int));

    // proto_costs: per-protocol weighted costs
    *proto_costs = (double*)malloc(collector.costs.size() * sizeof(double));
    memcpy(*proto_costs, collector.costs.data(), collector.costs.size() * sizeof(double));

    // names_buf: null-separated protocol names
    int total_name_len = 0;
    for (int i = 0; i < n; i++) {
        total_name_len += collector.names[i].size() + 1; // +1 for null terminator
    }
    *names_buf_len = total_name_len;
    *names_buf = (char*)malloc(total_name_len);
    int offset = 0;
    for (int i = 0; i < n; i++) {
        memcpy((*names_buf) + offset, collector.names[i].c_str(), collector.names[i].size() + 1);
        offset += collector.names[i].size() + 1;
    }

    // State occupancy data — every protocol contributes a (n_traces, n_states,
    // n_timepoints) triplet via collector->add(...), so this is always 3*n.
    //
    // Fail closed, not assert(), for the same reason as batch_cost's guard:
    // -DNDEBUG removes an assert from the only build anyone runs.  The caller
    // reads *state_metadata as [n, then 3*n ints] -- sim_output_interface.py
    // indexes [1 + 3*i .. 3 + 3*i] and names this invariant in a comment -- but
    // the buffer below is sized from state_dimensions.size().  If the two ever
    // disagree the reader runs off the end of the allocation, gets garbage
    // shapes, and then slices state_data with them.  That is not a crash, it is
    // silently wrong trajectories handed to dump_reference.py, i.e. to the very
    // instrument that certifies results have not changed.
    if (collector.state_dimensions.size() != (size_t)n * 3) {
        fprintf(stderr,
                "FATAL: %d protocols produced %zu state dimensions, expected "
                "%d (3 per protocol).  The caller reads state_metadata as "
                "3 ints per protocol and would read past this buffer.\n",
                n, collector.state_dimensions.size(), n * 3);
        fflush(stderr);
        std::abort();
    }

    *state_data = (double*)malloc(collector.state_flat_data.size() * sizeof(double));
    memcpy(*state_data, collector.state_flat_data.data(),
           collector.state_flat_data.size() * sizeof(double));

    int state_meta_size = 1 + collector.state_dimensions.size();
    *state_metadata = (int*)malloc(state_meta_size * sizeof(int));
    (*state_metadata)[0] = n;
    memcpy((*state_metadata) + 1, collector.state_dimensions.data(),
           collector.state_dimensions.size() * sizeof(int));

    return total_cost;
}

double validation_cost_with_sim_outputs(int id, int num_states, int num_edges, int* edges, int root,
                                        double* params,
                                        bool use_scratch, const char* scratch_location,
                                        double** sim_data, int** metadata, double** proto_costs,
                                        char** names_buf, int* names_buf_len, int* n_protocols,
                                        double** state_data, int** state_metadata)
{
    vector<ProtocolParameter> protos;

    std::string solver_loc, protocols_loc;
    resolve_legacy_paths(use_scratch, scratch_location, solver_loc, protocols_loc);
    std::ifstream sim_txt(solver_loc);

    if (batch_initialized && !batch_protos.empty()) {
        protos = batch_protos;
    } else {
        load_protocols(const_cast<char*>(protocols_loc.c_str()), protos);
    }

    SimulationParameters sim_params(sim_txt);

    vector<int> model_edges;
    for (int i = 0; i < num_edges * 2; i++) {
        model_edges.push_back(edges[i]);
    }

    Model model(id, num_states, model_edges, root);

    int total_params = model.rs.size() + model.rk.size() + model.args.size();
    for (int i = 0; i < total_params; i++) {
        if (i < model.rs.size()) {
            model.rs[i] = params[i];
        } else if (i < model.rs.size() + model.rk.size()) {
            model.rk[i - model.rs.size()] = params[i];
        } else {
            model.args[i - (model.rs.size() + model.rk.size())] = params[i];
        }
    }

    SimOutputCollector collector;
    double total_cost = cost_validation_with_outputs(model, protos, collector);

    // Transfer collector data to malloc'd buffers
    int n = collector.names.size();
    *n_protocols = n;

    // sim_data: flat buffer of all protocol outputs
    *sim_data = (double*)malloc(collector.flat_data.size() * sizeof(double));
    memcpy(*sim_data, collector.flat_data.data(), collector.flat_data.size() * sizeof(double));

    // metadata: [n_protocols, rows0, cols0, rows1, cols1, ...]
    int meta_size = 1 + collector.dimensions.size();
    *metadata = (int*)malloc(meta_size * sizeof(int));
    (*metadata)[0] = n;
    memcpy((*metadata) + 1, collector.dimensions.data(), collector.dimensions.size() * sizeof(int));

    // proto_costs: per-protocol weighted costs
    *proto_costs = (double*)malloc(collector.costs.size() * sizeof(double));
    memcpy(*proto_costs, collector.costs.data(), collector.costs.size() * sizeof(double));

    // names_buf: null-separated protocol names
    int total_name_len = 0;
    for (int i = 0; i < n; i++) {
        total_name_len += collector.names[i].size() + 1; // +1 for null terminator
    }
    *names_buf_len = total_name_len;
    *names_buf = (char*)malloc(total_name_len);
    int offset = 0;
    for (int i = 0; i < n; i++) {
        memcpy((*names_buf) + offset, collector.names[i].c_str(), collector.names[i].size() + 1);
        offset += collector.names[i].size() + 1;
    }

    // State occupancy data — every protocol contributes a (n_traces, n_states,
    // n_timepoints) triplet via collector->add(...), so this is always 3*n.
    //
    // Fail closed, not assert(), for the same reason as batch_cost's guard:
    // -DNDEBUG removes an assert from the only build anyone runs.  The caller
    // reads *state_metadata as [n, then 3*n ints] -- sim_output_interface.py
    // indexes [1 + 3*i .. 3 + 3*i] and names this invariant in a comment -- but
    // the buffer below is sized from state_dimensions.size().  If the two ever
    // disagree the reader runs off the end of the allocation, gets garbage
    // shapes, and then slices state_data with them.  That is not a crash, it is
    // silently wrong trajectories handed to dump_reference.py, i.e. to the very
    // instrument that certifies results have not changed.
    if (collector.state_dimensions.size() != (size_t)n * 3) {
        fprintf(stderr,
                "FATAL: %d protocols produced %zu state dimensions, expected "
                "%d (3 per protocol).  The caller reads state_metadata as "
                "3 ints per protocol and would read past this buffer.\n",
                n, collector.state_dimensions.size(), n * 3);
        fflush(stderr);
        std::abort();
    }

    *state_data = (double*)malloc(collector.state_flat_data.size() * sizeof(double));
    memcpy(*state_data, collector.state_flat_data.data(),
           collector.state_flat_data.size() * sizeof(double));

    int state_meta_size = 1 + collector.state_dimensions.size();
    *state_metadata = (int*)malloc(state_meta_size * sizeof(int));
    (*state_metadata)[0] = n;
    memcpy((*state_metadata) + 1, collector.state_dimensions.data(),
           collector.state_dimensions.size() * sizeof(int));

    return total_cost;
}

void free_sim_outputs(double* sim_data, int* metadata, double* proto_costs, char* names_buf,
                      double* state_data, int* state_metadata)
{
    free(sim_data);
    free(metadata);
    free(proto_costs);
    free(names_buf);
    free(state_data);
    free(state_metadata);
}

double validation_cost_custom_model(int id, int num_states, int num_edges, int * edges, int root, double * params, bool save_output, bool use_scratch, const char* scratch_location)
{
    vector<ProtocolParameter> protos;

    std::string solver_loc, protocols_loc;
    resolve_legacy_paths(use_scratch, scratch_location, solver_loc, protocols_loc);
    std::ifstream sim_txt(solver_loc);

    if (batch_initialized && !batch_protos.empty()) {
        protos = batch_protos;
    } else {
        load_protocols(const_cast<char*>(protocols_loc.c_str()), protos);
    }

    SimulationParameters sim_params(sim_txt);


    vector<int> model_edges;
    for(int i=0; i<num_edges*2; i++)
    {
        model_edges.push_back(edges[i]);
    }

    Model model(id,num_states,model_edges,root);

    int total_params = model.rs.size()+model.rk.size()+model.args.size();
    //cout << total_params;
    for(int i=0; i<total_params; i++)
    {
        if(i<model.rs.size())
        {
            model.rs[i]=params[i];
        }
        else if(i<model.rs.size()+model.rk.size())
        {
            model.rk[i-model.rs.size()]=params[i];
        }
        else
        {
            model.args[i-(model.rs.size()+model.rk.size())]=params[i];
        }
    }

    //std::cout << protos.size() << "\n";

    double output = cost_validation(model,protos,save_output);

    return output;
}

double stiffness_penalty(int id, int num_states, int num_edges, int * edges, int root, double * params, bool save_output, bool use_scratch, const char* scratch_location)
{
    vector<ProtocolParameter> protos;

    std::string solver_loc, protocols_loc;
    resolve_legacy_paths(use_scratch, scratch_location, solver_loc, protocols_loc);
    std::ifstream sim_txt(solver_loc);

    if (batch_initialized && !batch_protos.empty()) {
        protos = batch_protos;
    } else {
        load_protocols(const_cast<char*>(protocols_loc.c_str()), protos);
    }

    SimulationParameters sim_params(sim_txt);


    vector<int> model_edges;
    for(int i=0; i<num_edges*2; i++)
    {
        model_edges.push_back(edges[i]);
    }

    Model model(id,num_states,model_edges,root);

    int total_params = model.rs.size()+model.rk.size()+model.args.size();
    //cout << total_params;
    for(int i=0; i<total_params; i++)
    {
        if(i<model.rs.size())
        {
            model.rs[i]=params[i];
        }
        else if(i<model.rs.size()+model.rk.size())
        {
            model.rk[i-model.rs.size()]=params[i];
        }
        else
        {
            model.args[i-(model.rs.size()+model.rk.size())]=params[i];
        }
    }

    //std::cout << protos.size() << "\n";

    double output = model_penality(model);

    return output;
}