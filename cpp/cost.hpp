#ifndef COST_HPP_
#define COST_HPP_

#include <vector>
#include <iostream>
#include <cstdlib>
#include <cmath>
#include <limits>
#include <cblas.h>
#include "lapack_compat.h"

#include "model.hpp"
#include "expm.hpp"
#include "MarkovChannel.hpp"

struct SimOutputCollector {
    std::vector<double> flat_data;
    std::vector<int> dimensions;      // pairs of (rows, cols)
    std::vector<double> costs;
    std::vector<std::string> names;

    // State occupancy data
    std::vector<double> state_flat_data;
    std::vector<int> state_dimensions;   // triplets of (n_traces, n_states, n_timepoints)

    // Unified recording: every protocol must supply both sim output and
    // state occupancy together, so the two parallel arrays cannot drift.
    void add(const MatrixXd& output,
             const std::vector<std::vector<std::vector<double>>>& state_data,
             const ProtocolParameter& proto, int n_states) {
        int rows = output.rows(), cols = output.cols();
        for (int i = 0; i < rows; i++)
            for (int j = 0; j < cols; j++)
                flat_data.push_back(output(i, j));
        dimensions.push_back(rows);
        dimensions.push_back(cols);
        names.push_back(proto.get_name());
        flatten_state_data(state_data, n_states);
    }

    void add(const std::vector<double>& output,
             const std::vector<std::vector<std::vector<double>>>& state_data,
             const ProtocolParameter& proto, int n_states) {
        flat_data.insert(flat_data.end(), output.begin(), output.end());
        dimensions.push_back(output.size());
        dimensions.push_back(1);
        names.push_back(proto.get_name());
        flatten_state_data(state_data, n_states);
    }

    // state_data[trace][timepoint_idx] = vector<double> of length n_states
    // Flattens to C-order: (n_traces, n_states, n_timepoints)
    void flatten_state_data(const std::vector<std::vector<std::vector<double>>>& state_data,
                            int n_states) {
        int n_traces = state_data.size();
        if (n_traces == 0) {
            state_dimensions.push_back(0);
            state_dimensions.push_back(n_states);
            state_dimensions.push_back(0);
            return;
        }
        // Find max timepoints across traces (pad shorter ones)
        int max_tp = 0;
        for (int t = 0; t < n_traces; t++) {
            if ((int)state_data[t].size() > max_tp)
                max_tp = state_data[t].size();
        }
        // Flatten in C-order: trace -> state -> timepoint
        for (int t = 0; t < n_traces; t++) {
            int tp_count = state_data[t].size();
            for (int s = 0; s < n_states; s++) {
                for (int tp = 0; tp < max_tp; tp++) {
                    if (tp < tp_count) {
                        state_flat_data.push_back(state_data[t][tp][s]);
                    } else {
                        // Pad with NaN to mark absent data (distinguishes "no data" from "steady state")
                        state_flat_data.push_back(std::numeric_limits<double>::quiet_NaN());
                    }
                }
            }
        }
        state_dimensions.push_back(n_traces);
        state_dimensions.push_back(n_states);
        state_dimensions.push_back(max_tp);
    }
};

double cost_main(Model& m, const std::vector<ProtocolParameter>& protos, bool save_output);

// Same evaluation, with the Expm scratch supplied by the caller instead of
// constructed and destroyed on every call.  Expm owns ten raw malloc'd blocks
// -- eight n*n (T2, T4, T6, T8, T10, T12, F, ans) plus norm_scratch (n*n) and
// pade_scratch (18*n*n), i.e. 27*n*n doubles, ~26 KB at n = 11 -- and none of
// them are initialised at
// construction, because every one is fully written before it is read.  That is
// what makes an Expm reusable across calls, and it is not a new property: the
// three-argument overload below already reuses a single Expm across every
// protocol and every step of one evaluation.  This overload only widens that
// existing reuse to span evaluations, so a caller that evaluates many
// parameter vectors (batch_cost) can hold one per thread.
double cost_main(Model& m, const std::vector<ProtocolParameter>& protos, bool save_output,
                 Expm& QexpMM);

double cost_main_with_outputs(Model& m, const std::vector<ProtocolParameter>& protos, SimOutputCollector& collector);

double cost(Model& m, const ProtocolParameter& proto, int val_run, Expm& QexpMM,
            SimOutputCollector* collector = nullptr, bool export_vals = false);

double cost_validation(Model& m, const std::vector<ProtocolParameter>& protos, bool save_output);

double cost_validation_with_outputs(Model& m, const std::vector<ProtocolParameter>& protos, SimOutputCollector& collector);

std::vector<double> cost_validation_comp(Model& m, std::vector<ProtocolParameter> protos,std::vector<ProtocolParameter> valids);

std::vector<double> cost_comp(Model& m, const std::vector<ProtocolParameter>& protos);

double cost(Model& m, ProtocolParameter proto, int val_run, Expm& QexpMM,Expm& QexpHH, bool save_output);

double cost(Model& m, ProtocolParameter proto, int val_run, std::vector<double>& data, std::vector<double>& model);

double calculate_tau(std::vector<double> x, double v1, double v2);

double calculate_tau(std::vector<double> x, double v1, double v2, double v3, double v4);

double calc_rcond(Model& m);

double model_penality(Model& m);

std::vector<double> transpose(Model& m);

int signC(const std::vector<double>& x);

double peak(std::vector<double> x, bool mini);

int inbounds(double output, double data, double SE);




#endif
