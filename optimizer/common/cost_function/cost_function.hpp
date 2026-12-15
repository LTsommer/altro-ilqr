//
// Created by LTsommer on 2024/6/20.
//

#ifndef ALILQR_COST_FUNCTION_HPP
#define ALILQR_COST_FUNCTION_HPP

#include "optimizer/common/ilqr_system_declaration.hpp"
#include "optimizer/common/cost_function/cost_term_config.hpp"
#include <typeindex>
#include <memory>

template<typename T, unsigned M, unsigned N>
class FunctionBase {
public:
    OCP_VARIABLES(T, M, N)
    FunctionBase() = default;
    ~FunctionBase() = default;

    virtual std::string GetName() const = 0;

    virtual std::type_index GetTypeIndex() const { return std::type_index(typeid(FunctionBase)); }

    virtual bool Evaluate(const int step, const State &x, const Control &u, double &val) const = 0;
    virtual bool Gradient(
            const int step, const State &x, const Control &u, Eigen::Ref<VecX> lx, Eigen::Ref<VecU> lu) const = 0;
    virtual bool Hessian(const int step,
                         const State &x,
                         const Control &u,
                         Eigen::Ref<MatrixLXX> lxx,
                         Eigen::Ref<MatrixLUU> luu,
                         Eigen::Ref<MatrixLXU> lxu) const = 0;
    int state_dim() const { return M; }
    int control_dim() const { return N; }
};

// start from t(0), end at t(N) if there u(0) ... u(N-1)
template<typename T, int M, int N>
class CostFunc : public FunctionBase<T, M, N> {
public:
    OCP_VARIABLES(T, M, N)
    CostFunc() = default;
    explicit CostFunc(double weight, const std::vector<double> &factors = {})
        : factors_(factors), base_weight_(weight) {}

    // The same effective coefficient is used by Evaluate, Gradient, Hessian
    // and the standalone Hessian requests made by polishing.
    double Weight(int step) const {
        const double local = factors_.empty() ? 1.0 : factors_.at(step);
        return base_weight_ * local * initial_scale_;
    }
    double initial_scale() const { return initial_scale_; }
    void ResetInitialScale() { initial_scale_ = 1.0; }
    void ScaleFromInitialCost(double value, double limit) {
        initial_scale_ = limit > 0.0 && value > limit ? limit / value : 1.0;
    }

    virtual ~CostFunc() = default;

    void set_horizon(const int &step) { horizon = step; }

    // Called when the solver re-anchors the problem to the current trajectory
    // (reference points, heading, boundaries). Must be virtual to reach derived terms.
    virtual void UpdateConfig(const CostTermConfig &config) { return; }

    virtual std::type_index GetTypeIndex() const override { return std::type_index(typeid(CostFunc)); }

    virtual std::string GetName() const override = 0;

    virtual bool Evaluate(const int step, const State &x, const Control &u, double &val) const override = 0;

    /* gradient matrix
     * [df_1/dx_1, df_1/dx_2, ... df_1/dx_j, ...]
     * [df_2/dx_1, df_2/dx_2, ... df_2/dx_j, ...]
     * [   :        ...       ...             : ]
     * [df_i/dx_1, df_i/dx_2, ... df_i/dx_j, ...]
     * g_ij = df_i/dx_j
     * */
    virtual bool Gradient(const int step,
                          const State &x,
                          const Control &u,
                          Eigen::Ref<VecX> lx,
                          Eigen::Ref<VecU> lu) const override = 0;
    /* H_ij = d(df_i/dx_i)/d_x_j
     * */
    virtual bool Hessian(const int step,
                         const State &x,
                         const Control &u,
                         Eigen::Ref<MatrixLXX> lxx,
                         Eigen::Ref<MatrixLUU> luu,
                         Eigen::Ref<MatrixLXU> lxu) const override = 0;

protected:
    int horizon;
    std::vector<double> factors_;

private:
    double base_weight_ = 0.0;
    double initial_scale_ = 1.0;
};

template<typename T, unsigned M, unsigned N>
using CostFuncPtr = std::unique_ptr<CostFunc<T, M, N>>;

#endif //ALILQR_COST_FUNCTION_HPP
