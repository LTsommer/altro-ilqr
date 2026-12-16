#pragma once

#include "optimizer/common/ocp_problem.hpp"
#include <algorithm>
#include <functional>
#include <memory>
#include <string_view>
#include <vector>

namespace altro {

// The registry maps file names to constructors. The config file selects
// which entries to load and in what order.
template<unsigned StateDim, unsigned ControlDim>
struct SolverTermRegistry {
    using Problem = OCPInterface<double, StateDim, ControlDim>;
    using AddCost = void (*)(Problem &);
    using ConstraintValues =
            ConstraintValue<double, StateDim, ControlDim, Inequality>;
    using ConstraintFactory = std::function<
            ConstraintPtr<double, StateDim, ControlDim, Inequality>(
                    const CostTermConfig &)>;

    struct CostEntry {
        std::string_view name;
        AddCost add;
    };
    struct ConstraintEntry {
        std::string_view name;
        ConstraintFactory make;
    };

    std::vector<CostEntry> costs;
    std::vector<ConstraintEntry> constraints;

    AddCost FindCost(std::string_view name) const {
        const auto it = std::find_if(
                costs.begin(), costs.end(), [name](const CostEntry &entry) {
                    return entry.name == name;
                });
        return it == costs.end() ? nullptr : it->add;
    }

    const ConstraintFactory *FindConstraint(std::string_view name) const {
        const auto it = std::find_if(constraints.begin(),
                                     constraints.end(),
                                     [name](const ConstraintEntry &entry) {
                                         return entry.name == name;
                                     });
        return it == constraints.end() ? nullptr : &it->make;
    }
};

namespace detail {

template<class CostType, class Problem>
void AddRegisteredCost(Problem &problem) {
    problem.template AddCostFunc<CostType>();
}

template<class ConstraintType>
auto MakeConstraint(const CostTermConfig &config) {
    return std::make_unique<ConstraintType>(config);
}

} // namespace detail

} // namespace altro
