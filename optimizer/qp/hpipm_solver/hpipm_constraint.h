#ifndef SQP_HPIPM_CONSTRAINT_H
#define SQP_HPIPM_CONSTRAINT_H

#include <vector>
#include "optimizer/qp/ocp_qp/ocp_qp.h"

namespace sqp {

struct HPIPMBound {
    int index; // HPIPM [u,x] index for boxes, original G row otherwise.
    double lower;
    double upper;

    bool Intersect(double new_lower, double new_upper);
};

// One stage's bounds and the row layout used by its previous dual solution.
class HPIPMConstraint {
public:
    bool Pack(const LinearConstraints &constraints,
              int nx,
              int nu,
              bool initial,
              bool &warm_start);
    const std::vector<HPIPMBound> &boxes() const { return boxes_; }
    const std::vector<HPIPMBound> &general() const { return general_; }
    int control_bound_count() const { return control_bound_count_; }

private:
    enum class RowKind {
        Inactive,
        Box,
        General
    };
    struct RowLayout {
        RowKind kind = RowKind::Inactive;
        int index = 0;
        bool negated = false;
        bool has_lower = false;
        bool has_upper = false;

        bool Matches(const RowLayout &other) const;
    };

    bool PackRow(const LinearConstraints &constraints,
                 int row,
                 int nx,
                 int nu,
                 int first_column,
                 RowLayout &layout);
    bool AddBox(const RowLayout &layout, int nu, double lower, double upper);

    std::vector<RowLayout> layout_;
    std::vector<HPIPMBound> boxes_;
    std::vector<HPIPMBound> general_;
    int control_bound_count_ = 0;
};

} // namespace sqp

#endif // SQP_HPIPM_CONSTRAINT_H
