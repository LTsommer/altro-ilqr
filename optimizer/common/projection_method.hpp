#pragma once

#include <optional>
#include <string_view>

namespace altro {

enum class ProjectionMethod {
    Riccati,
    KKTEigen,
    KKTQdldl,
};

inline std::string_view ProjectionMethodName(ProjectionMethod method) {
    switch (method) {
        case ProjectionMethod::Riccati:
            return "riccati";
        case ProjectionMethod::KKTEigen:
            return "kkt-eigen";
        case ProjectionMethod::KKTQdldl:
            return "kkt-qdldl";
    }
    return "unknown";
}

inline std::optional<ProjectionMethod> ParseProjectionMethod(std::string_view name) {
    constexpr ProjectionMethod kMethods[] = {
            ProjectionMethod::Riccati, ProjectionMethod::KKTEigen, ProjectionMethod::KKTQdldl};
    for (auto method : kMethods) {
        if (ProjectionMethodName(method) == name) {
            return method;
        }
    }
    return std::nullopt;
}

} // namespace altro
