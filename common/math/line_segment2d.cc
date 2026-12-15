// Copyright 2017 The Apollo Authors. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0
// Adapted for ALTRO. See third_party/qdldl/LICENSE for the Apache 2.0 text.

#include "common/math/line_segment2d.h"

#include "common/math/geometry_utils.h"

#include <cassert>
#include <algorithm>
#include <cmath>
#include <utility>

namespace altro {
namespace {

double Square(double value) {
    return value * value;
}

bool IsWithin(double val, double bound1, double bound2) {
    if (bound1 > bound2) {
        std::swap(bound1, bound2);
    }
    return val >= bound1 - kMathEpsilon && val <= bound2 + kMathEpsilon;
}

bool OppositeSigns(double first, double second) {
    return (first < 0.0 && second > 0.0) || (first > 0.0 && second < 0.0);
}

} // namespace

LineSegment2d::LineSegment2d() {
    unit_direction_ = Vec2d(1, 0);
}

LineSegment2d::LineSegment2d(const Vec2d &start, const Vec2d &end)
    : start_(start), end_(end) {
    const double dx = end_.x() - start_.x();
    const double dy = end_.y() - start_.y();
    length_ = std::hypot(dx, dy);
    unit_direction_ =
            (length_ <= kMathEpsilon ? Vec2d(0, 0)
                                     : Vec2d(dx / length_, dy / length_));
    heading_ = unit_direction_.Angle();
}

double LineSegment2d::length() const {
    return length_;
}

double LineSegment2d::length_sqr() const {
    return length_ * length_;
}

double LineSegment2d::DistanceTo(const Vec2d &point) const {
    if (length_ <= kMathEpsilon) {
        return point.DistanceTo(start_);
    }
    const double x0 = point.x() - start_.x();
    const double y0 = point.y() - start_.y();
    const double proj = x0 * unit_direction_.x() + y0 * unit_direction_.y();
    if (proj <= 0.0) {
        return std::hypot(x0, y0);
    }
    if (proj >= length_) {
        return point.DistanceTo(end_);
    }
    return std::abs(x0 * unit_direction_.y() - y0 * unit_direction_.x());
}

double LineSegment2d::DistanceTo(const LineSegment2d &other) const {
    Vec2d nearest, other_nearest;
    return DistanceTo(other, &nearest, &other_nearest);
}

double LineSegment2d::DistanceTo(const LineSegment2d &other,
                                 Vec2d *nearest,
                                 Vec2d *other_nearest) const {
    assert(nearest != nullptr && other_nearest != nullptr);
    Vec2d contact;
    if (GetIntersect(other, &contact)) {
        *nearest = contact;
        *other_nearest = contact;
        return 0.0;
    }
    Vec2d on_this, on_other;
    double distance = DistanceTo(other.start(), nearest);
    *other_nearest = other.start();
    double candidate = DistanceTo(other.end(), &on_this);
    if (candidate < distance) {
        distance = candidate;
        *nearest = on_this;
        *other_nearest = other.end();
    }
    candidate = other.DistanceTo(start(), &on_other);
    if (candidate < distance) {
        distance = candidate;
        *nearest = start();
        *other_nearest = on_other;
    }
    candidate = other.DistanceTo(end(), &on_other);
    if (candidate < distance) {
        distance = candidate;
        *nearest = end();
        *other_nearest = on_other;
    }
    return distance;
}

double LineSegment2d::DistanceTo(const Vec2d &point,
                                 Vec2d *const nearest_pt) const {
    assert(nearest_pt != nullptr);
    if (length_ <= kMathEpsilon) {
        *nearest_pt = start_;
        return point.DistanceTo(start_);
    }
    const double x0 = point.x() - start_.x();
    const double y0 = point.y() - start_.y();
    const double proj = x0 * unit_direction_.x() + y0 * unit_direction_.y();
    if (proj < 0.0) {
        *nearest_pt = start_;
        return std::hypot(x0, y0);
    }
    if (proj > length_) {
        *nearest_pt = end_;
        return point.DistanceTo(end_);
    }
    *nearest_pt = start_ + unit_direction_ * proj;
    return std::abs(x0 * unit_direction_.y() - y0 * unit_direction_.x());
}

double LineSegment2d::DistanceSquareTo(const Vec2d &point) const {
    if (length_ <= kMathEpsilon) {
        return point.DistanceSquareTo(start_);
    }
    const double x0 = point.x() - start_.x();
    const double y0 = point.y() - start_.y();
    const double proj = x0 * unit_direction_.x() + y0 * unit_direction_.y();
    if (proj <= 0.0) {
        return Square(x0) + Square(y0);
    }
    if (proj >= length_) {
        return point.DistanceSquareTo(end_);
    }
    return Square(x0 * unit_direction_.y() - y0 * unit_direction_.x());
}

double LineSegment2d::DistanceSquareTo(const Vec2d &point,
                                       Vec2d *const nearest_pt) const {
    assert(nearest_pt != nullptr);
    if (length_ <= kMathEpsilon) {
        *nearest_pt = start_;
        return point.DistanceSquareTo(start_);
    }
    const double x0 = point.x() - start_.x();
    const double y0 = point.y() - start_.y();
    const double proj = x0 * unit_direction_.x() + y0 * unit_direction_.y();
    if (proj <= 0.0) {
        *nearest_pt = start_;
        return Square(x0) + Square(y0);
    }
    if (proj >= length_) {
        *nearest_pt = end_;
        return point.DistanceSquareTo(end_);
    }
    *nearest_pt = start_ + unit_direction_ * proj;
    return Square(x0 * unit_direction_.y() - y0 * unit_direction_.x());
}

bool LineSegment2d::IsPointIn(const Vec2d &point) const {
    if (length_ <= kMathEpsilon) {
        return std::abs(point.x() - start_.x()) <= kMathEpsilon &&
               std::abs(point.y() - start_.y()) <= kMathEpsilon;
    }
    const double prod = CrossProd(point, start_, end_);
    if (std::abs(prod) > kMathEpsilon) {
        return false;
    }
    return IsWithin(point.x(), start_.x(), end_.x()) &&
           IsWithin(point.y(), start_.y(), end_.y());
}

double LineSegment2d::ProjectOntoUnit(const Vec2d &point) const {
    return unit_direction_.InnerProd(point - start_);
}

double LineSegment2d::ProductOntoUnit(const Vec2d &point) const {
    return unit_direction_.CrossProd(point - start_);
}

bool LineSegment2d::HasIntersect(const LineSegment2d &other_segment) const {
    Vec2d point;
    return GetIntersect(other_segment, &point);
}

bool LineSegment2d::GetIntersect(const LineSegment2d &other_segment,
                                 Vec2d *const point) const {
    assert(point != nullptr);
    if (IsPointIn(other_segment.start())) {
        *point = other_segment.start();
        return true;
    }
    if (IsPointIn(other_segment.end())) {
        *point = other_segment.end();
        return true;
    }
    if (other_segment.IsPointIn(start_)) {
        *point = start_;
        return true;
    }
    if (other_segment.IsPointIn(end_)) {
        *point = end_;
        return true;
    }
    if (length_ <= kMathEpsilon || other_segment.length() <= kMathEpsilon) {
        return false;
    }
    const double cc1 = CrossProd(start_, end_, other_segment.start());
    const double cc2 = CrossProd(start_, end_, other_segment.end());
    if (!OppositeSigns(cc1, cc2)) {
        return false;
    }
    const double cc3 =
            CrossProd(other_segment.start(), other_segment.end(), start_);
    const double cc4 =
            CrossProd(other_segment.start(), other_segment.end(), end_);
    if (!OppositeSigns(cc3, cc4)) {
        return false;
    }
    const double ratio = cc4 / (cc4 - cc3);
    *point = Vec2d(start_.x() * ratio + end_.x() * (1.0 - ratio),
                   start_.y() * ratio + end_.y() * (1.0 - ratio));
    return true;
}

// return distance with perpendicular foot point.
double LineSegment2d::GetPerpendicularFoot(const Vec2d &point,
                                           Vec2d *const foot_point) const {
    assert(foot_point != nullptr);
    if (length_ <= kMathEpsilon) {
        *foot_point = start_;
        return point.DistanceTo(start_);
    }
    const double x0 = point.x() - start_.x();
    const double y0 = point.y() - start_.y();
    const double proj = x0 * unit_direction_.x() + y0 * unit_direction_.y();
    *foot_point = start_ + unit_direction_ * proj;
    return std::abs(x0 * unit_direction_.y() - y0 * unit_direction_.x());
}
} // namespace altro
