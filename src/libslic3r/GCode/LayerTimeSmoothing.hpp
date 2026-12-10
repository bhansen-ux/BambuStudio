#ifndef slic3r_LayerTimeSmoothing_hpp_
#define slic3r_LayerTimeSmoothing_hpp_

#include <algorithm>
#include <cstddef>
#include <limits>
#include <vector>

namespace Slic3r {

// Layer time smoothing.
//
// Given the estimated time of every printed layer (after the regular cooling slowdown has been applied),
// compute a target time for every layer so that a sudden change in layer time between neighbouring layers
// is spread over `smoothing_layers` layers as a linear ramp, instead of happening in a single step.
//
// For every pair of layers i, j closer than `smoothing_layers`, a slower layer j pulls layer i up towards
// its own time, with a weight falling off linearly with the distance |i - j|:
//
//      target[i] = max_j ( t[i] + (t[j] - t[i]) * (1 - |i - j| / smoothing_layers) ),   t[j] > t[i]
//
// A step from 60 s down to 10 s with smoothing_layers = 5 therefore becomes 60, 50, 40, 30, 20, 10.
// The ramp is applied on both sides of a slow layer, so a fast -> slow transition is smoothed as well.
//
// Targets are never lower than the input times: layers are only ever slowed down, never sped up,
// because speeding up would exceed the speeds the user (or the cooling logic) asked for.
//
// Layers before `first_layer` are left untouched and are not used as a source of slowdown either
// (the first layer is printed with dedicated initial-layer speeds and would otherwise slow down
// everything above it).
inline std::vector<float> smooth_layer_time_targets(const std::vector<float> &layer_times, int smoothing_layers, size_t first_layer = 0)
{
    std::vector<float> targets(layer_times);
    if (smoothing_layers < 2 || layer_times.size() <= first_layer + 1)
        return targets;

    const size_t reach = size_t(smoothing_layers - 1);
    const float  inv_n = 1.f / float(smoothing_layers);
    for (size_t i = first_layer; i < layer_times.size(); ++i) {
        const float ti = layer_times[i];
        const size_t lo = (i >= first_layer + reach) ? i - reach : first_layer;
        const size_t hi = std::min(layer_times.size() - 1, i + reach);
        for (size_t j = lo; j <= hi; ++j) {
            const float tj = layer_times[j];
            if (tj <= ti)
                continue;
            const size_t dist   = (i > j) ? i - j : j - i;
            const float  weight = 1.f - float(dist) * inv_n;
            targets[i] = std::max(targets[i], ti + (tj - ti) * weight);
        }
    }
    return targets;
}

// Shortest polyline ("taut string") through vertical windows [lo[i], hi[i]] at x = i, i = 0 .. n-1,
// starting at (0, y_begin) and ending at (n-1, y_end). The first and last windows are replaced by these points.
// The result is the smoothest possible profile inside the windows: straight ramps that only bend where a window
// bound forces them to. It also minimizes the sum of squared differences between neighbouring values.
// Funnel algorithm: from the current apex, the slopes that pass through every window so far narrow window by window;
// when the next window no longer overlaps them, the path turns at the vertex that limited the funnel on that side.
inline std::vector<float> taut_string(const std::vector<float> &lo, const std::vector<float> &hi, float y_begin, float y_end)
{
    const size_t n = lo.size();
    std::vector<float> out(n, y_begin);
    if (n < 2)
        return out;

    auto fill = [&out](size_t x0, double y0, size_t x1, double y1) {
        for (size_t k = x0; k <= x1; ++k)
            out[k] = float(y0 + (y1 - y0) * double(k - x0) / double(x1 - x0));
    };

    size_t ax = 0;
    double ay = y_begin;
    while (ax < n - 1) {
        double s_up = std::numeric_limits<double>::infinity();  // steepest slope allowed by the upper bounds so far
        double s_lo = -std::numeric_limits<double>::infinity(); // shallowest slope allowed by the lower bounds so far
        size_t k_up = ax, k_lo = ax;
        bool   turned = false;
        for (size_t j = ax + 1; j < n; ++j) {
            const double dx   = double(j - ax);
            const double w_hi = (j == n - 1) ? double(y_end) : double(hi[j]);
            const double w_lo = (j == n - 1) ? double(y_end) : double(lo[j]);
            const double up   = (w_hi - ay) / dx;
            const double dn   = (w_lo - ay) / dx;
            if (dn > s_up) {
                // Window j lies above the funnel: turn at the upper vertex that limits it.
                fill(ax, ay, k_up, double(hi[k_up]));
                ay = double(hi[k_up]);
                ax = k_up;
                turned = true;
                break;
            }
            if (up < s_lo) {
                // Window j lies below the funnel: turn at the lower vertex that limits it.
                fill(ax, ay, k_lo, double(lo[k_lo]));
                ay = double(lo[k_lo]);
                ax = k_lo;
                turned = true;
                break;
            }
            if (up <= s_up) { s_up = up; k_up = j; }
            if (dn >= s_lo) { s_lo = dn; k_lo = j; }
        }
        if (!turned) {
            // The end point is reachable in a straight line from the apex.
            fill(ax, ay, n - 1, double(y_end));
            break;
        }
    }
    out[n - 1] = y_end;
    return out;
}

// Constraint aware layer time smoothing.
//
// layer_times[i]:     time of layer i before smoothing.
// max_layer_times[i]: the longest time layer i can reach by slowing down (minimum print speed, lines that may not be
//                     slowed down kept as they are); FLT_MAX if unlimited.
//
// The plain targets of smooth_layer_time_targets() ignore what a layer can reach. When a slow (large) layer is
// followed by layers that cannot be slowed down enough, the plain ramp still slows the layers before the jump down,
// for nothing: the jump stays, or even grows. Here each plain target is capped by what the layer can reach, and the
// result is the taut string through the windows [layer time, capped target]: the smoothest profile that every
// layer can actually achieve. Results are never below layer_times, and never above the plain target or the
// reachable maximum. Layers before first_layer are kept unchanged; the string starts at the layer before
// first_layer (or at the first layer's own time) and ends at the last layer's own time.
inline std::vector<float> smooth_layer_time_targets_constrained(const std::vector<float> &layer_times,
                                                                const std::vector<float> &max_layer_times,
                                                                int                        smoothing_layers,
                                                                size_t                     first_layer = 0)
{
    const size_t n = layer_times.size();
    if (smoothing_layers < 2 || n <= first_layer + 1 || max_layer_times.size() != n)
        return layer_times;
    const std::vector<float> plain = smooth_layer_time_targets(layer_times, smoothing_layers, first_layer);
    // Window k covers layer (begin + k). With first_layer > 0, the layer before it is the fixed start of the string.
    const size_t begin = first_layer > 0 ? first_layer - 1 : 0;
    const size_t m     = n - begin;
    std::vector<float> lo(m), hi(m);
    for (size_t k = 0; k < m; ++k) {
        const size_t i = begin + k;
        lo[k] = layer_times[i];
        hi[k] = (i < first_layer) ? layer_times[i] : std::max(layer_times[i], std::min(plain[i], max_layer_times[i]));
    }
    const std::vector<float> s = taut_string(lo, hi, lo.front(), lo.back());
    std::vector<float> out(layer_times);
    for (size_t k = 0; k < m; ++k) {
        const size_t i = begin + k;
        if (i >= first_layer)
            out[i] = std::min(hi[k], std::max(lo[k], s[k]));
    }
    return out;
}

} // namespace Slic3r

#endif // slic3r_LayerTimeSmoothing_hpp_
