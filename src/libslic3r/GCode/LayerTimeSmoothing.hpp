#ifndef slic3r_LayerTimeSmoothing_hpp_
#define slic3r_LayerTimeSmoothing_hpp_

#include <algorithm>
#include <cstddef>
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

} // namespace Slic3r

#endif // slic3r_LayerTimeSmoothing_hpp_
