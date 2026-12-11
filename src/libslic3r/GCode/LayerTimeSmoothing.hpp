#ifndef slic3r_LayerTimeSmoothing_hpp_
#define slic3r_LayerTimeSmoothing_hpp_

#include <algorithm>
#include <cmath>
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

// Round the corners ("fillets") of a profile s inside the windows [lo[i], hi[i]], keeping s[0] and s[n-1].
//
// Solves   minimize  sum (f[i-1] - 2 f[i] + f[i+1])^2  +  gamma * sum (f[i] - s[i])^2
//          subject to lo <= f <= hi  and  |f[i+1] - f[i]| <= step_limit[i]
// with gamma = 1 / fillet_layers^4 (a constrained Whittaker smoother): straight parts of s stay where they are and
// corners are rounded over roughly fillet_layers layers on each side, as far as the constraints allow.
//
// Two rules keep the rounding from working against the smoothing:
// - Forced jumps are left alone. A jump is forced when the layer before it is already at the bound that makes the
//   jump smallest and so is the layer after it (e.g. a slow layer back at its own time followed by a layer already
//   slowed down as far as it can go). Both layers are pinned and no curvature is measured across the jump.
// - No step may become steeper than the steepest step of s within step_reach layers (forced jumps excluded),
//   so a corner is only rounded where that does not create a new, bigger jump next to it.
//
// The pentadiagonal system is factored once (banded LDL^T); the constraints are handled by ADMM, which converges
// for any input. fillet_layers <= 0 or fewer than 4 values returns s unchanged.
inline std::vector<float> fillet_profile(const std::vector<float> &lo, const std::vector<float> &hi, const std::vector<float> &s,
                                         double fillet_layers, int step_reach = 3, int max_iterations = 20000, double tolerance = 1e-3)
{
    const size_t n = s.size();
    if (fillet_layers <= 0. || n < 4 || lo.size() != n || hi.size() != n)
        return s;

    std::vector<double> l(lo.begin(), lo.end()), h(hi.begin(), hi.end()), t(s.begin(), s.end());
    l.front() = h.front() = t.front();
    l.back()  = h.back()  = t.back();

    // Forced jumps between i and i + 1: detect all of them on the original windows first, then pin both layers.
    const double eps = 1e-3;
    std::vector<char> brk(n, 0);
    for (size_t i = 0; i + 1 < n; ++i) {
        const bool down = t[i] > t[i + 1] + eps && t[i] <= l[i] + eps && t[i + 1] >= h[i + 1] - eps;
        const bool up   = t[i] + eps < t[i + 1] && t[i] >= h[i] - eps && t[i + 1] <= l[i + 1] + eps;
        brk[i] = (down || up) ? 1 : 0;
    }
    for (size_t i = 0; i + 1 < n; ++i)
        if (brk[i]) {
            l[i] = h[i] = t[i];
            l[i + 1] = h[i + 1] = t[i + 1];
        }

    // Step limits: the steepest step of s nearby, forced jumps excluded (a forced step keeps its own size).
    const size_t m = n - 1;
    std::vector<double> step_limit(m);
    for (size_t i = 0; i < m; ++i) {
        double lim = std::abs(t[i + 1] - t[i]);
        if (!brk[i]) {
            const size_t a = i >= size_t(step_reach) ? i - size_t(step_reach) : 0;
            const size_t b = std::min(m - 1, i + size_t(step_reach));
            for (size_t j = a; j <= b; ++j)
                if (!brk[j])
                    lim = std::max(lim, std::abs(t[j + 1] - t[j]));
        }
        step_limit[i] = lim;
    }

    const double gamma = 1. / (fillet_layers * fillet_layers * fillet_layers * fillet_layers);
    const double rho   = 2. * std::sqrt(gamma);

    // A = D2^T D2 (second differences not spanning a forced jump) + (gamma + rho) I + rho D1^T D1.
    // Symmetric pentadiagonal: a0 = diagonal, a1[i] = A[i][i+1], a2[i] = A[i][i+2].
    std::vector<double> a0(n, gamma + rho), a1(n, 0.), a2(n, 0.);
    for (size_t r = 0; r + 2 < n; ++r) {
        if (brk[r] || brk[r + 1])
            continue;
        a0[r] += 1.; a0[r + 1] += 4.; a0[r + 2] += 1.;
        a1[r] -= 2.; a1[r + 1] -= 2.;
        a2[r] += 1.;
    }
    for (size_t i = 0; i < m; ++i) {
        a0[i] += rho; a0[i + 1] += rho;
        a1[i] -= rho;
    }
    // LDL^T factorization, L unit lower triangular with bands p[i] = L[i][i-1], q[i] = L[i][i-2].
    std::vector<double> D(n), p(n, 0.), q(n, 0.);
    for (size_t i = 0; i < n; ++i) {
        if (i >= 2) q[i] = a2[i - 2] / D[i - 2];
        if (i >= 1) p[i] = (a1[i - 1] - (i >= 2 ? q[i] * D[i - 2] * p[i - 1] : 0.)) / D[i - 1];
        D[i] = a0[i] - (i >= 1 ? p[i] * p[i] * D[i - 1] : 0.) - (i >= 2 ? q[i] * q[i] * D[i - 2] : 0.);
    }
    auto solve = [&](std::vector<double> &x) {
        for (size_t i = 0; i < n; ++i)
            x[i] -= (i >= 1 ? p[i] * x[i - 1] : 0.) + (i >= 2 ? q[i] * x[i - 2] : 0.);
        for (size_t i = 0; i < n; ++i)
            x[i] /= D[i];
        for (size_t k = n; k-- > 0;)
            x[k] -= (k + 1 < n ? p[k + 1] * x[k + 1] : 0.) + (k + 2 < n ? q[k + 2] * x[k + 2] : 0.);
    };

    // ADMM on f with z1 = f (box) and z2 = D1 f (step limits):
    //   f  = A^-1 (gamma t + rho (z1 - u1) + rho D1^T (z2 - u2))
    //   z1 = clamp(f + u1, l, h),  z2 = clamp(D1 f + u2, -step_limit, step_limit),  u += residuals.
    std::vector<double> z1(t), u1(n, 0.), z2(m), u2(m, 0.), f(n), df(m);
    for (size_t i = 0; i < m; ++i)
        z2[i] = t[i + 1] - t[i];
    for (int it = 0; it < max_iterations; ++it) {
        for (size_t i = 0; i < n; ++i)
            f[i] = gamma * t[i] + rho * (z1[i] - u1[i]);
        for (size_t i = 0; i < m; ++i) { // + rho * D1^T (z2 - u2)
            const double v = rho * (z2[i] - u2[i]);
            f[i] -= v;
            f[i + 1] += v;
        }
        solve(f);
        double r = 0., dz = 0.;
        for (size_t i = 0; i < n; ++i) {
            const double zn = std::min(h[i], std::max(l[i], f[i] + u1[i]));
            u1[i] += f[i] - zn;
            r  = std::max(r, std::abs(f[i] - zn));
            dz = std::max(dz, std::abs(zn - z1[i]));
            z1[i] = zn;
        }
        for (size_t i = 0; i < m; ++i) {
            df[i] = f[i + 1] - f[i];
            const double zn = std::min(step_limit[i], std::max(-step_limit[i], df[i] + u2[i]));
            u2[i] += df[i] - zn;
            r  = std::max(r, std::abs(df[i] - zn));
            dz = std::max(dz, std::abs(zn - z2[i]));
            z2[i] = zn;
        }
        if (r < tolerance && dz * rho < tolerance)
            break;
    }
    std::vector<float> out(n);
    for (size_t i = 0; i < n; ++i)
        out[i] = float(z1[i]);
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
    std::vector<float> s = taut_string(lo, hi, lo.front(), lo.back());
    // The taut string is made of straight ramps with sharp corners where a bound forces it to bend.
    // Round those corners where the windows leave room, over about 3 layers on each side.
    s = fillet_profile(lo, hi, s, 3.);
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
