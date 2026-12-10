#ifndef slic3r_CoolingProcess_hpp_
#define slic3r_CoolingProcess_hpp_
#include "../libslic3r.h"
#include "GCodeEditor.hpp"

namespace Slic3r {

class CoolingBuffer
{
public:
    CoolingBuffer(){};

    float calculate_layer_slowdown(std::vector<PerExtruderAdjustments> &per_extruder_adjustments);

    // Layer time smoothing: slow down an already cooled layer further, so that its total time reaches
    // target_layer_time where possible. Respects the per-filament minimum print speed and the lines that are
    // excluded from slowdown (e.g. outer walls with "Don't slow down outer walls").
    // Returns the resulting total layer time.
    float stretch_layer_to_time(std::vector<PerExtruderAdjustments> &per_extruder_adjustments, float target_layer_time) const;
    // Layer time smoothing: the longest time the layer can reach with stretch_layer_to_time(), i.e. with every line that
    // may be slowed down printed at the filament's minimum print speed. FLT_MAX if a filament has no minimum speed.
    float max_stretched_layer_time(const std::vector<PerExtruderAdjustments> &per_extruder_adjustments) const;

private:
    // Old logic: proportional.
    bool m_cooling_logic_proportional = false;
};

}
#endif