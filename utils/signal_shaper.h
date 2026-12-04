#ifndef DRIFT_SIGNAL_SHAPER_H
#define DRIFT_SIGNAL_SHAPER_H

#include <cmath>

namespace drift_signal {

inline double transfer1ord(double time, double shapingTimeNs) {
  return -1.0 * (time / shapingTimeNs) *
         std::exp(1.0 - time / shapingTimeNs);
}

inline double transfer3ord(double time, double shapingTimeNs) {
  return -1.0 * std::pow(time / shapingTimeNs, 3) *
         std::exp(3.0 * (1.0 - time / shapingTimeNs));
}

inline double transferVTX(double time) {
  constexpr double gain = -39.6 / 40.0;
  constexpr double order = 3.34;
  constexpr double tauNs = 3.06;
  constexpr double offsetNs = 1.463;
  time -= offsetNs;
  return time > 0.0
             ? gain * std::pow(time / (order * tauNs), order) *
                   std::exp(order - time / tauNs)
             : 0.0;
}

}  // namespace drift_signal

#endif
