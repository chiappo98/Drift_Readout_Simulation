// ============================================================
// Ex1_GenerateGas.C  [Student Version]
//
// PURPOSE:
//   Generate Magboltz gas transport tables for two Ar-CO2
//   mixtures at atmospheric pressure and room temperature:
//     - Ar 90% + CO2 10%   [Worked Example]
//     - Ar 70% + CO2 30%   [YOUR TASK - 5 TODOs]
//
//   No magnetic field is included; this is the baseline case.
//   The resulting .gas files are prerequisites for Ex3 and Ex6.
//
// OUTPUT FILES:
//   ar_co2_90_10_Production.gas   (worked example)
//   ar_co2_70_30_Production.gas   (your output)
//
// DIFFERENT GAS FILE VERSIONS:
//   For Demo, nE = 10, ncoll = 5.
//   For Production, nE = 20, ncoll = 10.
//
// TIMING NOTE:
//   With ncoll=10, each mixture takes ~90 minutes on a desktop.
//   Pre-generated .gas files will be provided for the school;
//   you do not need to run this during the session.
//   The exercise is to understand and write the code.
//
// USAGE:
//   ./Ex1_GenerateGas
// ============================================================

#include <iostream>
#include <sstream>
#include <iomanip>
#include <string>
#include <cmath>

#include "TString.h" 

#include "Garfield/FundamentalConstants.hh"
#include "Garfield/MediumMagboltz.hh"

using namespace Garfield;

std::string SciNotation(const double x) {
  if (x <= 0.) return "0";
  int expo = static_cast<int>(std::floor(std::log10(x)));
  double mant = x / std::pow(10., expo);
  // protezione da errori di arrotondamento (es. 9.99999 -> 10)
  if (mant >= 9.9995) { mant /= 10.; ++expo; }
  std::ostringstream os;
  os << std::setprecision(4) << mant << "e" << expo;
  return os.str();
}

int main(int argc, char* argv[]) {

  const std::string save_path = "/storage/gpfs_data/neutrino/users/chiappon/DRIFT/Garfield/Drift_Readout_Simulation/gas_files";

  // --- Gas --------------------------------------------------
  const double ar_fraction = 90.0;
  const double co2_fraction = 10.0;
  const double h2o_fraction = 0.0;
  const double overpressure = 5.0; // mBar
  
  // --- Check on gas composition -----------------------------
  if (ar_fraction < 0. || co2_fraction < 0. || h2o_fraction < 0.) {
    std::cerr << "ERRORE: le frazioni dei gas non possono essere negative.\n";
    return 1;
  }
  const double sum_fractions = ar_fraction + co2_fraction + h2o_fraction;
  const double tolerance = 1e-6;
  if (std::abs(sum_fractions - 100.) > tolerance) {
    std::cerr << "ERRORE: la somma delle frazioni e' " << sum_fractions
              << "% (Ar " << ar_fraction << " + CO2 " << co2_fraction
              << " + H2O " << h2o_fraction << "), deve essere 100%.\n";
    return 1;
  }
  
  // --- Conditions -------------------------------------------
  const double pressure    = AtmosphericPressure; // 760 Torr
  const double temperature = 293.15;              // 20 deg C in Kelvin

  // --- Electric field grid ----------------------------------
  // For Demo, nE = 10, for Production, nE = 20.
  // Logarithmically spaced: 100 V/cm to 100 kV/cm.
  const size_t nE      = 20;
  const double eMin    = 1e5;    // V/cm
  const double eMax    = 1e6; // V/cm
  constexpr bool useLog = true;

  // --- Magnetic field ---------------------------------------
  const double B_mag = 0.0;
  const double wire_angle = 0.0;
  // set the diff compared to HalfPi (passed in degrees)
  const double e_b_angle = Pi * (0.5 - (wire_angle / 180));

  // --- Magboltz collision count -----------------------------
  // ncoll * 1e7 collisions per field point.
  // For Demo, ncoll = 5, for Production, ncoll = 10.
  const int ncoll = 10;

  std::cout << "\n=== Generating table for Ar/CO2/H2O " << ar_fraction << ":" << co2_fraction << ":" << h2o_fraction << " - " << overpressure << " mBar overpressure ===\n";
  MediumMagboltz gas("Ar", ar_fraction, "CO2", co2_fraction, "H2O", h2o_fraction);
  gas.SetTemperature(temperature);
  gas.SetPressure(pressure + overpressure * 0.750062); // Torr
  gas.LoadIonMobility(save_path + "/IonMobility_Ar+_Ar.txt");
  gas.LoadIonMobility(save_path + "/IonMobility_CO2+_CO2.txt");
  gas.SetFieldGrid(eMin, eMax, nE, useLog);
  gas.EnablePenningTransfer();
  gas.EnableDeexcitation();
  gas.EnableThermalMotion(true);
  gas.GenerateGasTable(ncoll);
  
  const std::string eTag = "E_" + SciNotation(eMin) + "_" + SciNotation(eMax);
  const std::string fname = Form("%s/ar_%2.1f_co2_%2.1f_h2o%2.1f_ovP_%3.2f_B_%1.1f_angle_%2.1f_%s.gas",
           save_path.c_str(), ar_fraction, co2_fraction, h2o_fraction, overpressure, B_mag, wire_angle, eTag.c_str());
           
  gas.WriteGasFile(fname.c_str());
  std::cout << "Written: " << fname.c_str() << std::endl;

  return 0;
}
