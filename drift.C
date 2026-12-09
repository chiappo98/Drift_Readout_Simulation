#include <TApplication.h>
#include <TCanvas.h>
#include <TH1D.h>
#include <TGraphErrors.h>
#include <TH1I.h>
#include <TH2D.h>
#include <TF1.h>
#include <TLegend.h>
#include <TGaxis.h>
#include <TStyle.h>
#include <TLatex.h>
#include <TBranch.h>
#include <TFile.h>
#include <TTree.h>
#include <TEllipse.h>
#include <ROOT/RDataFrame.hxx>

#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <cctype>
#include <vector>
#include <algorithm>
#include <cmath>
#include <memory>
#include <random>
#include <utility>

#include <nlohmann/json.hpp>

#include "Garfield/ComponentAnalyticField.hh"
#include "Garfield/AvalancheMC.hh"
#include "Garfield/AvalancheMicroscopic.hh"
// #include "Garfield/ComponentAnsys123.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/TrackHeed.hh"
#include "Garfield/DriftLineRKF.hh"
#include "Garfield/ViewDrift.hh"
#include "Garfield/ViewSignal.hh" 
#include "Garfield/ViewField.hh"
#include "Garfield/ViewCell.hh"
#include "Garfield/ViewMedium.hh"

using namespace Garfield;

struct SimulationConfig {
  std::string particle;
  double energyEv;
  int shaperOrder;
  double shapingTimeNs;
  double gain;
  double asicSaturationMv;
  double thrRise;
  double thrFall;
  double vSense;
  double vField;
  double vMylar;
  double cellW;
  double cellY;
  double dSense;
  double dField;
  double argonPercent;
  double co2Percent;
};

struct SignalInductionConfig {
  bool enabled;
  int numberOfEvents;
  double yMin;
  double yMax;
  bool printCumulative;
  bool plotSignals;
  bool saveWaveforms;
  bool saveRawSignals;
  bool deltaRay;
};

struct SimulationFlags {
  bool plotDrift;
  bool plotField;
  bool plotGasPar;
  bool simTrack;
  bool simDriftRKF;
  SignalInductionConfig signalInduction;
};

double shapingTimeNs = 25.0;

SimulationConfig readConfig(const std::string& configPath) {
  std::ifstream input(configPath);
  if (!input) {
    throw std::runtime_error("Cannot open configuration file: " + configPath);
  }

  const auto config = nlohmann::json::parse(input);
  if (!config.is_object() || !config.contains("particle") ||
      !config["particle"].is_string() || !config.contains("energy_eV") ||
      !config["energy_eV"].is_number() || !config.contains("shaper") ||
      !config["shaper"].is_number_integer() ||
      !config.contains("shaping_time_ns") ||
      !config["shaping_time_ns"].is_number() ||
      !config.contains("gain_mV/fC") || !config["gain_mV/fC"].is_number() ||
      !config.contains("asic_saturation_mV") ||
      !config["asic_saturation_mV"].is_number() ||
      !config.contains("thr_rise") || !config["thr_rise"].is_number() ||
      !config.contains("thr_fall") || !config["thr_fall"].is_number() ||
      !config.contains("vSense") || !config["vSense"].is_number() ||
      !config.contains("vField") || !config["vField"].is_number() ||
      !config.contains("vMylar") || !config["vMylar"].is_number() ||
      !config.contains("cell_w") || !config["cell_w"].is_number() ||
      !config.contains("cell_y") || !config["cell_y"].is_number() ||
      !config.contains("dSense") || !config["dSense"].is_number() ||
      !config.contains("dField") || !config["dField"].is_number() ||
      !config.contains("argon_percent") || !config["argon_percent"].is_number() ||
      !config.contains("co2_percent") || !config["co2_percent"].is_number()) {
    throw std::runtime_error(
        "Configuration is missing a required simulation parameter or has an invalid type.");
  }

  const SimulationConfig result{
      config["particle"].get<std::string>(),
      config["energy_eV"].get<double>(),
      config["shaper"].get<int>(),
      config["shaping_time_ns"].get<double>(),
      config["gain_mV/fC"].get<double>(),
      config["asic_saturation_mV"].get<double>(),
      config["thr_rise"].get<double>(),
      config["thr_fall"].get<double>(),
      config["vSense"].get<double>(),
      config["vField"].get<double>(),
      config["vMylar"].get<double>(),
      config["cell_w"].get<double>(),
      config["cell_y"].get<double>(),
      config["dSense"].get<double>(),
      config["dField"].get<double>(),
      config["argon_percent"].get<double>(),
      config["co2_percent"].get<double>()};
  if (result.particle.empty() || !std::isfinite(result.energyEv) ||
      result.energyEv <= 0.0 ||
      (result.shaperOrder != 0 && result.shaperOrder != 1 && result.shaperOrder != 3) ||
      result.shapingTimeNs < 5.0 || result.shapingTimeNs > 250.0 ||
      result.gain <= 0.0 ||
      result.asicSaturationMv <= 0.0 ||
      result.cellW <= 0.0 || result.cellY <= 0.0 ||
      result.dSense <= 0.0 || result.dField <= 0.0 ||
      result.argonPercent < 0.0 || result.argonPercent > 100.0 ||
      result.co2Percent < 0.0 || result.co2Percent > 100.0 ||
      std::abs(result.argonPercent + result.co2Percent - 100.0) > 1.e-6) {
    throw std::runtime_error(
        "Invalid configuration: check shaper, shaping time, event count, position, positive geometry values, and gas percentages summing to 100.");
  }
  return result;
}

SimulationFlags readSimulationFlags(const std::string& configPath) {
  std::ifstream input(configPath);
  if (!input) {
    throw std::runtime_error("Cannot open simulation configuration file: " + configPath);
  }

  const auto config = nlohmann::json::parse(input);
  if (!config.is_object() || !config.contains("plotDrift") ||
      !config["plotDrift"].is_boolean() || !config.contains("plotField") ||
      !config["plotField"].is_boolean() || !config.contains("plotGasPar") ||
      !config["plotGasPar"].is_boolean() || !config.contains("simTrack") ||
      !config["simTrack"].is_boolean() || !config.contains("simDriftRKF") ||
      !config["simDriftRKF"].is_boolean() || !config.contains("signalInduction") ||
      !config["signalInduction"].is_object() ||
      !config["signalInduction"].contains("enabled") ||
      !config["signalInduction"]["enabled"].is_boolean() ||
      !config["signalInduction"].contains("number_of_events") ||
      !config["signalInduction"]["number_of_events"].is_number_integer() ||
      !config["signalInduction"].contains("y_min") ||
      !config["signalInduction"]["y_min"].is_number() ||
      !config["signalInduction"].contains("y_max") ||
      !config["signalInduction"]["y_max"].is_number() ||
      !config["signalInduction"].contains("print_cumulative") ||
      !config["signalInduction"]["print_cumulative"].is_boolean() ||
      !config["signalInduction"].contains("plot_signals") ||
      !config["signalInduction"]["plot_signals"].is_boolean() ||
      !config["signalInduction"].contains("save_waveforms") ||
      !config["signalInduction"]["save_waveforms"].is_boolean() ||
      !config["signalInduction"].contains("save_raw_signals") ||
      !config["signalInduction"]["save_raw_signals"].is_boolean() ||
      (config["signalInduction"].contains("deltaRay") &&
       !config["signalInduction"]["deltaRay"].is_boolean())) {
    throw std::runtime_error(
        "Simulation config must define the five mode flags and all signalInduction settings with the expected types.");
  }

  const SignalInductionConfig signalInduction{
      config["signalInduction"]["enabled"].get<bool>(),
      config["signalInduction"]["number_of_events"].get<int>(),
      config["signalInduction"]["y_min"].get<double>(),
      config["signalInduction"]["y_max"].get<double>(),
      config["signalInduction"]["print_cumulative"].get<bool>(),
      config["signalInduction"]["plot_signals"].get<bool>(),
      config["signalInduction"]["save_waveforms"].get<bool>(),
      config["signalInduction"]["save_raw_signals"].get<bool>(),
      config["signalInduction"].value("deltaRay", true)};
    if (signalInduction.numberOfEvents < 1 || signalInduction.yMin < 0.0 ||
      signalInduction.yMin > 1.0 || signalInduction.yMax < 0.0 ||
      signalInduction.yMax > 1.0 || signalInduction.yMin > signalInduction.yMax) {
    throw std::runtime_error(
      "signalInduction.number_of_events must be >= 1 and y_min/y_max must satisfy 0 <= y_min <= y_max <= 1.");
  }

  return {config["plotDrift"].get<bool>(),
          config["plotField"].get<bool>(),
          config["plotGasPar"].get<bool>(),
          config["simTrack"].get<bool>(),
          config["simDriftRKF"].get<bool>(),
          signalInduction};
}

std::string formatRootFilenameComponent(double value, int precision = 3) {
  std::ostringstream stream;
  stream << std::fixed << std::setprecision(precision) << std::abs(value);
  std::string result = stream.str();
  while (result.size() > 1 && result.back() == '0') {
    result.pop_back();
  }
  if (!result.empty() && result.back() == '.') {
    result.pop_back();
  }
  return result;
}

std::string buildFieldPlotFilename(const SimulationConfig& config) {
  const std::string ar = formatRootFilenameComponent(config.argonPercent, 0);
  const std::string co2 = formatRootFilenameComponent(config.co2Percent, 0);
  const std::string vField = formatRootFilenameComponent(config.vField);
  const std::string vMylar = formatRootFilenameComponent(config.vMylar);
  const std::string vSense = formatRootFilenameComponent(config.vSense);
  const std::string cellW = formatRootFilenameComponent(config.cellW);
  const std::string cellY = formatRootFilenameComponent(config.cellY);
  const std::string dSense = formatRootFilenameComponent(config.dSense);
  const std::string dField = formatRootFilenameComponent(config.dField);

  return "../results/Ar-" + ar + "_CO2-" + co2 +
         "_vField-" + vField +
         "_vMylar-" + vMylar +
         "_vSense-" + vSense +
         "_cellw-" + cellW +
         "_celly-" + cellY +
         "_dSense-" + dSense +
         "_dField-" + dField +
         ".root";
}

void writeConfigurationSnapshot(const std::string& runNumber,
                                const std::string& configPath,
                                const std::string& simulationConfigPath) {
  const std::string outputPath =
      "../results/run" + runNumber + "_configurations.txt";
  std::ofstream output(outputPath);
  if (!output) {
    throw std::runtime_error("Cannot create configuration snapshot: " + outputPath);
  }

  const auto appendConfig = [&output](const std::string& label,
                                      const std::string& path) {
    std::ifstream input(path);
    if (!input) {
      throw std::runtime_error("Cannot open configuration file: " + path);
    }
    output << "--- " << label << " ---\n";
    output << input.rdbuf();
    if (input.bad()) {
      throw std::runtime_error("Cannot read configuration file: " + path);
    }
    output << "\n\n";
  };

  appendConfig("config.json", configPath);
  appendConfig("simulation.json", simulationConfigPath);
  if (!output) {
    throw std::runtime_error("Failed to write configuration snapshot: " + outputPath);
  }
}

// bool readTransferFunction(Sensor& sensor) {
//   std::ifstream infile;
//   infile.open("mdt_elx_delta.txt", std::ios::in);
//   if (!infile) {
//     std::cerr << "Could not read delta response function.\n";
//     return false;
//   }
//   std::vector<double> times;
//   std::vector<double> values;
//   while (!infile.eof()) {
//     double t = 0., f = 0.;
//     infile >> t >> f;
//     if (infile.eof() || infile.fail()) break;
//     times.push_back(1.e3 * t);
//     values.push_back(f);
//   }
//   infile.close();
//   sensor.SetTransferFunction(times, values);
//   return true;
// }

// This function simulates the response of the front-end electronics (shaper)
double transfer1ord(double time) {
  return -1 * (time / shapingTimeNs) * std::exp(1.0 - time / shapingTimeNs);
}

double transfer3ord(double time) {
  return -1 * std::pow(time / shapingTimeNs, 3) * std::exp(3 * (1.0 - time / shapingTimeNs));
}

double transferVTX(double time) {
  // parameters of the VTX-like response function
  const double vtx_gain = -1 * (39.6 / 40); // [mV/fC]
  const double vtx_n = 3.34;
  const double vtx_tau = 3.06;
  const double vtx_t0 = 1.463; // time offset from the fit
  time-=vtx_t0;
  return time > 0 ? vtx_gain * std::pow(time / (vtx_n * vtx_tau), vtx_n) * std::exp(vtx_n - time / vtx_tau) : 0.0; // [mV]
}

double compute_mean(std::vector<double> v) {
  double sum = std::accumulate(v.begin(), v.end(), 0.0);
  return sum / v.size();
}

double compute_std(std::vector<double> v) {
  double sum = std::accumulate(v.begin(), v.end(), 0.0);
  double mean = sum / v.size();
  double sq_sum = std::inner_product(v.begin(), v.end(), v.begin(), 0.0);
  return std::sqrt(sq_sum / v.size() - mean * mean);
}

int main(int argc, char* argv[]) {
  if (argc < 2 || argc > 4) {
    std::cerr << "Usage: " << argv[0]
              << " <run_number> [config/config.json] [config/simulation.json]" << std::endl;
    return 1;
  }
  const std::string runNumber = argv[1];
  if (runNumber.empty() ||
      !std::all_of(runNumber.begin(), runNumber.end(),
                   [](unsigned char character) { return std::isdigit(character); })) {
    std::cerr << "Run number must contain only digits." << std::endl;
    return 1;
  }
  const std::string configPath = argc >= 3 ? argv[2] : "config/config.json";
  const std::string simulationConfigPath = argc >= 4 ? argv[3] : "config/simulation.json";
  SimulationConfig config;
  SimulationFlags simulationFlags;
  try {
    config = readConfig(configPath);
    simulationFlags = readSimulationFlags(simulationConfigPath);
  } catch (const std::exception& error) {
    std::cerr << "Configuration error: " << error.what() << std::endl;
    return 1;
  }
  try {
    writeConfigurationSnapshot(runNumber, configPath, simulationConfigPath);
  } catch (const std::exception& error) {
    std::cerr << "Configuration snapshot error: " << error.what() << std::endl;
    return 1;
  }
  shapingTimeNs = config.shapingTimeNs;

  int rootArgc = 1;
  char* rootArgv[] = {argv[0], nullptr};
  TApplication app("app", &rootArgc, rootArgv);

  // Setup the gas.
  MediumMagboltz gas;
  // gas.SetTemperature(293.15); //298.15
  // gas.SetPressure(763.7); // 5 mBar overpressure
  // gas.SetComposition("ar", 90., "co2", 10.); //("ar", config.argonPercent, "co2", config.co2Percent);
  // gas.Initialise(true);
  // gas.EnablePenningTransfer();
  // // Set the Penning transfer efficiency.
  // // constexpr double rPenning = 0.51;
  // // constexpr double lambdaPenning = 0.;
  // // gas.EnablePenningTransfer(rPenning, lambdaPenning, "ar");

  MediumMagboltz gas1;
  // gas1.SetTemperature(293.15); //298.15
  // gas1.SetPressure(763.7); // 5 mBar overpressure
  // gas1.SetComposition("ar", 70., "co2", 30.);
  // gas1.Initialise(true);
  // gas1.EnablePenningTransfer();

  MediumMagboltz gas2;
  // gas2.SetTemperature(293.15); //298.15
  // gas2.SetPressure(763.7); // 5 mBar overpressure
  // gas2.SetComposition("ar", 85., "co2", 15.);
  // gas2.Initialise(true);
  // gas2.EnablePenningTransfer();

  // Load gas file with diffusion information (pre-calculated with Magboltz)
  if (!gas.LoadGasFile("/home/student/Software/GARFIELDPP_with_GEANT4_from_source_20260510/Examples/DriftDune/gas_files/ar_90.0_co2_10.0_ovP_5.00_B_0.0_angle_0.0_E_1e0_1e6_ne30.gas")) {
      std::cerr << "Error: Could not load gas file. Ensure it exists." << std::endl;
      return 1;
  }
  if (!gas1.LoadGasFile("/home/student/Software/GARFIELDPP_with_GEANT4_from_source_20260510/Examples/DriftDune/gas_files/ar_co2_70_30.gas")) {
      std::cerr << "Error: Could not load gas file. Ensure it exists." << std::endl;
      return 1;
  }
  if (!gas2.LoadGasFile("/home/student/Software/GARFIELDPP_with_GEANT4_from_source_20260510/Examples/DriftDune/gas_files/ar_co2_85_15.gas")) {
    std::cerr << "Error: Could not load gas file. Ensure it exists." << std::endl;
    return 1;
  }
  // Load the ion mobilities.
  gas.LoadIonMobility("IonMobility_Ar+_Ar.txt");
  gas.LoadIonMobility("IonMobility_CO2+_CO2.txt");

  // Make a component with analytic electric field.
  ComponentAnalyticField cmp;
  cmp.SetMedium(&gas);
  // Wire radius [cm]
  const double dSense = config.dSense;
  const double dField = config.dField;
  // Cell width
  const double cell_w = config.cellW; // y direction
  // Cell thickness
  const double cell_t = config.cellY; // x direction
  // Voltages
  const double vSense = config.vSense;
  const double vField = config.vField;
  const double vMylar = config.vMylar;
  // Add the wire in the centre.
  cmp.AddWire(0, 0, dSense, vSense, "s");
  cmp.AddWire(0, -cell_w/2, dField, vField);
  //cmp.AddWire(0, cell_w/2, dField, vField);
  // Add the Mylar planes.
  cmp.AddPlaneX(-cell_t/2, vMylar);
  cmp.AddPlaneX(cell_t/2, vMylar);

  cmp.EnablePeriodicityY();
  cmp.SetPeriodicityY(cell_w);

  // Create the sensor.
  Sensor sensor(&cmp);
  sensor.AddElectrode(&cmp, "s");
  sensor.SetArea(-cell_t/2,-cell_w/2, -cell_w, cell_t/2, cell_w/2, cell_w);

  ViewDrift driftView;
  ViewField fieldView;
  ViewCell cellView;
  ViewMedium mediumView, mediumView1, mediumView2;


  // --------------------- Simulations ----------------------------------------------------------------------------------//
  const bool plotDrift = simulationFlags.plotDrift;
  const bool plotField = simulationFlags.plotField;
  const bool plotGasPar = simulationFlags.plotGasPar;
  const bool simTrack = simulationFlags.simTrack;
  const bool simDriftRKF = simulationFlags.simDriftRKF;
  const bool signalInduction = simulationFlags.signalInduction.enabled;
  const bool plotSignals = simulationFlags.signalInduction.plotSignals;
  // -------------------------------------------------------------------------------------------------------------------//

  fieldView.SetSensor(&sensor);
  cellView.SetComponent(&cmp);
  mediumView.SetMedium(&gas);
  mediumView1.SetMedium(&gas1);
  mediumView2.SetMedium(&gas2);
  
  if (plotField) {
    const std::string fieldPlotFileName = buildFieldPlotFilename(config);

    DriftLineRKF drift;
    drift.SetSensor(&sensor);
    drift.UseWeightingPotential(true);
    // drift.SetMaximumStepSize();
    drift.RejectKinks(true);
    drift.EnableSignalCalculation(true);
    drift.SetIntegrationAccuracy(1e-9);
    drift.EnableAvalanche(true);
    drift.EnableIonTail(true);

    // TCanvas* cf = new TCanvas("cf", "multi-cell view", 300, 1000);
    // // fieldView.SetArea(-cell_t/2,-cell_w, 0, cell_t/2, cell_w, 0);
    // fieldView.SetCanvas(cf);
    // fieldView.Plot("e","COLZ");

    // Plot Electric Field Map as an explicit histogram so ROOT saves the data.
    const int nFieldBins = 200;
    TH2D* hE = new TH2D("hE", "Electric field magnitude", nFieldBins, -cell_t / 2., cell_t / 2.,
                       nFieldBins, -cell_w / 2., cell_w / 2.);
    hE->SetStats(false);
    hE->GetXaxis()->SetTitle("x [cm]");
    hE->GetYaxis()->SetTitle("y [cm]");
    for (int ix = 1; ix <= nFieldBins; ++ix) {
      const double x = hE->GetXaxis()->GetBinCenter(ix);
      for (int iy = 1; iy <= nFieldBins; ++iy) {
        const double y = hE->GetYaxis()->GetBinCenter(iy);
        double ex = 0., ey = 0., ez = 0., v = 0.;
        Medium* med = nullptr;
        int status = 0;
        sensor.ElectricField(x, y, 0.0, ex, ey, ez, v, med, status);
        const double eMag = std::sqrt(ex * ex + ey * ey + ez * ez);
        hE->SetBinContent(ix, iy, eMag);
      }
    }
    TCanvas* cf1 = new TCanvas("cf1", "single cell E-field view", 700, 800);
    cf1->cd();
    hE->Draw("COLZ");
    gPad->SetLogz(1);
    cf1->Modified();
    cf1->Update();

    // Plot Electric Potential Map as an explicit histogram so ROOT saves the data.
    TH2D* hP = new TH2D("hP", "Electric potential", nFieldBins, -cell_t / 2., cell_t / 2.,
                       nFieldBins, -cell_w / 2., cell_w / 2.);
    hP->SetStats(false);
    hP->GetXaxis()->SetTitle("x [cm]");
    hP->GetYaxis()->SetTitle("y [cm]");
    for (int ix = 1; ix <= nFieldBins; ++ix) {
      const double x = hP->GetXaxis()->GetBinCenter(ix);
      for (int iy = 1; iy <= nFieldBins; ++iy) {
        const double y = hP->GetYaxis()->GetBinCenter(iy);
        const double potential = cmp.ElectricPotential(x, y, 0.0);
        hP->SetBinContent(ix, iy, potential);
      }
    }
    TCanvas* cf11 = new TCanvas("cf11", "single cell potential view", 700, 800);
    cf11->cd();
    hP->Draw("COLZ");
    gPad->SetLogz(0);
    cf11->Modified();
    cf11->Update();


    TCanvas* cf2 = new TCanvas("cf2", "E-field lines", 700, 800);
    fieldView.SetCanvas(cf2);
    cellView.SetCanvas(cf2);
    std::vector<double> line_x, line_y, line_z;
    fieldView.EqualFluxIntervals(
      -0.99*cell_t/2, -0.99*cell_w/2, 0.0,
      -0.99*cell_t/2, +0.99*cell_w/2, 0.0,
      line_x, line_y, line_z, 50
    );
    fieldView.EqualFluxIntervals(
      +0.99*cell_t/2, -0.99*cell_w/2, 0.0,
      +0.99*cell_t/2, +0.99*cell_w/2, 0.0,
      line_x, line_y, line_z, 50
    );
    fieldView.EqualFluxIntervals(
      -0.99*cell_t/2, -0.99*cell_w/2, 0.0,
      +0.99*cell_t/2, -0.99*cell_w/2, 0.0,
      line_x, line_y, line_z, (int)(50 * cell_t / cell_w)
    );
    fieldView.EqualFluxIntervals(
      -0.99*cell_t/2, +0.99*cell_w/2, 0.0,
      +0.99*cell_t/2, +0.99*cell_w/2, 0.0,
      line_x, line_y, line_z, (int)(50 * cell_t / cell_w)
    );
    fieldView.PlotFieldLines(line_x, line_y, line_z);
    cellView.Plot2d();

    std::cout << "checkpoint 1" << std::endl;

    // Generate Drift Velocity Map
    Medium *med;
    const double map_spacing = 0.005;
    const int np_x = (int)(cell_t / map_spacing); 
    const int np_y = (int)(cell_w / map_spacing);
    double xp = 0., yp = 0., zp = 0., t_fin = 0.;
    double e_gain = 0., e_loss = 0., drift_t = 0., i_drift_t = 0., dt_sigma = 0.,
           i_dt_sigma = 0., path_len = 0.;
    int drift_st = 0, i_drift_st = 0;
    std::array<double, 3> e_field = {0., 0., 0.};
    std::array<double, 3> b_field = {0., 0., 0.};
    std::array<double, 3> drift_v = {0., 0., 0.};
    double v_mag = 0.;

    TH2D* h_v = new TH2D("h_v", "Drift Velocity", np_x, -cell_t/2, cell_t/2, np_y, -cell_w/2, cell_w/2);
    TH2D* h_gain = new TH2D("h_gain", "Multiplication Factor", np_x, -cell_t/2, cell_t/2, np_y, -cell_w/2, cell_w/2);
    TH2D* h_loss = new TH2D("h_loss", "Attachment Loss", np_x, -cell_t/2, cell_t/2, np_y, -cell_w/2, cell_w/2);
    TH2D* h_diffusion_l = new TH2D(
        "h_diffusion_l", "Longitudinal Electron Diffusion", np_x,
        -cell_t / 2, cell_t / 2, np_y, -cell_w / 2, cell_w / 2);
    TH2D* h_diffusion_t = new TH2D(
        "h_diffusion_t", "Transverse Electron Diffusion", np_x,
        -cell_t / 2, cell_t / 2, np_y, -cell_w / 2, cell_w / 2);
    TH2D* h_townsend = new TH2D(
        "h_townsend", "Electron Townsend Coefficient", np_x,
        -cell_t / 2, cell_t / 2, np_y, -cell_w / 2, cell_w / 2);
    TH2D* h_attachment = new TH2D(
        "h_attachment", "Electron Attachment Coefficient", np_x,
        -cell_t / 2, cell_t / 2, np_y, -cell_w / 2, cell_w / 2);
    TH2D* h_drift_time = new TH2D("h_drift_time", "Drift Time", np_x, -cell_t/2, cell_t/2, np_y, -cell_w/2, cell_w/2);
    TH2D* h_drift_time_sigma = new TH2D("h_drift_time_sigma", "Arrival Time Spread", np_x, -cell_t/2, cell_t/2, np_y, -cell_w/2, cell_w/2);
    TH2D* h_path_len = new TH2D("h_path_len", "Path Length", np_x, -cell_t/2, cell_t/2, np_y, -cell_w/2, cell_w/2);
    for (TH2D* histogram : {h_diffusion_l, h_diffusion_t, h_townsend,
                            h_attachment}) {
      histogram->SetStats(false);
      histogram->GetXaxis()->SetTitle("x [cm]");
      histogram->GetYaxis()->SetTitle("y [cm]");
    }

    std::cout << "checkpoint 2" << std::endl;

      // map the electron response
    for (int cx = 0; cx < np_x; cx++) {
      std::cout << "Mapping drift velocity: " << (cx + 1) << "/" << np_x << std::endl;
      xp = h_v->GetXaxis()->GetBinCenter(cx + 1);
      for (int cy = 0; cy < np_y; cy++) {
        yp = h_v->GetYaxis()->GetBinCenter(cy + 1);

        // 7-1 get the E and B field components for
        sensor.MagneticField(xp, yp, zp, b_field[0], b_field[1], b_field[2], drift_st);
        sensor.ElectricField(xp, yp, zp, e_field[0], e_field[1], e_field[2], med, drift_st);
        if (drift_st != 0) {
          // drift_map.FillLUT(blank_vec); // fill with the blank vector
          continue;
        }
        med->ElectronVelocity(e_field[0], e_field[1], e_field[2], b_field[0],
                              b_field[1], b_field[2], drift_v[0], drift_v[1],
                              drift_v[2]);
        v_mag = 1e4*std::sqrt(drift_v[0]*drift_v[0]+drift_v[1]*drift_v[1]+drift_v[2]*drift_v[2]);
        h_v->SetBinContent(cx + 1, cy + 1, v_mag);

        double dl = 0., dt = 0.;
        if (med->ElectronDiffusion(e_field[0], e_field[1], e_field[2],
                                   b_field[0], b_field[1], b_field[2], dl, dt)) {
          if (std::isfinite(dl)) {
            h_diffusion_l->SetBinContent(cx + 1, cy + 1, dl);
          }
          if (std::isfinite(dt)) {
            h_diffusion_t->SetBinContent(cx + 1, cy + 1, dt);
          }
        }
        double alpha = 0.;
        if (med->ElectronTownsend(e_field[0], e_field[1], e_field[2],
                                  b_field[0], b_field[1], b_field[2], alpha) &&
            std::isfinite(alpha)) {
          h_townsend->SetBinContent(cx + 1, cy + 1, alpha);
        }
        double eta = 0.;
        if (med->ElectronAttachment(e_field[0], e_field[1], e_field[2],
                                    b_field[0], b_field[1], b_field[2], eta) &&
            std::isfinite(eta)) {
          h_attachment->SetBinContent(cx + 1, cy + 1, eta);
        }

        drift.DriftElectron(xp, yp, zp, 0.);   //THIS step takes a long time, disable if unnecessary
        path_len = drift.GetPathLength();
        drift_t = drift.GetDriftTime();
        dt_sigma = drift.GetArrivalTimeSpread();
        e_gain = drift.GetGain();
        e_loss = drift.GetLoss();
        h_gain->SetBinContent(cx + 1, cy + 1, e_gain);
        h_loss->SetBinContent(cx + 1, cy + 1, e_loss);
        h_drift_time->SetBinContent(cx + 1, cy + 1, drift_t);
        h_drift_time_sigma->SetBinContent(cx + 1, cy + 1, dt_sigma);
        h_path_len->SetBinContent(cx + 1, cy + 1, path_len);
      }
    }
    std::cout << "checkpoint 3" << std::endl;
    gPad->SetLogz(0);
    TCanvas* c_v = new TCanvas("c_v", "Drift Velocity Map", 700, 800);
    c_v->cd();
    c_v->SetRightMargin(0.15);
    h_v->SetStats(false);
    h_v->Draw("colz");
    h_v->SetMaximum(50.);
    h_v->GetXaxis()->SetTitle("x (cm)");
    h_v->GetYaxis()->SetTitle("y (cm)");
    c_v->SetRealAspectRatio();

    TCanvas* c_diffusion =
        new TCanvas("c_diffusion", "Electron Diffusion Map", 1400, 700);
    c_diffusion->Divide(2, 1);
    c_diffusion->cd(1);
    h_diffusion_l->GetZaxis()->SetTitle("D_{L} [cm^{1/2}]");
    h_diffusion_l->Draw("COLZ");
    c_diffusion->cd(2);
    h_diffusion_t->GetZaxis()->SetTitle("D_{T} [cm^{1/2}]");
    h_diffusion_t->Draw("COLZ");

    TCanvas* c_townsend =
        new TCanvas("c_townsend", "Electron Townsend Coefficient Map", 700, 800);
    h_townsend->GetZaxis()->SetTitle("#alpha [cm^{-1}]");
    h_townsend->Draw("COLZ");

    TCanvas* c_attachment =
        new TCanvas("c_attachment", "Electron Attachment Coefficient Map",
                    700, 800);
    h_attachment->GetZaxis()->SetTitle("#eta [cm^{-1}]");
    h_attachment->Draw("COLZ");

    // Output File Path
    //const std::string outFilePath = "../plot/mylar/0.7w-0.6h_1550m-1950f_noComsol.root";
    // const std::string outFilePath = "../plot/mesh/0.7w-0.6h_1550m-1950f_0.2p-0.05d.root";

    // Save to file
    TFile fieldFile(fieldPlotFileName.c_str(), "RECREATE");
    cf1->Write();
    cf11->Write();
    cf2->Write();
    c_v->Write();
    c_diffusion->Write();
    c_townsend->Write();
    c_attachment->Write();
    h_v->Write();
    h_gain->Write();
    h_loss->Write();
    h_diffusion_l->Write();
    h_diffusion_t->Write();
    h_townsend->Write();
    h_attachment->Write();
    h_drift_time->Write();
    h_drift_time_sigma->Write();
    h_path_len->Write();
    fieldFile.Close();
    std::cout << "Saved field plot to file " << fieldPlotFileName << std::endl;

  }
  if (plotGasPar) {
    const std::string gasPlotFileName = "../results/gasParameters.root";
    TCanvas* cm = new TCanvas("cm", "Electron Drift Velocity", 1800, 600);
    cm->Divide(3,1);

    TPad* p1 = (TPad*)cm->cd(1);
    mediumView.SetCanvas(p1);
    mediumView.PlotElectronVelocity('e');
    TLatex l1; l1.SetTextAlign(13); l1.DrawLatexNDC(0.3, 0.5, "Ar-CO_{2} 90-10"); 
    TPad* p2 = (TPad*)cm->cd(2);
    mediumView2.SetCanvas(p2);
    mediumView2.PlotElectronVelocity('e');
    TLatex l2; l2.SetTextAlign(13); l2.DrawLatexNDC(0.3, 0.5, "Ar-CO_{2} 85-15"); 
    TPad* p3 = (TPad*)cm->cd(3);
    mediumView1.SetCanvas(p3);
    mediumView1.PlotElectronVelocity('e');
    TLatex l3; l3.SetTextAlign(13); l3.DrawLatexNDC(0.3, 0.5, "Ar-CO_{2} 70-30"); 

    TCanvas* cA = new TCanvas("cA", "Transport Parameters", 1800, 600);
    cA->Divide(3,1);
    
    TPad* pA1 = (TPad*)cA->cd(1);
    mediumView.SetCanvas(pA1);
    mediumView.PlotElectronDiffusion('e');
    TLatex lA1; lA1.SetTextAlign(13); lA1.DrawLatexNDC(0.3, 0.3, "Ar-CO_{2} 90-10"); 
    TPad* pA2 = (TPad*)cA->cd(2);
    mediumView2.SetCanvas(pA2);
    mediumView2.PlotElectronDiffusion('e');
    TLatex lA2; lA2.SetTextAlign(13); lA2.DrawLatexNDC(0.3, 0.3, "Ar-CO_{2} 85-15"); 
    TPad* pA3 = (TPad*)cA->cd(3);
    mediumView1.SetCanvas(pA3);
    mediumView1.PlotElectronDiffusion('e');
    TLatex lA3; lA3.SetTextAlign(13); lA3.DrawLatexNDC(0.3, 0.3, "Ar-CO_{2} 70-30"); 

    TFile gasFile(gasPlotFileName.c_str(), "RECREATE");
    cm->Write();
    cA->Write();
    gasFile.Close();
    std::cout << "Saved gas parameter plots to file " << gasPlotFileName << std::endl;
  }
  if (plotDrift) {

    TCanvas* c1 = new TCanvas("c1", "Wire Amplification", 800, 600);

    ViewDrift* driftView_wire = new ViewDrift();
    driftView_wire->SetCanvas(c1);

    AvalancheMicroscopic* aval_wire = new AvalancheMicroscopic();
    aval_wire->SetSensor(&sensor);
    aval_wire->EnablePlotting(driftView_wire, 1);

    // Start electron close to the wire (0.02 cm) to see the avalanche quickly
    double x0 = -0.7*cell_t/2, y0 = -cell_w/2, z0 = 0.0, t0 = 0.0, e0 = 0.0;
    aval_wire->AvalancheElectron(x0, y0, z0, t0, e0, 0, 0, 0);

    int ne, ni;
    aval_wire->GetAvalancheSize(ne, ni);
    std::cout << "Number of final electrons created near the wire: " << ne << std::endl;

    if(ne > 0) driftView_wire->Plot(true);
    c1->SaveAs("AvalancheMicroscopic_Wire_Line.png");

  }
  if (simTrack) {

    TrackHeed *track = new TrackHeed();
    track->SetParticle(config.particle);
    track->SetEnergy(config.energyEv);
    track->SetSensor(&sensor);

    // Initial position and direction
    double x0 = -0.7*cell_t/2, y0 = -cell_w/2, z0 = 0.0, t0 = 0.0;
    double dx0 = 0.0, dy0 = 1.0, dz0 = 0.0;

    // TH1I *h_Ncl = new TH1I("h_Ncl_A", "Number of primary clusters", 100, 0, 100);
    TH1D *h_clX = new TH1D("h_clX_A", "Cluster position X; X [cm]", 100, -2.0, 2.0);
    TH1D *h_clY = new TH1D("h_clY_A", "Cluster position Y; Y [cm]", 100, -2.0, 2.0);
    TH1D *h_clZ = new TH1D("h_clZ_A", "Cluster position Z; Z [cm]", 100, -2.0, 2.0);
    // TH1D *h_clDistance = new TH1D("h_clDistance_A", "Cluster distance; Distance [cm]", 100, 0.0, 0.5);

    TH1I *h_Ncl = new TH1I("h_Ncl", "Number of primary clusters; Number of primary cluster", 100, 0, 100);
    TH1D *h_clDistance = new TH1D("h_clDistance", "Cluster distance; Distance [cm]", 100, 0.0, 0.5);

    TH1I *h_Nsec = new TH1I("h_Nsec", "Number of secondary electrons; Number of secondary electrons", 40, 0, 40);
    TH1D *h_dE = new TH1D("h_dE", "Deposited energy in primary cluster; Energy deposit in primary clusters [eV]", 250, 0.0, 1000.0);
    TH1D *h_tot_dE = new TH1D("h_tot_dE", "Total deposited energy by particle; Total Energy deposit per particle [eV]", 200, 0.0, 10000.0);
    TH2D *h_dE_vs_Nsec = new TH2D("h_dE_vs_Nsec", "dE vs N secondary; Energy [eV]; N Secondary", 100, 0.0, 1000.0, 40, 0, 40);


    int Ntimes = 10000;
    for(int iSim = 0; iSim < Ntimes; iSim++) {
        if(iSim % 1000 == 0) std::cout << " Simulating event " << iSim << " / " << Ntimes << std::endl;
        
        track->NewTrack(x0, y0, z0, t0, dx0, dy0, dz0);
        const auto& clusters = track->GetClusters();
        
        h_Ncl->Fill(clusters.size());
        double totE = 0.0;

        for(size_t iCl = 1; iCl < clusters.size(); iCl++) {
            h_clX->Fill(clusters[iCl].x);
            h_clY->Fill(clusters[iCl].y);
            h_clZ->Fill(clusters[iCl].z);

            double dX = clusters[iCl].x - clusters[iCl-1].x;
            double dY = clusters[iCl].y - clusters[iCl-1].y;
            double dZ = clusters[iCl].z - clusters[iCl-1].z;
            h_clDistance->Fill(sqrt(dX*dX + dY*dY + dZ*dZ));

            int nElectrons = clusters[iCl].electrons.size();
            double energy = clusters[iCl].energy;
            h_Nsec->Fill(nElectrons);
            h_dE->Fill(energy);
            h_dE_vs_Nsec->Fill(energy, nElectrons);
            totE += energy;
        }
        h_tot_dE->Fill(totE);
    }

    TCanvas *cA = new TCanvas("cA", "Particle Info", 1200, 500);

    cA->Divide(3, 1);
    cA->cd(1); h_clX->Draw(); 
    cA->cd(2); h_clY->Draw();
    cA->cd(3); h_clZ->Draw(); 
    cA->SaveAs("particle_info.png");


    TCanvas *cC = new TCanvas("cC", "Part C: Energy", 1600, 800);
    cC->Divide(3, 2);
    cC->cd(1); h_Ncl->Draw(); TF1 *f_Ncl = new TF1("f_Ncl", "gaus"); h_Ncl->Fit(f_Ncl, "Q"); h_Ncl->Draw();
    cC->cd(2); gPad->SetLogy(); h_Nsec->Draw();
    cC->cd(3); h_clDistance->Draw(); TF1 *f_clDistance = new TF1("f_clDistance", "expo"); h_clDistance->Fit(f_clDistance, "Q");
    cC->cd(4); h_dE->GetXaxis()->SetRangeUser(0.0, 100.0); h_dE->Draw();
    double E_mpv = h_tot_dE->GetBinCenter(h_tot_dE->GetMaximumBin());
    TF1 *f_E = new TF1("f_E", "gaus", 0.6*E_mpv, 1.4*E_mpv);
    cC->cd(5); h_tot_dE->Fit(f_E, "RQ"); h_tot_dE->Draw();
    cC->cd(6); gPad->SetLogz(); h_dE_vs_Nsec->Draw("colz");
    
    cC->SaveAs("track_info.png");

    double cl_size_mu, cl_size_std, E_mu, E_std;
    cl_size_mu = f_Ncl->GetParameter(1);
    cl_size_std = f_Ncl->GetParameter(2);
    E_mu = f_E->GetParameter(1);
    E_std = f_E->GetParameter(2);

    std::cout << "ratio $\\sigma / \\mu$ for: " << std::endl;
    std::cout << "cluster size -> " << cl_size_std/cl_size_mu << std::endl;
    std::cout << "total energy -> " << E_std/E_mu << std::endl;
  }
  if (simDriftRKF) {
    int N_events = 1;
    int repetitions = 2;

    // Define ionizing track (muon)
    TrackHeed* track_rkf = new TrackHeed();
    track_rkf->SetParticle(config.particle);
    track_rkf->SetEnergy(config.energyEv);
    track_rkf->SetSensor(&sensor);

    // Define Drift method (RKF is deterministic/smooth)
    DriftLineRKF* drift_RKF = new DriftLineRKF();
    drift_RKF->SetSensor(&sensor);
    drift_RKF->EnableIonTail();

    ViewDrift* driftView_rkf = new ViewDrift();
    
    if (N_events == 1) {
         
      // Connect plotting to both track and drift objects
      track_rkf->EnablePlotting(driftView_rkf);
      drift_RKF->EnablePlotting(driftView_rkf);

      repetitions = 1;
    }
         
    TGraphErrors *gr = new TGraphErrors();
    
    for (double e = 0.; e < N_events; ++e ) {
      // Initial track parameters: passing horizontally above the wire
      if (N_events==1) e=.9;
      double x1 = -cell_t/2, y1 = -(e/N_events) * cell_w/2, z1 = 0.0, t1 = 0.0;
      double dx1 = 1.0, dy1 = 0.0, dz1 = 0.0;
      // double x1 = -(e/N_events) * cell_t/2, y1 = -cell_w/2, z1 = 0.0, t1 = 0.0;
      // double dx1 = 0.0, dy1 = 1.0, dz1 = 0.0;
  
      std::vector<double> t_spread, distance;
      for (int r = 0; r < repetitions; ++r) {
        track_rkf->NewTrack(x1, y1, z1, t1, dx1, dy1, dz1);

        // Extract and drift electrons from primary clusters
        const auto& clusters_rkf = track_rkf->GetClusters();
        for (const auto& cl : clusters_rkf) {
            for (const auto& electron : cl.electrons) {
                drift_RKF->DriftElectron(electron.x, electron.y, electron.z, electron.t);
                // drift_RKF->DriftIon(electron.x, electron.y, electron.z, electron.t);
            }
        }
        t_spread.push_back(drift_RKF->GetArrivalTimeSpread()); // ns
        distance.push_back((e/N_events) * cell_w/2);
      }
      if (N_events>1) {
        gr->SetPoint((int)(e), compute_mean(distance), compute_mean(t_spread));
        gr->SetPointError((int)(e), compute_std(distance), compute_std(t_spread));
      }
      if (N_events == 1) {
        TCanvas* cRKF = new TCanvas("cRKF", "RKF Drift Lines", 600, 600);
        driftView_rkf->SetCanvas(cRKF);

        const bool twod = true;
        driftView_rkf->SetArea(-cell_t/2,-cell_w/2, cell_t/2, cell_w/2);
        driftView_rkf->Plot(twod);
        cellView.SetCanvas(cRKF);
        cellView.Plot2d();
        cRKF->SaveAs("RKF_Drift_Line.png");

        std::cout << " " << std::endl;
        std::cout << "Arrival time spread (ns): " << drift_RKF->GetArrivalTimeSpread() << std::endl;
        std::cout << "Gain: " << drift_RKF->GetGain() << std::endl;
        std::cout << "Loss: " << drift_RKF->GetLoss() << std::endl;

      }
    }
    if (N_events>1) {
      TCanvas *cts = new TCanvas("cts", "Diffusion", 700, 500);
      cts->cd();
      gr->GetXaxis()->SetTitle("distance (cm)");
      gr->GetYaxis()->SetTitle("time spread (ns)");
      gr->Draw("APL");
    }
  }
  if (signalInduction) {

    std::vector<double> v_totalCharge, v_q_peak, v_t_peak, v_t_rise, v_t_fall;
    std::vector<double> v_x1, v_y1, v_z1, v_dx1, v_dy1, v_dz1;
    std::vector<int> v_nPrimaries;
    std::vector<std::vector<double>> v_clusterX, v_clusterY, v_clusterZ, v_clusterT,
        v_clusterE;
    std::vector<std::vector<std::vector<double>>> v_clusterElectronX,
        v_clusterElectronY, v_clusterElectronZ, v_clusterElectronT,
        v_clusterElectronE;
    std::vector<std::vector<int>> v_clusterElectrons;
    std::vector<std::vector<double>> v_electronX, v_electronY, v_electronZ,
        v_electronT;

    double nbins = 2500; 
    double tStep = 1; //ns
    double tStart = 0.0;

    TCanvas* c1 = nullptr;
    TH1* ht = nullptr;
    TH1D* rawSignal = new TH1D("rawSignal", "Raw signal;Time [ns];Signal [fC]", static_cast<int>(nbins), tStart, tStart + nbins * tStep);
    TH1D* shapedSignal = new TH1D("shapedSignal", "Shaped signal;Time [ns];Signal [fC]", static_cast<int>(nbins), tStart, tStart + nbins * tStep);

    const bool saveWaveforms = simulationFlags.signalInduction.saveWaveforms;
    const bool saveRawSignals = simulationFlags.signalInduction.saveRawSignals;
    const std::string waveformPath = "../results/run" + runNumber + "_waveform.root";
    const std::string rawSignalPath = "../results/run" + runNumber + "_raw_signal.root";
    std::unique_ptr<TFile> waveformFile;
    std::unique_ptr<TFile> rawSignalFile;
    TTree* waveformTree = nullptr;
    TTree* rawSignalTree = nullptr;
    ULong64_t waveformEvent = 0;
    ULong64_t rawSignalEvent = 0;
    std::vector<float> shapedWaveform;
    std::vector<float> rawSignalSamples;
    if (saveWaveforms) {
      waveformFile = std::make_unique<TFile>(waveformPath.c_str(), "RECREATE");
      if (waveformFile->IsZombie()) {
        std::cerr << "Cannot create waveform file: " << waveformPath << std::endl;
        return 1;
      }
      waveformFile->SetCompressionLevel(4);
      waveformFile->cd();
      waveformTree = new TTree("waveforms", "Shaped waveform for each event");
      waveformTree->SetAutoFlush(-30000000);
      waveformTree->Branch("event", &waveformEvent);
      TBranch* waveformBranch = waveformTree->Branch("waveform", &shapedWaveform);
      waveformBranch->SetBasketSize(64 * 1024);
      TBranch* rawSignalBranch =
          waveformTree->Branch("raw_signal", &rawSignalSamples);
      rawSignalBranch->SetBasketSize(64 * 1024);
    }
    if (saveRawSignals) {
      rawSignalFile = std::make_unique<TFile>(rawSignalPath.c_str(), "RECREATE");
      if (rawSignalFile->IsZombie()) {
        std::cerr << "Cannot create raw signal file: " << rawSignalPath << std::endl;
        return 1;
      }
      rawSignalFile->SetCompressionLevel(4);
      rawSignalFile->cd();
      rawSignalTree = new TTree("raw_signals", "Raw current signal for each event");
      rawSignalTree->SetAutoFlush(-30000000);
      rawSignalTree->Branch("event", &rawSignalEvent);
      TBranch* rawSignalBranch = rawSignalTree->Branch("raw_signal", &rawSignalSamples);
      rawSignalBranch->SetBasketSize(64 * 1024);
    }

    sensor.SetTimeWindow(tStart, tStep, nbins);

    // Define ionizing track (muon)
    TrackHeed* track_ind = new TrackHeed();
    track_ind->SetParticle(config.particle);
    track_ind->SetEnergy(config.energyEv);
    track_ind->SetSensor(&sensor);

    // Define Drift method (RKF is deterministic/smooth)
    DriftLineRKF* drift_ind = new DriftLineRKF();
    drift_ind->SetSensor(&sensor);
    drift_ind->EnableIonTail();
    drift_ind->UseWeightingPotential(true);
    drift_ind->RejectKinks(true);
    drift_ind->SetIntegrationAccuracy(1e-9);
    
    ViewDrift* driftView_rkf = new ViewDrift();
    
    // Connect plotting to both track and drift objects
    track_ind->EnablePlotting(driftView_rkf);
    drift_ind->EnablePlotting(driftView_rkf);
    
    if (!simulationFlags.signalInduction.deltaRay) {
      track_ind->DisableDeltaElectronTransport();
    }

    //track_ind->EnableCoulombScattering();

    std::random_device randomSeed;
    std::mt19937 randomEngine(randomSeed());
    std::uniform_real_distribution<double> positionDistribution(
      simulationFlags.signalInduction.yMin, simulationFlags.signalInduction.yMax);
    constexpr int maxSignalCanvases = 20;
    const int signalCanvasCount = std::min(
        simulationFlags.signalInduction.numberOfEvents, maxSignalCanvases);

    for (int iEvent = 0; iEvent < simulationFlags.signalInduction.numberOfEvents; ++iEvent) {
      const bool plotEventCanvas = plotSignals && iEvent < maxSignalCanvases;
      const int progressStep = std::max(1, simulationFlags.signalInduction.numberOfEvents / 10);
      if (iEvent % progressStep == 0) {
        std::cout << "Simulating event " << iEvent + 1 << " / "
                  << simulationFlags.signalInduction.numberOfEvents << std::endl;
      }
      if (iEvent > 0) sensor.ClearSignal();
      const double position = simulationFlags.signalInduction.yMin == simulationFlags.signalInduction.yMax
                  ? simulationFlags.signalInduction.yMin
                  : positionDistribution(randomEngine);
      const double x1 = -cell_t/2;
      const double y1 = - position * cell_w/2;
      const double z1 = 0.0;
      const double t1 = 0.0;
      const double dx1 = 1.0;
      const double dy1 = 0.0;
      const double dz1 = 0.0;
      track_ind->NewTrack(x1, y1, z1, t1, dx1, dy1, dz1);
      const auto& clusters_ind = track_ind->GetClusters();
      std::vector<double> eventClusterX, eventClusterY, eventClusterZ, eventClusterT,
          eventClusterE;
      std::vector<int> eventClusterElectrons;
      std::vector<std::vector<double>> eventClusterElectronX, eventClusterElectronY,
          eventClusterElectronZ, eventClusterElectronT, eventClusterElectronE;
      std::vector<double> eventElectronX, eventElectronY, eventElectronZ, eventElectronT;
      eventClusterX.reserve(clusters_ind.size());
      eventClusterY.reserve(clusters_ind.size());
      eventClusterZ.reserve(clusters_ind.size());
      eventClusterT.reserve(clusters_ind.size());
      eventClusterE.reserve(clusters_ind.size());
      eventClusterElectrons.reserve(clusters_ind.size());
      eventClusterElectronX.reserve(clusters_ind.size());
      eventClusterElectronY.reserve(clusters_ind.size());
      eventClusterElectronZ.reserve(clusters_ind.size());
      eventClusterElectronT.reserve(clusters_ind.size());
      eventClusterElectronE.reserve(clusters_ind.size());
      for (const auto& cl : clusters_ind) {
        eventClusterX.push_back(cl.x);
        eventClusterY.push_back(cl.y);
        eventClusterZ.push_back(cl.z);
        eventClusterT.push_back(cl.t);
        eventClusterE.push_back(cl.energy);
        eventClusterElectrons.push_back(static_cast<int>(cl.electrons.size()));
        eventClusterElectronX.emplace_back();
        eventClusterElectronY.emplace_back();
        eventClusterElectronZ.emplace_back();
        eventClusterElectronT.emplace_back();
        eventClusterElectronE.emplace_back();
        auto& electronX = eventClusterElectronX.back();
        auto& electronY = eventClusterElectronY.back();
        auto& electronZ = eventClusterElectronZ.back();
        auto& electronT = eventClusterElectronT.back();
        auto& electronE = eventClusterElectronE.back();
        electronX.reserve(cl.electrons.size());
        electronY.reserve(cl.electrons.size());
        electronZ.reserve(cl.electrons.size());
        electronT.reserve(cl.electrons.size());
        electronE.reserve(cl.electrons.size());
        for (const auto& electron : cl.electrons) {
          electronX.push_back(electron.x);
          electronY.push_back(electron.y);
          electronZ.push_back(electron.z);
          electronT.push_back(electron.t);
          electronE.push_back(electron.e);
          eventElectronX.push_back(electron.x);
          eventElectronY.push_back(electron.y);
          eventElectronZ.push_back(electron.z);
          eventElectronT.push_back(electron.t);
          drift_ind->DriftElectron(electron.x, electron.y, electron.z, electron.t);
          drift_ind->DriftIon(electron.x, electron.y, electron.z, electron.t);
        }
      }
      v_nPrimaries.push_back(static_cast<int>(clusters_ind.size()));
      v_clusterX.push_back(std::move(eventClusterX));
      v_clusterY.push_back(std::move(eventClusterY));
      v_clusterZ.push_back(std::move(eventClusterZ));
      v_clusterT.push_back(std::move(eventClusterT));
      v_clusterE.push_back(std::move(eventClusterE));
      v_clusterElectrons.push_back(std::move(eventClusterElectrons));
      v_clusterElectronX.push_back(std::move(eventClusterElectronX));
      v_clusterElectronY.push_back(std::move(eventClusterElectronY));
      v_clusterElectronZ.push_back(std::move(eventClusterElectronZ));
      v_clusterElectronT.push_back(std::move(eventClusterElectronT));
      v_clusterElectronE.push_back(std::move(eventClusterElectronE));
      v_electronX.push_back(std::move(eventElectronX));
      v_electronY.push_back(std::move(eventElectronY));
      v_electronZ.push_back(std::move(eventElectronZ));
      v_electronT.push_back(std::move(eventElectronT));

      if (saveRawSignals || saveWaveforms) {
        rawSignalSamples.clear();
        rawSignalSamples.reserve(static_cast<std::size_t>(nbins));
        for (int i = 0; i < nbins; ++i) {
          rawSignalSamples.push_back(static_cast<float>(sensor.GetSignal("s", i)));
        }
        if (saveRawSignals) {
          rawSignalEvent = static_cast<ULong64_t>(iEvent + 1);
          rawSignalTree->Fill();
        }
      }

      if (plotEventCanvas) {
        const std::string canvasName = "c1_event_" + std::to_string(iEvent + 1);
        c1 = new TCanvas(canvasName.c_str(), "Induction Signals", 1200, 800);
        c1->Divide(2, 2);

        TPad* pad1 = (TPad*)c1->cd(1);
        driftView_rkf->SetCanvas(pad1);
        const bool twod = true;
        driftView_rkf->SetArea(-cell_t/2,-cell_w/2, cell_t/2, cell_w/2);
        driftView_rkf->Plot(twod);
        driftView_rkf->SetColourElectrons(kBlue);
        driftView_rkf->SetColourIons(kRed);   
        cellView.SetCanvas(pad1);
        cellView.Plot2d();

        int maxClusterElectrons = 0;
        for (const auto& cluster : clusters_ind) {
          maxClusterElectrons =
              std::max(maxClusterElectrons, static_cast<int>(cluster.electrons.size()));
        }
        if (!clusters_ind.empty() && maxClusterElectrons > 0) {
          const double maxClusterRadius = 0.05 * std::min(cell_t, cell_w);
          pad1->cd();
          pad1->Update();
          const double xRange = pad1->GetUxmax() - pad1->GetUxmin();
          const double yRange = pad1->GetUymax() - pad1->GetUymin();
          const double xPixelsPerUnit =
              std::abs(pad1->XtoPixel(pad1->GetUxmax()) -
                       pad1->XtoPixel(pad1->GetUxmin())) /
              xRange;
          const double yPixelsPerUnit =
              std::abs(pad1->YtoPixel(pad1->GetUymax()) -
                       pad1->YtoPixel(pad1->GetUymin())) /
              yRange;
          if (xPixelsPerUnit > 0.0 && yPixelsPerUnit > 0.0) {
            for (const auto& cluster : clusters_ind) {
              const double radiusX =
                  maxClusterRadius * cluster.electrons.size() / maxClusterElectrons;
              const double radiusY = radiusX * xPixelsPerUnit / yPixelsPerUnit;
              TEllipse clusterMarker(cluster.x, cluster.y, radiusX, radiusY);
              clusterMarker.SetLineColor(kOrange + 1);
              clusterMarker.SetLineWidth(2);
              clusterMarker.SetFillStyle(0);
              clusterMarker.DrawClone("same");
            }
          }

          TLatex* texCluster = new TLatex();
          texCluster->SetNDC(true);
          texCluster->SetTextColor(kBlack);
          texCluster->SetTextSize(0.035);
          texCluster->DrawLatex(0.3, 0.72,
                               Form("Largest cluster: %d electrons",
                                    maxClusterElectrons));

          pad1->Modified();
          pad1->Update();
        }

        // TLatex* tex = new TLatex();
        // tex->SetNDC(true);
        // tex->DrawLatex(0.2, 0.85, Form("Arrival time spread: %.1f ns", drift_ind->GetArrivalTimeSpread()));

        c1->cd(2);
        gStyle->SetLineWidth(1);
        sensor.PlotSignal("s",(TPad*)c1->GetPad(2),"tei");

        TLegend* leg = new TLegend(0.65, 0.15, 0.8, 0.33);
        TPad* pad2 = (TPad*)c1->GetPad(2);
        ht = (TH1*)pad2->GetPrimitive("hSignal__0");
        TH1* he = (TH1*)pad2->GetPrimitive("hSignalElectrons__0");
        TH1* hi = (TH1*)pad2->GetPrimitive("hSignalIons__0");
        ht->SetLineWidth(2);
        he->SetLineWidth(2);
        hi->SetLineWidth(2);
        ht->GetXaxis()->SetRangeUser(0.0, 1500.0);
        he->GetXaxis()->SetRangeUser(0.0, 1500.0);
        hi->GetXaxis()->SetRangeUser(0.0, 1500.0);
        leg->AddEntry(ht, "total", "l");
        leg->AddEntry(he, "electron", "l");
        leg->AddEntry(hi, "ion", "l");
        leg->Draw();
        pad2->Modified();
        pad2->Update();
      } else {
        rawSignal->Reset();
        for (int i = 0; i < nbins; ++i) {
          rawSignal->SetBinContent(i + 1, sensor.GetSignal("s", i));
        }
        ht = rawSignal;
      }

      // --- COMPUTE CUMULATIVE CHARGE DISTRIBUTION
      TH1* hch = (TH1*) ht->Clone("hch");
      std::vector<double> totCharge = {0};
      double totalCharge = 0;
      for (int i = 1; i <= hch->GetNbinsX(); ++i) {
        const double binCharge = std::abs(ht->GetBinContent(i)) * tStep;
        totalCharge += binCharge;
        totCharge.push_back(totalCharge);
        hch -> SetBinContent(i, totCharge[i]);
      }
      if (simulationFlags.signalInduction.printCumulative) {
        double charge99 = 0.9 * totalCharge;
        auto it = std::find_if(totCharge.begin(), totCharge.end(),
                            [charge99](double v) { return v > charge99; });
        int bin99 = std::distance(totCharge.begin(), it);

        TCanvas* c2 = new TCanvas("c2", "Cumulative Signal Charge", 600, 500);
        c2->cd();
        hch->Draw();

        double ychmin = gPad->GetUymin(); // current y-range of the pad (after Draw())
        double ychmax = gPad->GetUymax();
        double t99 = hch->GetBinCenter(bin99);
        TLine* line = new TLine(t99, ychmin, t99, ychmax);
        line->SetLineColor(kRed);
        line->SetLineWidth(2);
        line->SetLineStyle(2); // dashed
        line->Draw();
        gPad->Modified();
        gPad->Update();

        std::cout << " " << std::endl;
        std::cout << "t99: " << t99 << std::endl;
        std::cout << "charge99: " << charge99 << std::endl;
      }

      const auto transferFunction = config.shaperOrder == 0
                     ? transferVTX
                     : config.shaperOrder == 1 ? transfer1ord : transfer3ord;
      sensor.SetTransferFunction(transferFunction);
      sensor.ConvoluteSignal("s");
      if (saveWaveforms) {
        waveformEvent = static_cast<ULong64_t>(iEvent + 1);
        shapedWaveform.clear();
        shapedWaveform.reserve(static_cast<std::size_t>(nbins));
        for (int i = 0; i < nbins; ++i) {
          shapedWaveform.push_back(static_cast<float>(sensor.GetSignal("s", i)));
        }
        waveformTree->Fill();
      }

      const double gain = config.shaperOrder == 0 ? 1.0 : config.gain;
      double eventPeak = 0.0;
      int eventPeakBin = 0;
      double eventTRise = -1.0;
      double eventTFall = -1.0;
      bool riseThresholdCrossed = false;
      for (int i = 0; i < nbins; ++i) {
        const double signal = sensor.GetSignal("s", i);
        const bool isPeak = signal > eventPeak;
        if (i == 0 || isPeak) {
          eventPeak = signal;
          eventPeakBin = i;
        }
        const double sampleTime = tStart + (i + 0.5) * tStep;
        const bool crossedRise = signal >= config.thrRise / gain;
        const bool crossedFall = signal <= config.thrFall / gain;
        if (!riseThresholdCrossed && crossedRise) {
          eventTRise = sampleTime;
          riseThresholdCrossed = true;
        } else if (riseThresholdCrossed && eventTFall < 0.0 &&
                   crossedFall) {
          eventTFall = sampleTime;
        }
      }

      const double peakChargeLimit = config.asicSaturationMv / gain;
      eventPeak = std::copysign(std::min(std::abs(eventPeak), peakChargeLimit),
                                eventPeak);
      v_totalCharge.push_back(totalCharge);
      v_q_peak.push_back(eventPeak);
      v_t_peak.push_back(tStart + (eventPeakBin + 0.5) * tStep);
      v_t_rise.push_back(eventTRise);
      v_t_fall.push_back(eventTFall);
      v_x1.push_back(x1);
      v_y1.push_back(y1);
      v_z1.push_back(z1);
      v_dx1.push_back(dx1);
      v_dy1.push_back(dy1);
      v_dz1.push_back(dz1);


      // --- 3. PROCESSED SIGNAL (Electronics Transfer Function) ---
      TH1* ht3 = nullptr;
      TPad* pad3 = nullptr;
      if (plotEventCanvas) {
        c1->cd(3);
        sensor.PlotSignal("s",(TPad*)c1->GetPad(3));
        pad3 = (TPad*)c1->GetPad(3);
        ht3 = (TH1*)pad3->GetPrimitive("hSignal__0");
        ht3->SetLineWidth(2);

        double ymin = ht3->GetMinimum();
        double ymax = ht3->GetMaximum();
        pad3->Update();
        TGaxis* axis_mV = new TGaxis(
            pad3->GetUxmax(), pad3->GetUymin(),
            pad3->GetUxmax(), pad3->GetUymax(),
            ymin * gain, ymax * gain,
            510, "+L");
        axis_mV->SetTitle("Signal (mV)");
        axis_mV->SetTitleOffset(1.3);
        axis_mV->SetLineColor(kRed);
        axis_mV->SetLabelColor(kRed);
        axis_mV->SetTitleColor(kRed);
        axis_mV->Draw();
      } else {
        for (int i = 0; i < nbins; ++i) {
          shapedSignal->SetBinContent(i + 1, sensor.GetSignal("s", i));
        }
        ht3 = shapedSignal;
        shapedSignal->Reset();
      }

      // FIND peak TIME AND CHARGE and time-at-threshold
      if (plotEventCanvas) {
        TLatex* tex1 = new TLatex();
        tex1->SetNDC(true);
        std::vector<std::string> lines = {
            Form("Q signal: %.1f fC", totalCharge),
            Form("Q measured (peak): %.1f fC", eventPeak),
            Form("t@peak: %.1f ns", v_t_peak.back()),
            Form("t@rise: %.1f ns", eventTRise),
            Form("t@fall: %.1f ns", eventTFall)
        };
        double y0 = 0.5;
        double dy = 0.05;
        for (size_t i = 0; i < lines.size(); ++i) {
          tex1->DrawLatex(0.4, y0 - i*dy, lines[i].c_str());
        }

        pad3->SetTicks(1, 0);
        pad3->SetRightMargin(0.15);
        pad3->SetBorderMode(0);
        pad3->Modified();
        pad3->Update();
      }

      if (plotEventCanvas) {
        TH1* ht_cl = (TH1*) ht->Clone(
            ("ht_cl_event_" + std::to_string(iEvent)).c_str());
        TH1* ht3_cl = (TH1*) ht3->Clone(
            ("ht3_cl_event_" + std::to_string(iEvent)).c_str());
        ht_cl->SetDirectory(nullptr);
        ht3_cl->SetDirectory(nullptr);
        if (ht->Integral() != 0) ht_cl->Scale(1.0 / ht_cl->Integral());
        if (ht3->Integral() != 0) ht3_cl->Scale(3.0 / ht3_cl->Integral());

        c1->cd(4);
        TPad* pad4 = (TPad*)c1->GetPad(4);
        ht_cl->SetLineColor(kBlue);
        ht_cl->SetLineWidth(2);
        ht3_cl->SetLineColor(kRed);
        ht3_cl->SetLineWidth(2);

        const double y4min = std::min(ht_cl->GetMinimum(), ht3_cl->GetMinimum());
        const double y4max = std::max(ht_cl->GetMaximum(), ht3_cl->GetMaximum());
        const double y4range = y4max - y4min;
        const double y4padding = y4range > 0.0 ? 0.1 * y4range : 1.0;
        ht_cl->SetMinimum(y4min - y4padding);
        ht_cl->SetMaximum(y4max + y4padding);
        ht_cl->GetXaxis()->SetRangeUser(0.0, 1500.0);
        ht3_cl->GetXaxis()->SetRangeUser(0.0, 1500.0);
        pad4->cd();
        ht_cl->Draw("HIST");
        ht3_cl->Draw("HIST SAME");

        TLegend* leg4 = new TLegend(0.65, 0.75, 0.88, 0.88);
        leg4->AddEntry(ht_cl, "current signal", "l");
        leg4->AddEntry(ht3_cl, "shaper signal", "l");
        leg4->Draw();

        pad4->Modified();
        pad4->Update();

        std::string pdfPath = "../results/run" + runNumber + "_signal_events.pdf";
        if (signalCanvasCount > 1) {
          if (iEvent == 0) {
            pdfPath += "(";
          } else if (iEvent + 1 == signalCanvasCount) {
            pdfPath += ")";
          }
        }
        c1->SaveAs(pdfPath.c_str());
        std::cout << "Added event " << iEvent + 1 << " to "
            << "run" << runNumber << "_signal_events.pdf" << std::endl;
      
      }

      driftView_rkf->Clear();
      sensor.ClearSignal();
      
    }

    // dopo il loop, crea l'RDataFrame dai vettori
    ROOT::RDataFrame df(v_totalCharge.size());
    auto df2 = df.Define("event", [](ULong64_t i){ return i + 1; }, {"rdfentry_"})
                .Define("totalCharge", [&](ULong64_t i){ return v_totalCharge[i]; }, {"rdfentry_"})
                .Define("q_peak",      [&](ULong64_t i){ return v_q_peak[i]; }, {"rdfentry_"})
                .Define("nPrimaries",  [&](ULong64_t i){ return v_nPrimaries[i]; }, {"rdfentry_"})
                .Define("clusterX",    [&](ULong64_t i){ return v_clusterX[i]; }, {"rdfentry_"})
                .Define("clusterY",    [&](ULong64_t i){ return v_clusterY[i]; }, {"rdfentry_"})
                .Define("clusterZ",    [&](ULong64_t i){ return v_clusterZ[i]; }, {"rdfentry_"})
                .Define("clusterT",    [&](ULong64_t i){ return v_clusterT[i]; }, {"rdfentry_"})
                .Define("clusterE",    [&](ULong64_t i){ return v_clusterE[i]; }, {"rdfentry_"})
                .Define("clusterElectrons", [&](ULong64_t i){ return v_clusterElectrons[i]; }, {"rdfentry_"})
                .Define("electron_x", [&](ULong64_t i){ return v_electronX[i]; }, {"rdfentry_"})
                .Define("electron_y", [&](ULong64_t i){ return v_electronY[i]; }, {"rdfentry_"})
                .Define("electron_z", [&](ULong64_t i){ return v_electronZ[i]; }, {"rdfentry_"})
                .Define("electron_t", [&](ULong64_t i){ return v_electronT[i]; }, {"rdfentry_"})
                .Define("clusterElectronE", [&](ULong64_t i){ return v_clusterElectronE[i]; }, {"rdfentry_"})
                .Define("t_peak",      [&](ULong64_t i){ return v_t_peak[i]; }, {"rdfentry_"})
                .Define("t_rise",      [&](ULong64_t i){ return v_t_rise[i]; }, {"rdfentry_"})
                .Define("t_fall",      [&](ULong64_t i){ return v_t_fall[i]; }, {"rdfentry_"})
                .Define("x1", [&](ULong64_t i){ return v_x1[i]; }, {"rdfentry_"})
                .Define("y1", [&](ULong64_t i){ return v_y1[i]; }, {"rdfentry_"})
                .Define("z1", [&](ULong64_t i){ return v_z1[i]; }, {"rdfentry_"})
                .Define("dx1", [&](ULong64_t i){ return v_dx1[i]; }, {"rdfentry_"})
                .Define("dy1", [&](ULong64_t i){ return v_dy1[i]; }, {"rdfentry_"})
                .Define("dz1", [&](ULong64_t i){ return v_dz1[i]; }, {"rdfentry_"});
    const std::string outputPath = "../results/run" + runNumber + ".root";
    df2.Snapshot("results", outputPath); // salva il TTree del run
    if (saveWaveforms) {
      waveformFile->cd();
      waveformTree->Write();
      waveformFile->Close();
      std::cout << "Waveforms saved to " << waveformPath << std::endl;
    }
    if (saveRawSignals) {
      rawSignalFile->cd();
      rawSignalTree->Write();
      rawSignalFile->Close();
      std::cout << "Raw signals saved to " << rawSignalPath << std::endl;
    }
    
  }


  // app.Run();
}
