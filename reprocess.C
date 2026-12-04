#include <TFile.h>
#include <TTree.h>

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {

using json = nlohmann::json;

class TemporaryFiles {
 public:
  TemporaryFiles(const std::string& first, const std::string& second)
      : first_(first), second_(second) {}
  ~TemporaryFiles() {
    std::remove(first_.c_str());
    std::remove(second_.c_str());
  }

 private:
  std::string first_;
  std::string second_;
};

struct ReprocessConfig {
  int shaper;
  double gain;
  double saturationMv;
  double riseThreshold;
  double fallThreshold;
};

json readJson(const std::string& path) {
  std::ifstream input(path);
  if (!input) {
    throw std::runtime_error("Cannot open configuration file: " + path);
  }
  return json::parse(input);
}

ReprocessConfig readConfig(const std::string& path) {
  const json config = readJson(path);
  if (!config.is_object() || !config.contains("shaper") ||
      !config["shaper"].is_number_integer() ||
      !config.contains("shaping_time_ns") ||
      !config["shaping_time_ns"].is_number() ||
      !config.contains("gain_mV/fC") ||
      !config["gain_mV/fC"].is_number() ||
      !config.contains("asic_saturation_mV") ||
      !config["asic_saturation_mV"].is_number() ||
      !config.contains("thr_rise") || !config["thr_rise"].is_number() ||
      !config.contains("thr_fall") || !config["thr_fall"].is_number()) {
    throw std::runtime_error(
        "Configuration must define shaper, shaping_time_ns, gain_mV/fC, "
        "asic_saturation_mV, thr_rise, and thr_fall with numeric values.");
  }

  const int shaper = config["shaper"].get<int>();
  const double shapingTimeNs = config["shaping_time_ns"].get<double>();
  const double gain = config["gain_mV/fC"].get<double>();
  const double saturationMv = config["asic_saturation_mV"].get<double>();
  const double riseThreshold = config["thr_rise"].get<double>();
  const double fallThreshold = config["thr_fall"].get<double>();
  if ((shaper != 0 && shaper != 1 && shaper != 3) ||
      !std::isfinite(shapingTimeNs) || shapingTimeNs < 5.0 ||
      shapingTimeNs > 250.0 || !std::isfinite(gain) || gain <= 0.0 ||
      !std::isfinite(saturationMv) || saturationMv <= 0.0 ||
      !std::isfinite(riseThreshold) || !std::isfinite(fallThreshold)) {
    throw std::runtime_error("Invalid reprocessing configuration values.");
  }

  return {shaper, gain, saturationMv, riseThreshold, fallThreshold};
}

std::string readSection(const std::string& text, const std::string& header,
                        const std::string& nextHeader) {
  const std::size_t start = text.find(header);
  if (start == std::string::npos) return {};
  const std::size_t contentStart = start + header.size();
  const std::size_t end = nextHeader.empty()
                              ? std::string::npos
                              : text.find(nextHeader, contentStart);
  return text.substr(contentStart, end == std::string::npos
                                      ? std::string::npos
                                      : end - contentStart);
}

std::string extractSourceConfig(const std::string& text) {
  std::string sourceJson = readSection(
      text, "--- waveform source configuration (original run) ---", "");
  if (sourceJson.empty()) {
    sourceJson = readSection(text, "--- config.json ---",
                             "--- simulation.json ---");
  }
  return sourceJson;
}

std::string extractSimulationConfig(const std::string& text) {
  std::string simulationJson = readSection(
      text, "--- simulation.json (original run) ---", "");
  if (simulationJson.empty()) {
    simulationJson =
        readSection(text, "--- simulation.json ---", "");
  }
  return simulationJson;
}

ReprocessConfig readSourceConfig(const std::string& path) {
  std::ifstream input(path);
  if (!input) {
    throw std::runtime_error(
        "Cannot open the original run configuration required to interpret "
        "waveform units: " + path);
  }
  std::ostringstream contents;
  contents << input.rdbuf();
  if (input.bad()) {
    throw std::runtime_error("Cannot read original run configuration: " + path);
  }

  const std::string text = contents.str();
  const std::string sourceJson = extractSourceConfig(text);
  if (sourceJson.empty()) {
    throw std::runtime_error(
        "Original shaper and gain are missing from " + path);
  }

  const json config = json::parse(sourceJson);
  if (!config.is_object() || !config.contains("shaper") ||
      !config["shaper"].is_number_integer() ||
      !config.contains("gain_mV/fC") ||
      !config["gain_mV/fC"].is_number()) {
    throw std::runtime_error(
        "Original run configuration must contain numeric shaper and "
        "gain_mV/fC values.");
  }
  const int shaper = config["shaper"].get<int>();
  const double gain = config["gain_mV/fC"].get<double>();
  if ((shaper != 0 && shaper != 1 && shaper != 3) ||
      !std::isfinite(gain) || gain <= 0.0) {
    throw std::runtime_error("Invalid original shaper or gain.");
  }
  return {shaper, gain, 0.0, 0.0, 0.0};
}

void writeConfigurationSnapshot(const std::string& path,
                                const std::string& configPath,
                                const std::string& sourceConfigPath) {
  std::ifstream newConfig(configPath);
  if (!newConfig) {
    throw std::runtime_error("Cannot reopen configuration file: " + configPath);
  }
  std::ifstream sourceConfig(sourceConfigPath);
  if (!sourceConfig) {
    throw std::runtime_error("Cannot reopen original configuration: " +
                             sourceConfigPath);
  }

  std::ostringstream sourceContents;
  sourceContents << sourceConfig.rdbuf();
  if (sourceConfig.bad()) {
    throw std::runtime_error("Cannot read original configuration: " +
                             sourceConfigPath);
  }
  const std::string sourceJson = extractSourceConfig(sourceContents.str());
  if (sourceJson.empty()) {
    throw std::runtime_error("Original config.json section is missing.");
  }
  const std::string simulationJson =
      extractSimulationConfig(sourceContents.str());

  std::ofstream output(path);
  if (!output) {
    throw std::runtime_error("Cannot create configuration snapshot: " + path);
  }
  output << "--- config.json (reprocessing parameters) ---\n"
         << newConfig.rdbuf()
         << "\n\n";
  if (!simulationJson.empty()) {
    output << "--- simulation.json (original run) ---\n"
           << simulationJson << "\n\n";
  }
  output << "--- waveform source configuration (original run) ---\n"
         << sourceJson;
  if (!output) {
    throw std::runtime_error("Failed to write configuration snapshot: " + path);
  }
}

void ensureDestinationPathIsAvailable(const std::string& path) {
  std::FILE* existingFile = std::fopen(path.c_str(), "rb");
  if (existingFile) {
    std::fclose(existingFile);
    throw std::runtime_error("Output file already exists: " + path);
  }
}

void installFile(const std::string& temporaryPath,
                 const std::string& destinationPath) {
  if (std::rename(temporaryPath.c_str(), destinationPath.c_str()) != 0) {
    throw std::runtime_error("Cannot install output file: " + destinationPath);
  }
}

void ensureTemporaryPathIsAvailable(const std::string& path) {
  std::FILE* existingFile = std::fopen(path.c_str(), "rb");
  if (existingFile) {
    std::fclose(existingFile);
    throw std::runtime_error("Temporary output already exists: " + path);
  }
}

void reprocessRun(const std::string& sourceRunNumber,
                  const std::string& newRunNumber,
                  const std::string& configPath,
                  const std::string& resultsDirectory) {
  const std::string sourceBasename =
      resultsDirectory + "/run" + sourceRunNumber;
  const std::string outputBasename = resultsDirectory + "/run" + newRunNumber;
  const std::string resultsPath = sourceBasename + ".root";
  const std::string waveformPath = sourceBasename + "_waveform.root";
  const std::string sourceConfigurationsPath =
      sourceBasename + "_configurations.txt";
  const std::string outputResultsPath = outputBasename + ".root";
  const std::string outputConfigurationsPath =
      outputBasename + "_configurations.txt";
  const std::string temporaryResultsPath =
      outputBasename + "_reprocessed.tmp.root";
  const std::string temporaryConfigurationsPath =
      outputBasename + "_reprocessed.tmp.txt";

  const ReprocessConfig config = readConfig(configPath);
  const ReprocessConfig sourceConfig =
      readSourceConfig(sourceConfigurationsPath);
  ensureDestinationPathIsAvailable(outputResultsPath);
  ensureDestinationPathIsAvailable(outputConfigurationsPath);
  ensureTemporaryPathIsAvailable(temporaryResultsPath);
  ensureTemporaryPathIsAvailable(temporaryConfigurationsPath);
  TemporaryFiles temporaryFiles(temporaryResultsPath,
                                temporaryConfigurationsPath);
  const double effectiveGain = sourceConfig.shaper == 0 ? 1.0 : sourceConfig.gain;

  TFile inputFile(resultsPath.c_str(), "READ");
  if (inputFile.IsZombie()) {
    throw std::runtime_error("Cannot open run file: " + resultsPath);
  }
  TFile waveformFile(waveformPath.c_str(), "READ");
  if (waveformFile.IsZombie()) {
    throw std::runtime_error("Cannot open waveform file: " + waveformPath);
  }
  auto* resultsTree = dynamic_cast<TTree*>(inputFile.Get("results"));
  auto* waveformTree = dynamic_cast<TTree*>(waveformFile.Get("waveforms"));
  if (!resultsTree) {
    throw std::runtime_error("Tree 'results' not found in " + resultsPath);
  }
  if (!waveformTree) {
    throw std::runtime_error("Tree 'waveforms' not found in " + waveformPath);
  }
  if (!resultsTree->GetBranch("event") ||
      !waveformTree->GetBranch("event") ||
      !waveformTree->GetBranch("waveform")) {
    throw std::runtime_error(
        "The results tree must contain 'event'; the waveform tree must "
        "contain 'event' and 'waveform'.");
  }

  ULong64_t waveformEvent = 0;
  std::vector<float>* waveform = nullptr;
  if (waveformTree->SetBranchAddress("event", &waveformEvent) < 0 ||
      waveformTree->SetBranchAddress("waveform", &waveform) < 0) {
    throw std::runtime_error("Cannot bind waveform branches in " + waveformPath);
  }
  std::unordered_map<ULong64_t, Long64_t> waveformEntries;
  for (Long64_t entry = 0; entry < waveformTree->GetEntries(); ++entry) {
    if (waveformTree->GetEntry(entry) <= 0 || !waveform || waveform->empty()) {
      throw std::runtime_error("Cannot read a non-empty waveform entry " +
                               std::to_string(entry));
    }
    if (!waveformEntries.emplace(waveformEvent, entry).second) {
      throw std::runtime_error("Duplicate waveform event number " +
                               std::to_string(waveformEvent));
    }
  }
  if (static_cast<Long64_t>(waveformEntries.size()) != resultsTree->GetEntries()) {
    throw std::runtime_error(
        "The results and waveform trees contain different event counts.");
  }

  ULong64_t resultEvent = 0;
  double qPeak = 0.0;
  double tPeak = 0.0;
  double tRise = 0.0;
  double tFall = 0.0;
  if (resultsTree->SetBranchAddress("event", &resultEvent) < 0 ||
      resultsTree->SetBranchAddress("q_peak", &qPeak) < 0 ||
      resultsTree->SetBranchAddress("t_peak", &tPeak) < 0 ||
      resultsTree->SetBranchAddress("t_rise", &tRise) < 0 ||
      resultsTree->SetBranchAddress("t_fall", &tFall) < 0) {
    throw std::runtime_error(
        "The results tree is missing event, q_peak, t_peak, t_rise, or t_fall.");
  }

  TFile outputFile(temporaryResultsPath.c_str(), "CREATE");
  if (outputFile.IsZombie()) {
    throw std::runtime_error("Cannot create temporary output: " +
                             temporaryResultsPath);
  }
  outputFile.cd();
  TTree* outputTree = resultsTree->CloneTree(0);
  if (!outputTree) {
    throw std::runtime_error("Cannot clone results tree.");
  }
  outputTree->SetName("results");
  const double sampleStepNs = 1.0;
  const double startTimeNs = 0.0;
  std::unordered_set<ULong64_t> processedEvents;
  for (Long64_t entry = 0; entry < resultsTree->GetEntries(); ++entry) {
    if (resultsTree->GetEntry(entry) <= 0) {
      throw std::runtime_error("Cannot read results entry " +
                               std::to_string(entry));
    }
    const auto waveformEntry = waveformEntries.find(resultEvent);
    if (waveformEntry == waveformEntries.end()) {
      throw std::runtime_error("No waveform found for event " +
                               std::to_string(resultEvent));
    }
    if (!processedEvents.insert(resultEvent).second) {
      throw std::runtime_error("Duplicate results event number " +
                               std::to_string(resultEvent));
    }
    if (waveformTree->GetEntry(waveformEntry->second) <= 0 || !waveform ||
        waveform->empty()) {
      throw std::runtime_error("Cannot read waveform for event " +
                               std::to_string(resultEvent));
    }

    double peak = 0.0;
    std::size_t peakBin = 0;
    double riseTime = -1.0;
    double fallTime = -1.0;
    bool riseThresholdCrossed = false;
    for (std::size_t sample = 0; sample < waveform->size(); ++sample) {
      const double signal = (*waveform)[sample];
      if (!std::isfinite(signal)) {
        throw std::runtime_error("Non-finite waveform sample for event " +
                                 std::to_string(resultEvent));
      }
      if (sample == 0 || signal > peak) {
        peak = signal;
        peakBin = sample;
      }
      const double sampleTime =
          startTimeNs + (static_cast<double>(sample) + 0.5) * sampleStepNs;
      const bool crossedRise = signal >= config.riseThreshold / effectiveGain;
      const bool crossedFall = signal <= config.fallThreshold / effectiveGain;
      if (!riseThresholdCrossed && crossedRise) {
        riseTime = sampleTime;
        riseThresholdCrossed = true;
      } else if (riseThresholdCrossed && fallTime < 0.0 && crossedFall) {
        fallTime = sampleTime;
      }
    }

    const double peakLimit = config.saturationMv / effectiveGain;
    qPeak = std::copysign(std::min(std::abs(peak), peakLimit), peak);
    tPeak = startTimeNs + (static_cast<double>(peakBin) + 0.5) * sampleStepNs;
    tRise = riseTime;
    tFall = fallTime;
    if (outputTree->Fill() < 0) {
      throw std::runtime_error("Cannot write results entry " +
                               std::to_string(entry));
    }
  }

  outputFile.cd();
  if (outputTree->Write() <= 0) {
    throw std::runtime_error("Failed to write results tree.");
  }
  const Long64_t processedEntryCount = resultsTree->GetEntries();
  outputFile.Close();
  if (outputFile.IsZombie()) {
    throw std::runtime_error("Failed while writing " + temporaryResultsPath);
  }

  writeConfigurationSnapshot(temporaryConfigurationsPath, configPath,
                             sourceConfigurationsPath);
  inputFile.Close();
  waveformFile.Close();
  installFile(temporaryResultsPath, outputResultsPath);
  try {
    installFile(temporaryConfigurationsPath, outputConfigurationsPath);
  } catch (...) {
    if (std::remove(outputResultsPath.c_str()) != 0) {
      throw std::runtime_error(
          "Cannot roll back partially installed output: " + outputResultsPath);
    }
    throw;
  }
  std::cout << "Reprocessed run " << sourceRunNumber << " into run "
            << newRunNumber << " (" << processedEntryCount << " events).\n"
            << "Created " << outputResultsPath << " and "
            << outputConfigurationsPath << std::endl;
}

}  // namespace

int main(int argc, char* argv[]) {
  if (argc < 3 || argc > 5) {
    std::cerr << "Usage: " << argv[0]
              << " <source_run> <new_run> [config/config.json] "
                 "[results_directory]\n";
    return 2;
  }
  const std::string sourceRunNumber = argv[1];
  const std::string newRunNumber = argv[2];
  const auto isRunNumber = [](const std::string& runNumber) {
    return !runNumber.empty() &&
           std::all_of(runNumber.begin(), runNumber.end(),
                   [](unsigned char character) {
                     return std::isdigit(character) != 0;
                   });
  };
  if (!isRunNumber(sourceRunNumber) || !isRunNumber(newRunNumber)) {
    std::cerr << "Run numbers must contain only digits.\n";
    return 2;
  }
  if (sourceRunNumber == newRunNumber) {
    std::cerr << "The new run number must differ from the source run number.\n";
    return 2;
  }

  try {
    reprocessRun(sourceRunNumber, newRunNumber,
                 argc >= 4 ? argv[3] : "config/config.json",
                 argc >= 5 ? argv[4] : "results");
  } catch (const std::exception& error) {
    std::cerr << "Reprocessing error: " << error.what() << std::endl;
    return 1;
  }
  return 0;
}
