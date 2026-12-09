#include <iostream>
#include <sstream>
#include <iomanip>
#include <string>
#include <cmath>
#include <filesystem>

#include "TString.h" 
#include "Garfield/MediumMagboltz.hh"

using namespace Garfield;


int main(int argc, char* argv[]) {

  if (argc > 2) {
    std::cerr << "Usage: mergeGas [gas_directory]" << std::endl;
    return 1;
  }

  const std::string save_path = argc == 2 ? argv[1] : "./gas_files";

  if (!std::filesystem::is_directory(save_path)) {
    std::cerr << "Error: save_path does not exist or is not a directory: "
              << save_path << std::endl;
    return 1;
  }

  const std::string gfile1 = save_path + "/ar_90.0_co2_10.0_h2o0.0_ovP_5.00_B_0.0_angle_0.0_E_1e0_1e2.gas";
  const std::string gfile2 = save_path + "/ar_90.0_co2_10.0_h2o0.0_ovP_5.00_B_0.0_angle_0.0_E_1e2_1e4.gas";

  if (!std::filesystem::is_regular_file(gfile1)) {
    std::cerr << "Error: source gas file does not exist: " << gfile1 << std::endl;
    return 1;
  }
  if (!std::filesystem::is_regular_file(gfile2)) {
    std::cerr << "Error: source gas file does not exist: " << gfile2 << std::endl;
    return 1;
  }

  const std::string merged_file = save_path + "/ar_90.0_co2_10.0_h2o0.0_ovP_5.00_B_0.0_angle_0.0_E_1e0_1e4.gas";

  MediumMagboltz gas;

  std::cout << "\n=== Merging gas files: " << std::endl;
  
  if (!gas.LoadGasFile(gfile1)) {
    std::cerr << "Error: cannot load source gas file: " << gfile1 << std::endl;
    return 1;
  }
  constexpr bool replaceOld = true;
  if (!gas.MergeGasFile(gfile2, replaceOld)) {
    std::cerr << "Error: cannot merge source gas file: " << gfile2 << std::endl;
    return 1;
  }
  if (!gas.WriteGasFile(merged_file)) {
    std::cerr << "Error: cannot write merged gas file: " << merged_file << std::endl;
    return 1;
  }
  std::cout << "Written: " << merged_file.c_str() << std::endl;

  return 0;
}
