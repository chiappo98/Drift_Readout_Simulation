#include <iostream>
#include <sstream>
#include <iomanip>
#include <string>
#include <cmath>

#include "TString.h" 

// #include "Garfield/FundamentalConstants.hh"
// #include "Garfield/MediumMagboltz.hh"

using namespace Garfield;


int main(int argc, char* argv[]) {

  const std::string save_path = "/storage/gpfs_data/neutrino/users/chiappon/DRIFT/Garfield/Drift_Readout_Simulation/gas_files";

  const std::string gfile1 = save_path + "/ar_90.0_co2_10.0_h2o0.0_ovP_5.00_B_0.0_angle_0.0_E_1e0_1e2.gas";
  const std::string gfile2 = save_path + "/ar_90.0_co2_10.0_h2o0.0_ovP_5.00_B_0.0_angle_0.0_E_1e2_1e4.gas"; 

  const std::string merged_file = save_path + "/ar_90.0_co2_10.0_h2o0.0_ovP_5.00_B_0.0_angle_0.0_E_1e0_1e4.gas";

  MediumMagboltz gas;

  std::cout << "\n=== Merging gas files: " << std::endl;
  
  gas.LoadGasFile(gfile1.c_str()); 
  gas.MergeGasFile(gfile2.c_str()); 
           
  gas.WriteGasFile(merged_file.c_str());
  std::cout << "Written: " << merged_file.c_str() << std::endl;

  return 0;
}
