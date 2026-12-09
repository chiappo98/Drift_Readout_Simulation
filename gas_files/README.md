# Notes on gas files

## Overpressure
No significant difference between ovp 0 and ovp 5 mBar. 
This consideration has been formulated with files:
- ar_90.0_co2_10.0_ovP_0.00_B_0.0_angle_0.0_E_1e0_1e6.gas
- ar_90.0_co2_10.0_ovP_3.00_B_0.0_angle_0.0_E_1e0_1e6.gas
- ar_90.0_co2_10.0_ovP_5.00_B_0.0_angle_0.0_E_1e0_1e6_ne20.gas

## Energy steps
Increasing the number of steps in energy improves the precision of the drift velocity.
In this sense,
- ar_90.0_co2_10.0_ovP_5.00_B_0.0_angle_0.0_E_1e0_1e6_ne30.gas
is more detailed than
- ar_90.0_co2_10.0_ovP_5.00_B_0.0_angle_0.0_E_1e0_1e6_ne20.gas

## General comments
Obsolete gas files:
- ar_90.0_co2_10.0_ovP_0.00_B_0.0_angle_0.0_E_1e0_1e6.gas
- ar_90.0_co2_10.0_ovP_3.00_B_0.0_angle_0.0_E_1e0_1e6.gas
- ar_90.0_co2_10.0_ovP_5.00_B_0.0_angle_0.0_E_1e0_1e6_ne20.gas
- ar_co2_70_30.gas
- ar_co2_85_15.gas
- ar_co2_90_10.gas