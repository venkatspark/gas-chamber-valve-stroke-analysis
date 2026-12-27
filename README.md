# Gas Chamber Valve Stroke Analysis

A MATLAB inverse thermodynamic and compressible flow simulation that reconstructs transient valve stroke $x(t)$ and mass flow rates from experimental pressure histories (`Pab` and `P2`), comparing **Ideal Gas** vs. **Peng-Robinson Real Gas** behavior.

## Overview
During a high-pressure blowdown test (~395 ksc initial source pressure) discharging into a closed dump tank, experimental pressure histories $P_{ab}(t)$ and $P_2(t)$ are recorded over a ~0.56 s test window (56.4 s – 56.96 s). Working backward from unsteady mass and energy conservation, this script computes transient mass flow rates and required valve curtain opening $x(t)$, highlighting how real-gas compressibility ($Z$) significantly reduces predicted peak stroke compared to ideal-gas assumptions (~2.1 mm vs. ~3.8 mm).

## System Parameters
* **Working Fluid:** Air ($R = 287\text{ J/kg}\cdot\text{K}$, $\gamma = 1.4$, $T_c = 132.5\text{ K}$, $P_c = 3.77\text{ MPa}$, $\omega = 0.035$)
* **Source Volume ($V_1$):** 22.4 L (four 5.6 L high-pressure cylinders, initial pressure ~395 ksc)
* **Dump Tank Volume ($V_2$):** 7.0 L
* **Valve Geometry:** Seat diameter $d = 10\text{ mm}$, Discharge Coefficient $C_d = 0.95$
* **Initial Temperature ($T_{1,i}$):** 293 K

## Key Implementation Details
* **Data Conditioning:** Interpolates raw experimental logs (`Pab Data.txt` and `P2 Data.txt`) onto a uniform time grid via `pchip` and applies a Savitzky-Golay filter (`sgolay`) to compute smooth pressure derivatives ($dP/dt$).
* **Ideal vs. Real Gas Modeling:**
  * **Ideal Gas:** Uses closed-form isentropic relations ($T_1 \propto P_1^{(\gamma-1)/\gamma}$) and $PV = mRT$.
  * **Real Gas (Peng-Robinson EOS):** Solves the cubic PR equation of state at each time step for compressibility factors ($Z_1, Z_2$) and integrates the differential real-gas isentropic path ($ds = 0$) using `ode45`.
* **Choked / Unchoked Regime Switching:** Switches between sonic and subsonic compressible mass flux ($G$) equations based on the instantaneous pressure ratio ($P_2 / P_{ab}$) to solve for valve stroke $x(t) = \frac{\dot{m}}{C_d \pi d G}$.

## Generated Outputs
1. **Valve Stroke vs. Time:** Compares transient valve opening $x(t)$ in millimeters for Ideal vs. Peng-Robinson Real Gas models.
2. **Pressure Histories:** Dual-axis plot of experimental source pressure ($P_{ab}$) and dump tank pressure ($P_2$) in ksc.
3. **Mass Flow Rates:** Compares source discharge rate ($\dot{m}_1$), dump fill rate ($\dot{m}_2$), and combined average flow rate across both models.

## Repository Contents
* `*.m` — MATLAB inverse solver, Peng-Robinson EOS routines, and plotting script.
* `Pab Data.txt` / `P2 Data.txt` — Experimental pressure-time logs.
* `*.pdf` / `*.docx` — Full analytical derivation, code listing, and project report.

## How to Run
1. Ensure `Pab Data.txt` and `P2 Data.txt` are in the same folder as the `.m` script.
2. Run the script directly in MATLAB (no external toolboxes required).