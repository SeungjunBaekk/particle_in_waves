# particle_in_waves

Data and MATLAB code of the article

> Baek, S., Park, Y. S., Jeong, H. & Kim, B. 2026 Phase-resolved settling velocity change of inertial particles in surface gravity waves. *J. Fluid Mech.* **1043**, A41. https://doi.org/10.1017/jfm.2026.12043

The DOI https://doi.org/10.5281/zenodo.18092438 always leads to the newest version of this repository.

## Versions

| Version | Content |
|---|---|
| v.1.3.0 (https://doi.org/10.5281/zenodo.21501481) | Version cited in the article |
| v.1.4.0 | Corrections described in the corrigendum to the article |

### Changes in v.1.4.0

- `PiW_phase_comp_fin.m` and `perturbation_coefs_fin.m`: the terms $D_1 w_{z0}$ and $D_2 w_{z0}$ of the expanded drag are included in the vertical coefficients of the perturbation solution. In these coefficients $St_0$ is replaced by $\tilde{St}=St_0/(1+\chi)$, where $\chi=m(D_0-1)/D_0$. Figures 1(b,d), 2(b,d), 13(e) and table 4 change. The changes in figures 11 and 12, in the other panels of figure 13 and in table 3 are within the 95 % confidence interval of the measurements.
- `PiW_phase_comp_fin.m` also prints $\chi$ and the contribution ratio of table 4.
- `perturbation_coefs_fin.m`: the second-order coefficients, which were not plotted, are removed.
- `dispersion.m`, `waterNu.m` and `waterRho.m`, which are called by the scripts, are added.
- `PiW_figures_fin.m` and `PiW_phase_comp_fin.m` save the figures in the folder `figures/`.
- The data files of v.1.3.0 are unchanged. The variables `*_std` and `r_se_*` of section 3 are standard errors. The earlier README described them as standard deviations.

## How to run the scripts

1. Keep the scripts, the functions, the CSV files and the case folders (`W1E1`, ..., `W3M2`) in one folder.
2. Open a script in the MATLAB editor and run it. The scripts read the data from the folder of the file that is active in the editor.

The scripts were tested with MATLAB R2024b. `PiW_phase_comp_fin.m` needs the Optimization Toolbox. `PiW_figures_fin.m` needs the Statistics and Machine Learning Toolbox.

## File descriptions

### 1. Input CSV files

Particle and wave information used in the experiments is stored in `particle_stag_settling.CSV` and `waveInfo.CSV`.

#### 1-1. `particle_stag_settling.CSV`

- Column 1 (`Case`): particle case ID
- Column 2 (`v_s`): terminal settling velocity measured in quiescent water [mm/s]
- Column 3 (`std`): standard deviation of `v_s` estimated via bootstrapping [mm/s]
- Column 4 (`d`): particle diameter, $d_p$ [μm]
- Column 5 (`Re`): particle Reynolds number based on the terminal settling velocity, $Re_{p,t}$
- Column 6 (`rho_p`): particle density [g/cm³]

#### 1-2. `waveInfo.CSV`

Wave information is provided for each wave condition:

- `H`: wave height [m]
- `T`: wave period [s]
- `omega`: angular frequency [rad/s]
- `k`: wavenumber [rad/m]
- `h`: water depth [m]
- `a`: wave amplitude [m]
- `kh`, `ka`: dimensionless water depth and wave steepness
- `c`: phase speed [m/s]

### 2. Slip velocity of each track (`slip_vh_results_*.mat`)

Each wave–particle case folder contains one file `slip_vh_results_*.mat` for each particle track. The vertical velocities are positive downwards. Variables:

- `meta`: logs from the original PTV files and the quiescent-water settling velocity
- `time`: time indexing consistent with PIV
- `x_raw_pix`, `y_raw_pix`: particle positions in image coordinates [px]
- `x_fit`, `y_fit`: spline-fitting results [m]
- `u_p`, `v_p`: particle velocities in the x and z directions [m/s]
- `u_f`, `v_f`: fluid velocities at the particle location in the x and z directions [m/s]
- `u_slip`, `v_slip`: slip (relative) velocities in the x and z directions, $u_p-u_f$ and $v_p-v_f$ [m/s]
- `u_phi_f`, `v_phi_f`: wave phase estimated from the fluid velocity in the x and z directions
- `u_phi_p`, `v_phi_p`: particle-motion phase estimated from the particle velocity in the x and z directions
- `orb_phi_f`: orbital phase reconstructed from the fluid velocity signal (used as the reference phase for the phase-resolved analysis)

### 3. Ensemble-averaged results (`*_vh_avg_unit.mat`)

In each case folder, the ensemble-averaged results are stored in `*_vh_avg_unit.mat`. The standard errors are estimated by bootstrapping. Variables:

- `E_cosh_tracks`, `E_sinh_tracks`: depth factors as a function of $z_{\mathrm{eff}}$ for each track
- `E_cosh_ens_out`, `E_sinh_ens_out`: ensemble averages of the depth factors
- `T`: wave period for the corresponding wave case [s]
- `h`: water depth for the corresponding wave case [m]
- `k`: wavenumber for the corresponding wave case [rad/m]
- `k_y_centers`: reference depths for depth-wise binning [m]
- `kz_w_bin_centers`: centres of the depth bins for the wave-averaged results, $kz$ [-]
- `kz_w_bin_z_mean`, `kz_w_bin_z_std`: wave-averaged particle position $k\overline{z_p}$ [-] and its standard error [-]
- `kz_w_bin_v_mean`, `kz_w_bin_v_std`: wave-averaged vertical slip velocity [m/s] and its standard error [m/s]
- `kz_w_bin_vp_mean`, `kz_w_bin_vp_std`: wave-averaged vertical particle velocity [m/s] and its standard error [m/s]
- `r_avg_u`, `r_se_u`: phase-averaged horizontal slip velocity [m/s] and its standard error [m/s]
- `r_avg_v`, `r_se_v`: phase-averaged vertical slip velocity [m/s] and its standard error [m/s]
- `thetas_std`: standardized wave phase $\phi$ [rad]
- `phi_std_tracks`: standardized wave phase of each track [rad]. The phases from the horizontal velocity, the vertical velocity and both components are stored in `phi_std_u_tracks`, `phi_std_v_tracks` and `phi_std_orb_tracks`.
- `dphi_uv_tracks`, `dphi_orb_u_tracks`: differences between these phases [rad]
- `v_s`: measured terminal settling velocity in quiescent water [m/s]
- `v_w_avg_tracks`: wave-averaged vertical slip velocity computed for each individual track prior to binning [m/s]
- `vp_w_avg_tracks`: wave-averaged particle vertical velocity (absolute velocity) for each individual track [m/s]
- `z_w_avg_tracks`: wave-averaged particle position (depth) for each individual track [m]

### 4. `PiW_figures_fin.m`

Code for drawing figures 4, 5, 6, 7, 9, 10 and 14.

### 5. `PiW_phase_comp_fin.m`

Code for comparing theory and measurements (figures 11, 12 and 13, and table 4).

### 6. `perturbation_coefs_fin.m`

Code for drawing figures 1 and 2 (`pert_coefs_W1.pdf` and `pert_coefs_W3.pdf`).

### 7. Functions

- `dispersion.m`: wavenumber from the linear dispersion relation for a given water depth and wave period
- `waterNu.m`: kinematic viscosity of fresh water between 15 and 30 °C
- `waterRho.m`: density of fresh water between 15 and 30 °C
