# NEXTQUAKE

# Overview
A MATLAB framework for building an erthquake rupture forecast model taking into account time-dependance and multi-fault rupture inversions via Simulated Annealing.

# Get started – User Guide

## 1. Installation and overview

Install **MATLAB R2025b** (or recent version, including the Curve Fitting Toolbox,the Statistics and Machine Learning Toolbox, and Parallel Computing Toolbox) and run `NEXTQUAKE.m`. A graphical user interface (GUI) will open, allowing you to specify the parameters required to construct an earthquake rupture forecast (ERF) model. The GUI relies on Java Swing and therefore cannot be run on an HPC system.
NEXTQUAKE first generates a catalogue of plausible earthquake ruptures for the study area. It then estimates time-independent (Poissonian) and time-dependent (Brownian Passage Time, BPT) rupture rates by inverting the specified constraints using a simulated annealing (SA) algorithm. Finally, it automatically saves figures and a log file containing information about the run. Optionally, it can also generate input files for subsequent probabilistic seismic hazard analysis (PSHA) using OpenQuake.

The workflow is organized into three main stages:
1. **Rupture catalogue generation:** construct a catalogue of plausible single-fault and multi-fault ruptures.
2. **Inversion:** estimate rupture occurrence rates by fitting the specified constraints.
3. **Output generation:** save figures, log files, and, optionally, OpenQuake input files and additional rupture-catalogue products.

## 2. Rupture catalogue setup

### 2.1. Input fault database

Place a `.txt` file containing the geometric and kinematic parameters of the fault sections in the `input` folder.

For each fault section, specify the following fields:

| Field | Description | Unit |
|---|---|---|
| `FaultID` | Unique fault-section identifier | — |
| `FaultName` | Fault-section name | — |
| `Dip` | Fault dip angle | ° |
| `Rake` | Fault rake angle | ° |
| `Strike` | Fault strike angle | ° |
| `upperST` | Upper seismogenic depth | km |
| `lowerST` | Lower seismogenic depth | km |
| `CreepFraction` | Fraction of the fault slip accommodated by creep, between 0 and 1 | — |

Ensure that the `MainFaults_coords` folder contains one `.txt` file for each `FaultName`. Each file must contain two numeric columns (`lon lat`) defining the fault's surface trace in decimal degrees, with no header row and using a dot (`.`) as the decimal separator (avoiding comma decimal separators or swapped `lat lon` columns).

In the GUI, enter the input filename in the **Input Faults File** field, without the `.txt` extension.

### 2.2. Parameters controlling rupture catalogue generation

After loading the fault database, specify the parameters that control the construction of the rupture catalogue.

**Forecast Mw**

Defines the target magnitude used to determine the spatial discretization of fault sections into subsections. Select this parameter according to the objectives of the forecast and the characteristics of the study region.

**Fault mechanism**

Select the kinematic style used to determine the scaling relationships applied to rupture areas and magnitudes. The drop-down menu allows you to choose from the following options: normal faulting, reverse faulting, strike-slip faulting, all crustal kinematic styles, and subduction-zone faulting.

**Regional b-value**

Specifies the Gutenberg–Richter (GR) b-value used to construct a truncated regional magnitude–frequency distribution (MFD) based on the seismic moment rates of the faults in the database.
The resulting MFD can be used as the regional MFD constraint or as a reference distribution for comparison with the inversion results.
The regional MFD accounts for the creep fraction of each fault when calculating the total seismic moment rate. This can be further reduced by applying a moment-rate reduction factor, which is currently hardcoded to 0 in the `getModelParameters.m` function. However, if a regional MFD input file is provided as a constraint, that file takes precedence over the MFD calculated using the b-value and fault moment rates.

**Maximum shallow gap and maximum deep gap**

Define the maximum allowable distance between subsections belonging to different fault sections for a connection to be considered admissible. The applicable threshold depends on the depth of the subsections, measured at their centroids. The transition between the shallow- and deep-gap thresholds is controlled by `z lim` (km). The distance is the minimum edge-to-edge distance between the two subsections. By default it is computed horizontally (2D). Setting `s2sUse3D = true` in `getModelParameters.m` computes the full 3D distance instead, which also accounts for the vertical offset between the subsections and is therefore never smaller than the horizontal one.
For example, if the maximum shallow gap is 5 km, the maximum deep gap is 10 km, and `z lim` is 7 km, the shallow-gap threshold applies to subsections whose centroid is at a depth of 7 km or less, whereas the deep-gap threshold applies to subsections whose centroid is deeper. If the fault sections are discretized only along strike (i.e., a single row of subsections spanning the whole seismogenic width), the centroid of each subsection lies at mid-depth of the seismogenic layer, so the threshold selected by `z lim` may not reflect the user's intention. In this case, set the maximum shallow gap and the maximum deep gap to the same value: `z lim` then has no effect.
A pair of fault sections is considered for connection only if the distance between their closest subsections along the top row does not exceed the larger of the two thresholds. Faults farther apart than this at the top row are never connected, even if they converge at depth. For pairs that pass this check, the shallow and deep thresholds are then applied row by row, so that a larger gap can be accepted at depth. In particular, when the two thresholds are equal, the geometry at depth cannot connect two fault sections whose top-row gap exceeds that value.

**Maximum azimuth, rake, and dip differences**

Define the maximum allowable differences in azimuth, rake, and dip between fault sections when determining fault clusters.
These criteria control which fault sections are considered geometrically and kinematically compatible within the same fault system and can potentially participate in multi-fault ruptures.
For example, if the maximum azimuth difference is set to 40°, two fault sections whose azimuth difference exceeds 40° cannot be directly connected under this clustering criterion. Consequently, a multi-fault rupture cannot connect those sections directly through that link.

| Criterion | What it controls | Effect of increasing threshold | Range |
|---|---|---|---|
|Maximum gap|Distance between fault sections|Allows larger spatial gaps|0 km – user-defined|
|Maximum azimuth change|Change in strike between sections|Allows larger changes in orientation|0° – 90°|
|Maximum dip difference|Change in dip angle between fault sections|Allows greater differences in fault dip|0° - 90°|
|Maximum rake difference|Difference in rupture mechanism|Allows increasingly different mechanisms|0° - 180°|

**Maximum aspect ratio**

Defines the maximum allowable ratio between rupture length along strike (\(L\)) and down-dip width (\(W\)):

\[
L/W
\]

This parameter is used to filter out candidate ruptures whose aspect ratios exceed the specified threshold. 

For long faults—for example, L = 200 km and W = 15 km—the aspect ratio can become very high. If such a fault is represented as a single fault section, the full-fault rupture may be filtered out (as in historical/modern strike-slip examples such as San Francisco 1906, Denali 2002, or Kahramanmaraş 2023). In these cases, discretizing the fault into multiple fault sections allows adjacent subsections to rupture together and form the full-length rupture.

The aspect-ratio filter applies only during the generation of elementary ruptures; therefore, multi-fault ruptures with L/W exceeding the threshold are not discarded by this filter.

**Maximum Mw**

Defines the maximum magnitude allowed in the rupture catalogue. For example, setting the maximum magnitude to 7.5 prevents the code from generating candidate ruptures with magnitudes greater than Mw 7.5.

**Output Catalogue Name**

Specifies the name of the generated rupture catalogue.
Generating the rupture catalogue can be computationally demanding. Once the catalogue has been generated and saved, it can be reused in subsequent runs without repeating the catalogue-generation stage. To do this, enter the existing catalogue filename in the **Pre-processed Rupture Catalog** field, allowing the inversion to be rerun using the previously generated catalogue.

**Other parameters**

The shear modulus is fixed at 30 GPa. It is possible to change it in the getModelParameters.m function at line 158: params.mu = 3e10; % Shear Modulus in Pascal (Nm^-2)

## 3. Inversion data and constraints

### 3.1. Geological slip-rate constraint

The geological slip-rate constraint is the only mandatory constraint file.

Load a `.txt` file containing the following fields:

| Field | Description | Unit |
|---|---|---|
| `FaultName` | Fault-section name | — |
| `SRmin` | Minimum prescribed slip rate | mm/yr |
| `SRmax` | Maximum prescribed slip rate | mm/yr |

Ensure that `FaultName` is consistent across all input files used throughout the workflow.
The `[SRmin, SRmax]` interval is treated as a ~95% confidence range ($\pm 2\sigma$), deriving the standard deviation as `(SRmax - SRmin) / 3.92` (and likewise for optional point slip-rate bounds).

### 3.2. Optional constraints

The following constraints can be included in the inversion when the corresponding information is available.

**Paleoseismic event rates**

Load a `.txt` file containing:

| Field | Description |
|---|---|
| `FaultName` | Fault-section name |
| `Lon` | Longitude of the paleoseismic site, in decimal degrees |
| `Lat` | Latitude of the paleoseismic site, in decimal degrees |
| `MeanRate` | Mean paleoseismic event rate |
| `MaxRate` | Maximum paleoseismic event rate |
| `MinRate` | Minimum paleoseismic event rate |

The code uses the site coordinates to assign the paleoseismic event-rate constraint to the corresponding fault subsection.
The `[MinRate, MaxRate]` interval is treated as a 95% confidence range ($\pm 2\sigma$), deriving the standard deviation as `(MaxRate - MinRate) / 3.92`.

**Regional MFD**

Load a `.txt` file containing the following fields:

| Field | Description |
|---|---|
| `magBin` | Magnitude-bin value |
| `rate` | Incremental occurrence rate for that magnitude bin |

If this file is provided, it takes precedence over the regional MFD calculated internally from the regional b-value and the seismic moment rates of the faults.

**Single Fault b-value**

Load a `.txt` file containing:

| Field | Description |
|---|---|
| `FaultName` | Fault-section name |
| `bValue` | Target Gutenberg–Richter b-value |

The inversion penalizes departures of the resulting fault-specific magnitude distribution from the specified b-value. In this version (v.1.2.1), the fault-level $b$-value constraint uses an Aki-type estimator aggregated over all ruptures intersecting each fault, with a `[0.1, 2]` cap and an active-rupture threshold (`nAct > 2`). Keep in mind two practical caveats when using it: (1) multi-fault ruptures whose magnitude is governed by neighboring faults can shift the estimated local $b$-value and bias the constraint, and (2) clamping/thresholding (`[0.1, 2]` cap and `nAct > 2`) can flatten gradients or allow local energy to drop/reset if active ruptures are turned off. In next versions, this is planned to be replaced by a direct comparison between a target per-fault MFD (built from each fault's target $b$-value) and the modeled fault MFD, analogous to the regional MFD.

**Segmentation constraint**

Use this constraint to penalize rupture scenarios involving selected pairs of fault sections.

Load a `.txt` file containing:

| Field | Description |
|---|---|
| `FaultA` | Name of the first fault section |
| `FaultB` | Name of the second fault section |

The code penalizes candidate ruptures that involve both specified fault sections. The effect depends on the segmentation-constraint weight; a finite penalty does not necessarily exclude these ruptures entirely.

**Point slip-rate constraint**

Load a `.txt` file containing:

| Field | Description |
|---|---|
| `FaultName` | Fault-section name |
| `Lon` | Longitude, in decimal degrees |
| `Lat` | Latitude, in decimal degrees |
| `SRmin` | Minimum prescribed slip rate, in mm/yr |
| `SRmax` | Maximum prescribed slip rate, in mm/yr |

The code assigns the specified slip-rate bounds to the subsection corresponding to the input coordinates. These bounds override the values assigned to that subsection through the mandatory fault-level slip-rate constraint.

### 3.3. Fault time settings

The fault time settings define the parameters required for the time-dependent BPT calculations. The two files described in this section are optional. The code can take into account the time dependance even if the time eplased is unkwon for all fault sections in the database.

Load a `.txt` file containing:

| Field | Description |
|---|---|
| `FaultName` | Fault-section name |
| `StartFrac` | Starting fraction of the fault section affected by the historical rupture |
| `EndFrac` | Ending fraction of the fault section affected by the historical rupture |
| `LastEventYr` | Year of the most recent event |

For example, a fault section with `StartFrac = 0` and `EndFrac = 1` is assumed to have ruptured over its entire length during the last event. If `LastEventYr = 1940`, the most recent event occurred in 1940. If this file is not uploaded the code will compute the time dependacy assuming that for each fault section the time elapsed interval and the historical open interval are unkown (following Field, 2015). `StartFrac` and `EndFrac` are measured along the fault trace in the order in which the vertices are listed in the input file (0 = first vertex, 1 = last vertex). The code handles any internal reorientation automatically.
If `StartFrac`–`EndFrac` intervals overlap for the same fault, only the most recent event (`LastEventYr`) should be entered—do not enter multiple overlapping rows for the same section (e.g., if one row covers `0.0–0.6` and another `0.4–1.0` on `0.4–0.6`, keep only the last event rather than overlapping intervals).
Disjoint intervals are supported for long faults with partial paleoseismic coverage—for example, one row with `StartFrac = 0.0`, `EndFrac = 0.3` and a second row with `StartFrac = 0.7`, `EndFrac = 1.0`—leaving uncovered subsections (`0.3–0.7`) as `NaN`.

| `FaultName` | `StartFrac` | `EndFrac` | `LastEventYr` |
|---|---|---|---|
| Fault1 | 0.0 | 0.3 | 1900|
| Fault1 | 0.7 | 1.0 | 1800|

Load a second `.txt` file containing:

| Field | Description |
|---|---|
| `minMw` | min bound of the magnitude range |
| `maxMw` | max bound of the magnitude range |
| `CV` | Aperiodicity of the recurrence-time distribution |

If this file is not uploaded, the code will use these values as default: if Mw <= 6.7 - CV = 0.5; if Mw <= 7.2 - CV = 0.4; if Mw <= 7.7 - CV = 0.3;
    and if Mw > 7.7 - CV = 0.2.

**Start year of the Open Historical Interval**

Defining the beginning of the period during which no rupture is known to have occurred.

> **Warning on `Telaps`, `opHistInt` ($T_H$), and subsection recurrence (`subTmean`):**  
> In `processAnnealingResults`, subsection mean recurrence (`subTmean = 1 / subEventRate_Poisson_base`) is computed from the total participation rate across **all** ruptures in the inversion catalog (unfiltered by magnitude), whereas `Telaps` typically reflects the time elapsed since the last historical, paleoseismic, or surface-rupturing event.  
> - **Consistency requirement:** If moderate ruptures (e.g., $M_w\ 5.0\text{–}5.8$) dominate the catalog rate while `Telaps` refers only to larger "resetting" events, normalized elapsed time ($\eta_k = \text{Telaps} / \mu_{\text{sub}}$) will be inflated and BPT probabilities/gains overestimated.  
> - **Handling incomplete historical records:** If your rupture catalog extends down to moderate magnitudes ($M_w\ 5.0\text{–}5.5$) where historical completeness is uncertain or fault attribution is ambiguous, **do not assign a `Telaps` from a larger historical event** to those subsections. Instead, leave `Telaps = NaN` on unconstrained subsections and use the Open History Interval (`opHistInt`, $T_H$) calibrated to the completeness period of the minimum catalog magnitude.

**Forecast Time Window**

Specifies the duration of the forecast window, in years, over which the Poissonian and BPT probabilities are calculated.

**Year for Computing Elapsed Time**

Specifies the reference year used to calculate the elapsed time since the last earthquake and the open historical interval.
For example, if LastEventYr = 1940 and the reference year is 2026, the elapsed time is:[2026-1940=86\text{ years}].
If left empty, the current year from the system clock is used. For reproducible results, set it explicitly. The elapsed times are stored in the rupture catalogue, so changing this value requires regenerating the catalogue.

## 4. Simulated annealing settings

### 4.1. Constraint weights

The first four fields define the weights assigned to the corresponding constraints relative to the geological slip-rate constraint.
Weights can range from 0 to a sufficiently large value (e.g., (10^6)). A weight of 1 assigns the corresponding constraint a nominal weight equal to that of the slip-rate constraint. A weight of 0 effectively disables the corresponding penalty term.
The appropriate weights depend on the objective of the analysis and the relative importance assigned to each constraint. The total objective function combines distinct physical and statistical terms, each with its own units, scale, and magnitude:

* **Slip rate (`energySR`)**: Normalized box-constraint violation squared ($\chi^2$-like, dimensionless). It acts as a primary constraint with an implicit weight of `1` and is not scaled by an adjustable weight parameter.
* **Paleoseismic (`energyPaleo`)**: Normalized residual squared ($\chi^2$-like, dimensionless), scaled by `weightPaleo`. A residual of $1\sigma$ contributes $\sim 1$ per site.
* **Regional MFD (`energyMFD`)**: Sum of squared differences in $\log_{10}$ incremental rate per bin, scaled by `weightMFD`. A one-decade discrepancy corresponds to a difference of $1$ ($\text{contribution} \approx 1$ before weighting).
* **Local MFD (`energyLocalMFD`)**: Fault-level $b$-value energy term (`localBEnergy`), scaled by `weightLocalMFD`.
* **Segmentation (`energySeg`)**: Linear sum of rates on forbidden/flagged ruptures (`rates(isBad)`), expressed in $\text{events/yr}$ (typically $\sim 10^{-6}\text{–}10^{-4}\text{ events/yr}$), scaled by `weightSeg`.
* **L2 regularization (`energyL2`)**: Sum of squared rupture rates ($\sum r_i^2$), in $(\text{events/yr})^2$ (typically $\sim 10^{-12}\text{–}10^{-8}$ for individual rates), scaled by `weightL2`.

Because these terms have different physical dimensions and numerical magnitudes, setting all GUI weights to the same value (for example, `1`) **does not** give each constraint equal practical influence on the inversion:

* Suppose a slip-rate violation exceeds its bound by $1\sigma$ on a subsection: `energySR` increases by $\sim 1$.
* Meanwhile, a forbidden rupture with a rate of $10^{-5}\text{ events/yr}$ contributes only $10^{-5}$ to `energySeg` when `weightSeg = 1`, and an L2 term with rates around $10^{-4}\text{ events/yr}$ contributes on the order of $10^{-8}$ per rupture when `weightL2 = 1`.
* Conversely, a 10x ($\Delta\log_{10} = 1$) offset in an MFD bin contributes $\sim 1$ before `weightMFD`.

As a result, weights should be tuned empirically relative to the actual scale of each term in your dataset rather than interpreted as normalized importance shares.

### 4.2. Number of SA runs

Specifies the number of independent simulated annealing runs.
Because SA is a stochastic optimization algorithm, different runs can produce different rupture-rate solutions. A sufficiently large number of independent runs is recommended to characterize the variability among solutions; for example, more than 20-50 runs may be appropriate.
To record a random seed for each run, open `getmodelparameters.m` and uncomment the following line:

params.seed = randi(100000);

This allows the generated seed to be recorded and used to reproduce a run, provided that the relevant random-number handling and execution conditions remain unchanged.

### 4.3. Number of iterations

Specifies the number of iterations performed by the simulated annealing algorithm.
The required number depends on the size and complexity of the problem. As an initial guideline, approximately `2,000` iterations per candidate rupture can be considered. This is a starting point rather than a universal requirement, and convergence and solution variability should be assessed for the specific application.

## 5. Outputs and additional tools

NEXTQUAKE automatically saves the generated figures and a log file containing information about each run in the output folder.

Additional tools are available for producing supplementary results:

plotLocalMFD(bestRates, invData, targets, subsectionData, params)
exportInputToOpenQuake(bestRates, outputs, invData, All_Rupture_Candidates, faultResults, params)
save_all_ruptures_SD_Batched(All_Final_Ruptures, subsectionData)

These functions can be used to:

plotLocalMFD: plot the magnitude–frequency distribution of individual fault sections.
exportInputToOpenQuake: export the optimized rupture rates as OpenQuake input files for subsequent PSHA calculations. Both Poissonian and BPT-based inputs can be exported.
save_all_ruptures_SD_Batched: save the rupture catalogue and associated subsection information in batches.

To generate fault-specific MFD plots, export OpenQuake input files, or save additional plots showing the candidate ruptures, uncomment the corresponding function calls in NEXTQUAKE.m.

**OpenQuake compatibility:** The export functionality has been tested with OpenQuake version 3.26.2.

# Contributors
Alessandro Valentini - University of Vienna, Department of Geology

Code review, debugging and performance optimization were carried out with the assistance of Claude (Anthropic). All code was reviewed, tested and validated by the author, who take full responsibility for its content.

# Licensing and citation
If you use this code, please cite the paper (...) and the Zenodo DOI (https://doi.org/10.5281/zenodo.23160969).
This project is licensed under the MIT License - see the LICENSE file for details.

# Contact
alessandro.valentini@univie.ac.at

# Acknowledgments
This work was carried out within the framework of the Austrian Science Fund (FWF) project NEXTQUAKE (Project no.:  PAT  2160424, Grant-DOI:10.55776/PAT2160424). 
