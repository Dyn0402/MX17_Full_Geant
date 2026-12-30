# MX17 Full Geant4 Simulation
## n_TOF X17 experiment — Dylan Neff

Full 4-arm Geant4 simulation of the MX17 detector for the reaction
**³He + n → ⁴He + X17**, **X17 → e⁺e⁻**.

The simulation fires correlated e⁺/e⁻ pairs from the He-3 target centre with
correct X17 kinematics (Lorentz-boosted decay) and tracks both particles
through the complete 4-arm detector stack. Output is a **flat hit-level ROOT
tree** (one entry per step in a sensitive volume) intended to be sampled by the
Python fast-MC (`nTof_x17/MX17_Simulation`) in place of geometric acceptance
approximations.

---

## Geometry overview

Beam axis = **+Y** (floor → ceiling). Four identical detector arms are placed
at **±X** (arms 0, 1) and **±Z** (arms 2, 3) in the transverse plane.
The He-3 target is at the **origin**, surrounded symmetrically by all four arms.

```
                  Arm 2 (+Z)
                     |
        Arm 1 (−X) ──●── Arm 0 (+X)       ● = He-3 target at origin
                     |
                  Arm 3 (−Z)

  Beam along +Y (into page)
```

Geometry plots (top-down and 3D) can be regenerated at any time:
```bash
python scripts/plot_geometry.py          # saves PNG files to scripts/
python scripts/plot_geometry.py --interactive   # opens live pyvista window
```

---

## He-3 target

Pressurised cylinder with axis along **Y** (beam direction).

| Component         | Material                   | Radius / thickness  |
|-------------------|----------------------------|---------------------|
| He-3 gas          | ³He at 500 bar, 62.7 mg/cm³ | r = 1.5 cm         |
| Al wall           | Aluminium                  | 0.5 mm              |
| CFRP outer shell  | C-fibre/epoxy, 1.55 g/cm³  | 1.2 mm              |

Cylinder length: **5 cm** along Y. Production vertex sampled **uniformly inside
the gas volume** (uniform disk in r, uniform in Y) for each event.

---

## Detector stack per arm

The front face of the MM window is at `mm_distance` (default **25 cm**) from
the origin. All depths below are measured from that front face.

### Micromegas

| Layer                  | Material         | Thickness | G4 volume name        |
|------------------------|------------------|-----------|-----------------------|
| Gas window             | Mylar (PET)      | 40 µm     | `GasWindow_Mylar`     |
| Gas window coat        | Aluminium        | 0.1 µm    | `GasWindow_Al`        |
| Drift cathode          | Kapton           | 50 µm     | `DriftCathode_Kapton` |
| Drift cathode Cu       | Copper           | 9 µm      | `DriftCathode_Cu`     |
| **Drift gas** ★        | **active gas**   | **30 mm** | **`DriftGas`**        |
| Micromesh              | Stainless steel  | 30 µm     | `Micromesh`           |
| **Amp gas** ★          | **active gas**   | **150 µm**| **`AmpGas`**          |
| Resistive paste        | C/acrylic, 1.4 g/cm³ | 100 µm | `ResistivePaste`    |

Active area: **39.9 × 36.0 cm** (u × v), step limit 100 µm in gas volumes.

> **Measured 2026-08-11** (this replaced an unsourced 38 × 34 cm estimate — an
> 11 % area change). `u` is the full metallised strip region: 512 strips at
> 0.78 mm, 399.36 mm of metal, with no passivation. `v` — **the axis along the
> beam** — loses ~19 mm at each end to a passivated band on the strip plane,
> leaving 359.9 ± 1.8 mm. Two independent measurements agree to 1–2 mm: the
> June 2026 cosmic bench against the M3 telescope (all five chambers,
> `nTof_x17/common/mx17_active_area.py`) and n_TOF beam run_79 paired strip
> clusters with no external reference (chambers A/B/C,
> `nTof_x17/ntof_active_area/report.html`). The band is centred, so no
> placement offset changed with it.

### PCB stack

| Layer        | Material              | Thickness | G4 volume name  |
|--------------|-----------------------|-----------|-----------------|
| Kapton       | Kapton                | 50 µm     | `PCB_Kapton`    |
| Cu × 4       | Copper                | 26 µm ea. | `PCB_Cu_1–4`    |
| FR4 × 4      | Epoxy-glass, 1.85 g/cm³| 100 µm ea.| `PCB_FR4_1–4` |
| Rohacell 51  | PMI foam, 0.052 g/cm³ | 5 mm      | `PCB_Rohacell`  |
| Al foil      | Aluminium             | 50 µm     | `PCB_AlFoil`    |

### Air gap 1 — 20 mm

### Trigger scintillator wall

| Layer           | Material              | Thickness | G4 volume name          |
|-----------------|-----------------------|-----------|-------------------------|
| Black mylar tape| Mylar (PET), light-tight | 200 µm | `ScintWall_BlackTape1`  |
| **Trigger scint ★** | **PVT plastic**   | **3 mm**  | **`PlasticScint`**      |
| Black mylar tape| Mylar (PET)           | 200 µm    | `ScintWall_BlackTape2`  |
| Al foil         | Aluminium             | 50 µm     | `ScintWall_AlFoil`      |

Active area: **48 × 48 cm** (u × v).

### Air gap 2 — 20 mm

### Liquid scintillator stack

Each LAB layer is preceded by an inner CFRP liner and Al reflector (inside the
structural CFRP walls). The full cell sequence is:

| Layer             | Material            | Thickness | G4 volume name      |
|-------------------|---------------------|-----------|---------------------|
| CFRP wall         | C-fibre/epoxy       | 2 mm      | `LS_CFRP_1`         |
| Inner CFRP liner  | C-fibre/epoxy       | 600 µm    | `LS_InnerCFRP_1`    |
| Al liner          | Aluminium           | 40 µm     | `LS_Al_1`           |
| **LS 1** ★        | **LAB, 0.86 g/cm³** | **2 cm**  | **`LiqScint_1`**    |
| CFRP wall         | C-fibre/epoxy       | 2 mm      | `LS_CFRP_2`         |
| Inner CFRP liner  | C-fibre/epoxy       | 600 µm    | `LS_InnerCFRP_2`    |
| Al liner          | Aluminium           | 40 µm     | `LS_Al_2`           |
| **LS 2** ★        | **LAB**             | **2 cm**  | **`LiqScint_2`**    |
| CFRP wall         | C-fibre/epoxy       | 2 mm      | `LS_CFRP_3`         |

Active area: **45 × 45 cm** (u × v).  Total stack depth: **~47.3 mm**.
LAB definition: C₁₈H₃₀ (JUNO recipe), density 0.86 g/cm³.

### Air gap 3 — 10 mm

### Back plastic scintillators

Two **20 × 30 cm × 2 cm** PVT bars per arm, placed side-by-side in the
horizontal transverse direction (u), giving **~40 cm (u) × 30 cm (Y/beam)**
combined coverage. Each bar is individually wrapped: Al foil directly on the
scintillator surface, then black mylar tape on the outside. ~3 mm gap between
wrapped bars.

| Component           | Material                 | Thickness   | G4 volume name     |
|---------------------|--------------------------|-------------|--------------------|
| Black mylar tape    | Mylar (PET), light-tight | 200 µm      | `BackScintTapeL/R` |
| Al foil             | Aluminium (reflector)    | 20 µm       | `BackScintAlL/R`   |
| **Left bar** ★      | **PVT plastic**          | **20×30×2 cm** | **`BackScintL`** |
| **Right bar** ★     | **PVT plastic**          | **20×30×2 cm** | **`BackScintR`** |

Geant4 nesting: tape envelope → Al envelope → PVT scint (all concentric).

★ = scored sensitive volume (hits recorded in output tree)

---

## Passive mechanics (`--mechanics`, off by default)

The default geometry has no support structure: the SiPM bars, the plastics and the liquid cell hang in air. The option
`--mechanics data/geometry/ntof_mechanics_g4.csv` adds the passive mechanics of the n_TOF arms. These come from
Pierfrancesco's CAD of the four arms, received on 10 Dec 2026. They are the inner and outer aluminium plates of each SiPM
wall plane, the bar frame of each wall plane, the corner brackets that hold the chambers, and four 55 x 55 mm corner
posts, 783 mm long along the beam. In total that is 248 boxes and 40.6 kg of aluminium.

- **Since 2026-12-28 the table has no rear aluminium sheet behind the SiPM bars** (`plate_out`, 2 mm, four boxes). It was removed from all
  four walls before the July 2026 run (R. Mucciola; `nTof_x17/docs/SIPM_WALL_ALUMINIUM.md`). The table now has 244 boxes. The CAD state with the
  sheets is `ntof_mechanics_g4_with_rear_sheet.csv`; it is right for the May 2026 wall only. Every sample made with `--mechanics` before
  this date has the sheets. The numbers of boxes and the masses in this section include them.
- The table is made by `lnl_x17/mechanics/ntof_mechanics.py`. Each part is a box in the world frame. The density of each
  box is scaled so that its mass is the CAD's mass. Parts missing from the CAD file (the outer plate and a side bar of
  the +X wall plane, three of the corner posts) were filled in by symmetry; the table marks them `filled`.
- The wall-plane parts are moved radially by about 2 mm on each arm, so that the inner plate lands on the measured front
  of the SiPM wall (window + 11.0 cm).
- Every box is checked for overlaps when it is placed. A box that overlaps another volume is left out and named in the
  log. With the current chamber model, 30 small bracket pieces (2.3 kg) overlap the chamber PCB and support plate and
  are left out, so 218 parts (38.3 kg) are placed. The chamber model here and the CAD differ by a few mm at the corners.
- Material: aluminium (ask: the posts and brackets may be steel).
- Effect on X17/IPC pairs (3000 events, 10 Dec 2026): the hit counts in every detector agree with and without the
  mechanics within the statistics. The mechanics matter mostly for backgrounds (neutron capture and scattering in
  40 kg of aluminium), which have not been run with them yet.

---

## Local coordinate frame per arm

Each arm has a local (u, v, w) frame used for hit positions in the output:

| Axis | Direction in world | Description |
|------|--------------------|-------------|
| u    | horizontal transverse (±Z for ±X arms, ±X for ±Z arms) | across the detector face |
| v    | +Y (beam axis)     | along the beam direction |
| w    | outward radial     | depth into the detector (0 = MM front face) |

Arm IDs: **0 = +X**, **1 = −X**, **2 = +Z**, **3 = −Z**.

---

## Physics list

| Component | Detail |
|-----------|--------|
| EM | `G4EmStandardPhysics_option4` — Livermore models below 100 keV, accurate Bremsstrahlung, Auger, delta rays |
| Hadronic | `FTFP_BERT_HP` — high-precision neutron data below 20 MeV |
| Decay | `G4DecayPhysics` + `G4RadioactiveDecayPhysics` |
| Step limits | 100 µm in Micromegas gas; 1 mm in He-3 gas |
| Production cuts | 10 µm for e±, 100 µm for γ/p |

---

## Primary generator

The reaction is **³He + n → ⁴He\*** with the ⁴He\* at rest in the lab frame
(slow neutron capture). The ⁴He\* de-excitation at **20.58 MeV** produces an
e⁺e⁻ pair via one of two modes, chosen randomly each event:

**X17 signal mode** (`event_type = 0`):
- ⁴He\* → ⁴He + X17 (mass 16.8 MeV, emitted **isotropically**)
- X17 → e⁺e⁻ in the X17 rest frame (isotropic), boosted to lab along the random X17 direction
- β ≈ 0.578, opening angle peaked near 120°

**IPC background mode** (`event_type = 1`):
- ⁴He\* → ⁴He + γ\* (virtual photon, emitted **isotropically**, same transition energy)
- Invariant mass Mee sampled from **dN/dMee ∝ 1/Mee** (log-uniform, 2mₑ → 20.58 MeV)
- γ\* → e⁺e⁻ in the γ\* rest frame (isotropic), boosted to lab
- Broadly distributed opening angles; pairs more asymmetric in energy than X17

Both modes sample the production vertex **uniformly inside the He-3 cylinder**
and record it in the EventTree.

The fraction of IPC events is set by `--ipc` (default **0.5** — equal statistics
for building event pools). The physical ratio is what the experiment measures, so
the pools should be reweighted in analysis, not baked into the simulation.

**Single-particle mode** (`--single`): fires one particle at a fixed energy and
angle from the origin, useful for efficiency cross-checks.

**Neutron-beam mode** (`--neutron <flux.root> <lambda2d.root>`, `event_type = 2`):
fires neutrons along +Y from y = −20 cm with energy sampled from the EAR2 Ph3
evaluated flux (`data/fluxEAR2-Ph3_in_different_units.root`,
histogram `flux_n_pulse_NOisolet_100bpd`, restricted to `--emin/--emax`,
default < 1 keV) and transverse position from the energy-dependent radial
profile (`data/lamda2DvsEn_EAR2.root`, `Lambda2D`). The first `nCapture` of
the primary neutron is recorded in the EventTree (`capture_vol`, `cap_x/y/z`,
`neutron_E_eV`) for the capture budget and the gamma-source library.
Normalisation: **7.31×10⁶ neutrons/pulse below 1 keV** (from the flux file).
NOTE: Geant4 does not simulate internal pair conversion — this mode covers
capture-γ *external* conversion and singles; He-3 IPC/X17 remain explicit modes.

**Gamma-source mode** (`--gamma-source <capture_lib.csv>`, `event_type = 3`):
biased wall-background generator. Re-emits capture-cascade γs (IAEA-PGAA line
tables for ²⁸Al / ¹³C / ²H baked in) from a capture-vertex library produced by
`scripts/make_capture_library.py` from a neutron run. Event weight =
(wall captures/neutron) × (Σ Iγ) / N_generated. Eγ is stored in `inv_mass`.

---

### Late and background electrons of n_TOF (since 2026-12-29)

- `--crossing <Emin>[:cx,cy,cz[:hx,hy]] --pair-vertex-lib births.csv --pair-vertex-vol ""`: electrons of the ¹²B decay, born in the counters at the
  points of the list, in **all** directions. 70 % are drawn towards a rectangle around (cx,cy,cz), and `EventTree.weight` corrects for this.
  Sum the weights; the mean is 1 per electron above `Emin`, and no weight is above 3.3. `event_type` is 6 and `inv_mass` holds the kinetic energy.
  **Never aim all electrons at the capsule.** 69 % of the crossing tracks at 20–200 mm from the axis come from electrons that start in another direction
  and scatter (nTof_x17 `rerun/ntof/holistic5`). Births must be even in height; the lists are not in this repo.
- `--skim2 <w>`, `--pair-kill <mm>`: keep only events with a second arm, and stop particles that can no longer reach a chamber. The second one is
  for pairs from the capsule only, not for electrons born in the counters.
- `--pub-capsule`, `--wrap-profile <file>`: capsule as published (arXiv:2601.01168: 25 mm outside, 1.2 mm fibre, 0.5 mm aluminium), and a measured
  outer shape of the fibre.
- `--room <table>`: the EAR2 room as extra parts. The tables come from n_TOF input and are not public. Tables made before 2026-12-29 have
  "plastic" for the windows of the beam pipe, which contains three times too much hydrogen. Use the material `kapton`
  (nTof_x17 `rerun/ntof/holistic6/tools/fix_pipe.py`).

### Axes and height of the EAR2 beam profile (2026-12-30)

The tables `data/ear2_profile_*` are in the axes of n_TOF's FLUKA geometry. The EAR2 hall is turned by 141.84° against them (to be confirmed by n_TOF).
Use `--beam-turn 141.84` together with the table of 19.65 m, the height of the capsule. Never correct only one of the two: they partly cancel
(nTof_x17 `rerun/ntof/holistic6`). Without the option the old behaviour is kept.

## Building on lxplus

```bash
ssh lxplus.cern.ch
git clone <repo> MX17_Full_Geant
cd MX17_Full_Geant

# Load Geant4 + ROOT from CVMFS (run once per login shell)
source scripts/setup_lxplus.sh

# Build (Release mode, up to 8 cores)
bash scripts/build.sh

# Optional clean rebuild
bash scripts/build.sh clean
```

The setup script automatically selects Geant4 11.2 (falling back to 11.1) and
ROOT via LCG on AlmaLinux 9. If a CVMFS node is not available the script will
print a clear error.

---

## Running

```bash
# X17 pairs, 10000 events, ArCF4 gas, 4 threads
build/mx17_full_sim -n 10000 -g ArCF4 -t 4 -o /eos/.../x17_run1

# Single-particle mode: 8 MeV e-, 90° from beam axis, toward arm 0 (+X)
build/mx17_full_sim -n 10000 --single e- 8 90 0 -o /tmp/singletrack_test

# Verbose (prints hit/event summary every 1000 events)
build/mx17_full_sim -n 1000 -v -o /tmp/test
```

### Command-line options

| Flag | Default | Description |
|------|---------|-------------|
| `-n <N>` | 10000 | Number of events |
| `-o <path>` | `x17_output` | Output file base (no extension) |
| `-s <seed>` | time-based | Random seed |
| `-t <N>` | 1 | MT threads (each writes its own file) |
| `-g <gas>` | `ArIso` | MM drift gas: `ArCF4`, `ArIso`, `HeEth`, `ArCO2`, etc. |
| `-v` | off | Verbose event printout |
| `--mass <MeV>` | 16.8 | X17 mass |
| `--energy <MeV>` | 20.58 | ⁴He\* transition energy (used by both X17 and IPC modes) |
| `--ipc <frac>` | 0.5 | Fraction of events generated as IPC (0 = all X17, 1 = all IPC) |
| `--dist <cm>` | 22.0 | Arm distance (MM front face to origin) |
| `--single <name> <E> <θ> <φ>` | off | Single-particle mode: `e-`, `e+`, etc. |
| `--neutron <flux> <profile>` | off | Neutron-beam mode (EAR2 flux + Lambda2D ROOT files) |
| `--emin / --emax <eV>` | 1e-3 / 1000 | Neutron sampling window |
| `--gamma-source <lib.csv>` | off | Biased wall-background γ mode (capture library) |
| `--mechanics <csv>` | off | Passive n_TOF arm mechanics from the CAD (see "Passive mechanics" below) |

---

## Output

Two ROOT TTrees per file (`USE_ROOT` CMake flag, auto-detected).
In MT mode each thread writes `<outfile>_t<N>.root`; merge with `hadd`.

### HitTree — one entry per step in a sensitive volume

| Branch | Type | Units | Description |
|--------|------|-------|-------------|
| `eventID` | Int | — | Links hits from the same pair |
| `trackID` | Int | — | 1 = e⁻, 2 = e⁺, >2 = secondary |
| `parentID` | Int | — | Parent track ID |
| `armID` | Int | — | 0=+X, 1=−X, 2=+Z, 3=−Z |
| `detType` | Char[32] | — | `DriftGas`, `AmpGas`, `PlasticScint`, `LiqScint_1`, `LiqScint_2`, `BackScintL`, `BackScintR` |
| `particle` | Char[32] | — | `e-`, `e+`, `gamma`, … |
| `u`, `v`, `w` | Double | mm | Local hit position (u=transverse, v=beam, w=depth) |
| `edep` | Double | eV | Energy deposited in this step |
| `ke` | Double | MeV | Particle kinetic energy at step start |
| `time` | Double | ns | Global time |
| `gx`, `gy`, `gz` | Double | mm | Global hit position |
| `px`, `py`, `pz` | Double | — | Momentum unit vector |

### EventTree — one entry per event (generated pair truth)

| Branch | Type | Units | Description |
|--------|------|-------|-------------|
| `eventID` | Int | — | Event number |
| `event_type` | Int | — | 0 = X17 signal, 1 = IPC background, −1 = single-particle |
| `vtx_x`, `vtx_y`, `vtx_z` | Double | mm | Production vertex in He-3 gas |
| `inv_mass` | Double | MeV | Pair invariant mass: m_X17 (signal) or sampled Mee (IPC) |
| `em_ke`, `ep_ke` | Double | MeV | e⁻ / e⁺ kinetic energy |
| `em_px/py/pz` | Double | — | e⁻ momentum unit vector |
| `ep_px/py/pz` | Double | — | e⁺ momentum unit vector |
| `openingAngle` | Double | deg | True opening angle between e⁻ and e⁺ |

The vertex is sampled uniformly within the He-3 cylinder (radius 1.5 cm, ±2.5 cm along Y).
Momentum unit vector + kinetic energy fully specify the 4-momentum of each lepton.
In single-particle mode the vertex is always (0, 0, 0).

### Reading individual files in Python

The output files are processed directly — no merging needed. Use uproot's
`iterate` to stream one file at a time to avoid loading everything into memory:

```python
import uproot, numpy as np, glob

files = sorted(glob.glob("/eos/.../pairs/x17_ipc_pairs_job*_t0.root"))

for path in files:
    with uproot.open(path) as f:
        evts = f["EventTree"].arrays(library="pd")
        # Stream HitTree in 300k-row chunks
        for chunk in f["HitTree"].iterate(step_size=300_000, library="pd"):
            # process chunk ...
            pass

# Or load a single file's EventTree fully (it's small — ~2 MB per 100k events)
with uproot.open(files[0]) as f:
    evts = f["EventTree"].arrays(library="pd")
    x17  = evts[evts["event_type"] == 0]
    ipc  = evts[evts["event_type"] == 1]
```

---

## HTCondor submission (lxplus)

### Background campaign (see PLAN_NEUTRON_CAMPAIGN.md)

```bash
# Run B — neutron beam, 1e9 neutrons (100 × 10M), E < 1 keV
python3 scripts/submit_neutrons.py [--dry-run]

# Build the capture-vertex library from run B output
python3 scripts/make_capture_library.py \
    /eos/user/d/dneff/mx17_geant_sim_results/neutrons/ -o capture_lib.csv

# Run C — biased wall-background gammas from the library
python3 scripts/submit_neutrons.py --gamma-source capture_lib.csv
```

Consistency check to perform on run B: He3-IPC pairs/pulse implied by
(captures/pulse × 1.0e-8 radiative branch × 3.6e-3 IPC) vs Alberto's
1.12e-2/0.3 — the flux file gives 7.31e6 n/pulse < 1 keV, which implies
~2.6e-4 IPC/pulse, ~140× below Alberto's number. Resolve before quoting
absolute background rates (different flux assumption, energy range, or
channel definition).

### Pair production

`submit_pairs.py` runs the X17+IPC pair simulation at scale. Default: 100 jobs
× 100k events = **10M events total**, 50% X17 / 50% IPC, output to EOS.

```bash
# Dry run — print job list without submitting
python3 scripts/submit_pairs.py --dry-run

# Submit 10M events (100 jobs × 100k each)
python3 scripts/submit_pairs.py

# Custom scale / IPC fraction
python3 scripts/submit_pairs.py --njobs 200 --nevents 50000 --ipc 0.5

# Monitor
condor_q
```

Key options:

| Option | Default | Description |
|--------|---------|-------------|
| `--njobs` | 100 | Number of Condor jobs |
| `--nevents` | 100000 | Events per job |
| `--ipc` | 0.5 | IPC fraction (0 = all X17, 1 = all IPC) |
| `--outdir` | `/eos/user/d/dneff/mx17_geant_sim_results/pairs` | ROOT output (EOS) |
| `--jobdir` | `/afs/cern.ch/user/d/dneff/condor/mx17_pairs` | Condor files + logs (AFS) |
| `--flavour` | `workday` | HTCondor job flavour (~8 h); use `tomorrow` if jobs time out |

---

## Analysis (lxplus)

### Sanity check a single output file

```bash
python3 scripts/check_output.py \
    /eos/user/d/dneff/mx17_geant_sim_results/pairs/x17_ipc_pairs_job000_t0.root \
    -o check_job000.pdf
```

Prints a pass/fail summary (tree presence, EventTree physics non-zero, IPC
fraction, arm symmetry, etc.) and saves a 2-page PDF of key distributions.

### Full physics analysis across all jobs

`analyze_pairs.py` processes the individual unmerged ROOT files directly —
no `hadd` required. It streams each file in 300k-row HitTree chunks and
accumulates histograms, so memory stays bounded regardless of dataset size.

```bash
# Quick test on a few files
python3 scripts/analyze_pairs.py \
    /eos/user/d/dneff/mx17_geant_sim_results/pairs/x17_ipc_pairs_job00*.root \
    --max-files 5 -o quick_test.pdf

# Full run across all 100 jobs
python3 scripts/analyze_pairs.py \
    /eos/user/d/dneff/mx17_geant_sim_results/pairs/ \
    -o pair_analysis.pdf
```

The script answers five questions about the simulation:

| Question | What it measures |
|----------|-----------------|
| Q1 Acceptance | Fraction of events where e± reach each detector layer; double-trigger rate |
| Q2 Calorimetry | Truth Mee distribution + LS-edep invariant mass reconstruction |
| Q3 Asymmetry | Double-trigger acceptance vs energy asymmetry (low-KE particle stopping) |
| Q4 Pointing | MM track DCA to true vertex vs particle KE (multiple-scattering budget) |
| Q5 Angle reco | Reconstructed vs truth opening angle; RMS(Δθ) vs truth angle |
| Q6 MS budget | Analytic Highland x/X₀ budget per material layer vs measured upstream direction error |
| Q7 Direction errors | Per-particle ψ(estimator, truth) vs KE: upstream MS / drift-gas MS / PCA-fit error decomposition |
| Q8 Scatter localization | Effective scatter distance s_eff = t − δ/tanψ — localizes where the direction is destroyed |
| Q9 Method comparison | Opening-angle residuals for 7 estimators: first-MM-hit dir, PCA drift fit (±hit smearing), vertex-constrained lines (true vtx / target centre / drift centroid), trigger-scint pointing |

Output is a multi-page PDF. The `event_type` branch separates X17 signal
(type 0) and IPC background (type 1) throughout.

### Detector-response export for the Python fast-MC

```bash
python3 scripts/analyze_pairs.py /path/to/pairs/ \
    -o pair_analysis.pdf \
    --export-response geant4_response.json
```

Writes a JSON summary consumed by `nTof_x17/MX17_Simulation/geant4_response.py`:
P(ψ | KE) direction-error tables for several estimators (multiple-scattering
smearing), P(edep | E_total) calorimeter tables with upstream-loss correction
fits (invariant-mass response), and σ68/bias-vs-energy validation curves.
The fast-MC enables it via `SimConfig.g4_response_path` (see
`MX17_Simulation/detector_config.py`). Regenerate after any geometry change —
the tables bake in the target wall, arm distance, and gas of the run that
produced them.

---

## Integration with Python fast-MC

The Python fast-MC (`nTof_x17/MX17_Simulation`) replaces its geometric
straight-line propagation with direct sampling from the Geant4 event pools.
For each simulated time window the fast-MC draws events from the merged ROOT
file rather than generating them analytically, inheriting the full Geant4
detector response (multiple scattering, energy loss, stopping, acceptance).

The `event_type` branch allows independent sampling of X17 and IPC pools at
whatever assumed signal/background ratio the analysis requires.

---

## File structure

```
MX17_Full_Geant/
├── CMakeLists.txt
├── mx17_full_sim.cc           Main: CLI parsing, RunManager setup
├── include/
│   ├── SimConfig.hh           All geometry + run parameters
│   ├── DetectorConstruction.hh
│   ├── HitData.hh             Per-hit data struct
│   ├── EventData.hh           Per-event struct (PairKinematics + hit vector)
│   ├── X17PrimaryGenerator.hh Pair kinematics / single-particle mode
│   ├── SteppingAction.hh      Fills HitData per step in scored volumes
│   ├── EventAction.hh
│   ├── RunAction.hh           Writes HitTree + EventTree
│   ├── ActionInitialization.hh
│   ├── PhysicsList.hh
│   └── SensitiveDetector.hh
├── src/
│   ├── DetectorConstruction.cc  He-3 target + 4 arms; all materials
│   ├── X17PrimaryGenerator.cc
│   ├── SteppingAction.cc
│   ├── EventAction.cc
│   ├── RunAction.cc
│   ├── ActionInitialization.cc
│   ├── PhysicsList.cc
│   └── SensitiveDetector.cc
├── macros/
│   └── run_default.mac
└── scripts/
    ├── setup_lxplus.sh        Load GCC 13 + Geant4 + ROOT from CVMFS
    ├── build.sh               CMake configure + make
    ├── submit_pairs.py        HTCondor submission for X17+IPC pair run (10M events)
    ├── check_output.py        Sanity check a single ROOT output file (pass/fail + PDF)
    ├── analyze_pairs.py       Physics analysis across all jobs → multi-page PDF (Q1–Q5)
    └── plot_geometry.py       2D + 3D detector geometry plots (pyvista)
```

---

## Notes

1. **He-3 isotope**: defined with `G4Isotope` (A=3, Z=2), not natural helium.
   Geant4 HP physics includes the ³He(n,p)T thermal capture cross section.

2. **Pair kinematics**: ⁴He\* is produced at rest (slow neutron capture). The
   X17 / virtual photon is emitted **isotropically** (no preferred direction),
   then decays to e⁺e⁻ in its rest frame (also isotropic) before being boosted
   to the lab. The IPC invariant mass Mee is sampled from dN/dMee ∝ 1/Mee
   (log-uniform, 2mₑ → transition energy).

3. **Thread safety**: each worker thread fills its own `EventData` vector and
   writes its own ROOT file. No locks needed. Analysis scripts read the
   individual files directly — no merging step is required.

4. **LS optical photons**: LAB is defined for dE/dx transport only. Scintillation
   photon propagation requires adding optical material properties and registering
   `G4OpticalPhysics` — not currently enabled.

5. **Step size in He-3**: 1 mm default. Reduce in `SimConfig` if spatial track
   detail inside the target is needed.

6. **Geometry visualisation**: requires the Python venv at
   `~/PycharmProjects/nTof_x17/venv` (has pyvista + matplotlib).
   ```bash
   ~/PycharmProjects/nTof_x17/venv/bin/python scripts/plot_geometry.py
   ```
