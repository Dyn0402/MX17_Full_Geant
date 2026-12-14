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

## Detector description changed on 2026-12-14: what this folder still carries

- Every production made so far carries an older board and mesh. A rebuild picks up the production chamber (board 0.53 mm, 0.50 mm in the active area, and the Asada MS-400/19 mesh, 0.0071 g/cm²) from `../MX17_Geant/shared`. `mm_sim --cad-board` builds the old 1.70 mm board for comparison. The lxplus clones are not updated, so a job submitted from lxplus still builds an older chamber. Check `git log` of the clone there first.
- The chamber of each production, from the date in `CAMPAIGN_STATUS.md`, the submit scripts and the git log (the build of each job is not recorded in a sidecar):

| production | made | board | mesh |
|---|---|---|---|
| n_TOF campaign: `neutrons_*_2cm`, `neutrons_*_2cm_nose`, `pairs_thermal_trig_2cm[_nose]`, `gsrc_mechanism_nose`, `neutrons_convpair_2cm` and the libraries (`libs_nose`) | before 2026-08-06 (the nose set finished 07-23 and 07-24) | legacy: 554 µm with 104 µm of copper | 30 µm solid steel, 0.024 g/cm² |
| ILL cell (`submit_ill.py`), LNL L1 to L14 (`submit_lnl.py`), C2 singles and C3 reductions of `nTof_x17/ntof_calorimetry`, EAR2 beam libraries, calorimetry muons, NFS and Demokritos (`submit_nfs.py`, `submit_demokritos.py`) | 2026-10-01 to 2026-10-19 | CAD body, 1.70 mm | placeholder weave, 0.0067 g/cm² |
| LNL L15 to L20, R10 to R12z and TAU1 (branches `lnl_twoarm`, `lnl_cell`, `x17_tau`) | about 2026-11-19 to 2026-12-13 | CAD body, 1.70 mm | most likely the placeholder weave, 0.0067 g/cm²: the lxplus copy `x17_lnl/MX17_Geant` still had it on 2026-12-14 (module header dated 2026-10-08) |
| gamma-flash response and hall runs (branch `gamma-flash`) | 2026-12-03 to 2026-12-05 | CAD body, 1.70 mm | microscope sample, 0.0018 g/cm² |

- Estimates (`MX17_Geant/reports/board_2026-12-14/REPORT.md` and `mesh_2026-12-14/REPORT.md`): behind the production board an electron of 8 MeV scatters 7.6° against 11.3° (the legacy board scatters 10.7°). A 7 MeV electron leaves 210 keV in the board against 576 keV. The fraction of 2 MeV electrons that reach the wall goes from 0.13 to 0.33. The gas deposit changes by +0.5 % and the returning-track fraction from 0.44 % to 0.56 %, both from the mesh. Rates above about 4 MeV change little. The soft legs of 1.5 to 2 MeV change most.
- Still to do: nothing is rerun. A sample made with the old binary must not be merged with one made with the new binary. Say which board a result used, and rebuild before any new production.
- Not affected: the neutron physics, the capsule, the gun and the generators, and the gas-only quantities (to the limits above).
- Ledger: `/home/dylan/PycharmProjects/nTof_x17/docs/detector_spec/CHANGES_2026-12-14.md`.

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

The module comes from `../MX17_Geant/shared/MX17ModuleGeometry.hh`
(`AsBuiltSpec`), so this table follows that header. The generated table in
`../MX17_Geant/README.md` ("The layer stack") is the reference. Window bulge
and the M1 front-end cards are switched off here. Since 2026-12-14 the
readout board is the production stack-up (0.53 mm); before that it was the
CAD's 1.70 mm body.

| Layer                  | Material         | Thickness | G4 volume name        |
|------------------------|------------------|-----------|-----------------------|
| Gas window             | Mylar (PET)      | 60 µm     | `GasWindow_Mylar`     |
| Gas window coat        | Aluminium        | 0.1 µm    | `GasWindow_Al`        |
| Window to cathode gas  | chamber gas      | 5 mm      | `WindowGapGas`        |
| Drift cathode          | Kapton           | 50 µm     | `DriftCathode_Kapton` |
| Drift cathode Cu       | Copper           | 9 µm      | `DriftCathode_Cu`     |
| **Drift gas** ★        | **active gas**   | **29.991 mm** | **`DriftGas`**    |
| Micromesh              | Stainless steel, woven (Asada MS-400/19, calendered), effective-density slab | 23 µm | `Micromesh` |
| **Amp gas** ★          | **active gas**   | **150 µm**| **`AmpGas`**          |
| Resistive strips (ESL) | C/acrylic paste, 515 strips of 550 µm on 0.8 mm | 10 µm | `ResistLayer`, `ESLStrip` |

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

### PCB stack (readout board, production stack-up of 2026-12-14)

Layer thicknesses are from the CERN MPT workshop production sheet
(B. Mehl, 2026-12-14). The board is 0.53 mm thick, and 0.50 mm inside the
active area. Until 2026-12-14 the simulation used the mechanical CAD's 1.70 mm
body (50 µm kapton, 5 x 26 µm Cu, 5 x 269.8 µm FR4). `MX17::UseCadBoard170` in the
shared header restores that board. This simulation has no switch for it.
Copper is density-scaled by the measured coverage of each layer.

| Layer                          | Material              | Thickness | G4 volume name  |
|--------------------------------|-----------------------|-----------|-----------------|
| Polyimide (UBE Upisel)         | Kapton                | 25 µm     | `PCB_Kapton`    |
| Prepreg EM-528 (L3 Cu outside the active area) | Epoxy-glass / Cu | 28 µm | `PCB_Cu_1` |
| L4 pads                        | Copper                | 30 µm     | `PCB_Cu_2`      |
| Prepreg EM-370                 | Epoxy-glass, 1.85 g/cm³ | 100 µm  | `PCB_FR4_2`     |
| L5 Y strips                    | Copper                | 17 µm     | `PCB_Cu_3`      |
| Core EM-370                    | Epoxy-glass           | 100 µm    | `PCB_FR4_3`     |
| L6 X strips                    | Copper                | 17 µm     | `PCB_Cu_4`      |
| Prepreg EM-370                 | Epoxy-glass           | 100 µm    | `PCB_FR4_4`     |
| L7 via lands                   | Copper                | 30 µm     | `PCB_Cu_5`      |
| Prepreg EM-528                 | Epoxy-glass           | 28 µm     | `PCB_FR4_5`     |
| Polyimide (UBE Upisel), back   | Kapton                | 25 µm     | `PCB_Kapton`    |
| Rohacell 51                    | PMI foam, 0.052 g/cm³ | 5 mm      | `PCB_Rohacell`  |
| Backing mylar                  | Mylar (PET)           | 25 µm     | `PCB_BackMylar` |
| Al foil                        | Aluminium             | 0.1 µm    | `PCB_AlFoil`    |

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
