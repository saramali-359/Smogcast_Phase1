# CC425 Parallel & Distributed Computing — SmogCast (Phase 1)

**Group Members:**
- Muhammad Hassan Nasim (F2023266200)
- Muhammad Saram Ali (F2023266535)

## Project Overview

SmogCast is a 48-hour 2D PM2.5 air-pollution dispersion simulator for a 120 km × 120 km grid representing Lahore. Phase 1 establishes the problem formulation, parallel decomposition design (OpenMP, MPI, CUDA), a verified single-threaded C++ serial baseline, and baseline performance characterization.

## Repository Structure

- `01_Problem_Analysis.pdf` — Problem formulation, stakeholder conflicts, R1–R7 acceptance criteria, trade-off space, and assumptions.
- `02_Decomposition_Design.pdf` — Dependency analysis, Foster's PCAM steps, halo exchange design, platform strategies (OpenMP/MPI/CUDA), and rejected alternatives.
- `03_Serial_Baseline/` — Synthetic dataset generator (`generate_smogcast_dataset.py`), serial C++ baseline (`serial.cpp`), `64×64` dataset, and sample outputs (`64×64` and `256×256`). *(Note: `SmogCast_Dataset_256/` and compiled `.exe` binaries are excluded via `.gitignore` due to GitHub file size limits and can be regenerated with Step 1.)*
- `04_Baseline_Performance.pdf` — Hardware/compiler specs, 5× repeated timing measurements, profiling, performance model (~71.3 M cell-updates/sec; 0.80% scaling error on `256×256`), and Amdahl's Law analysis.
- `diagrams/` — Editable source (`smogcast_halo_diagram.drawio`) and exported PNG (`smogcast_halo_diagram.png`) for the MPI 1D/2D halo exchange diagram.
- `Contribution_Log.pdf` — Individual task breakdown, Git commit summary, and academic integrity sign-off.

## Prerequisites & Test Environment

- **Python 3** (standard library only; no external packages required)
- **C++17 compatible compiler** (tested with GCC / `g++` 13.2.0 via MSYS2 on Windows)
- **Reference Hardware:** AMD Ryzen 5 PRO 3500U, 16 GB RAM

## How to Build and Run the Serial Baseline

### Step 1: Generate the Synthetic Input Dataset

Navigate to `03_Serial_Baseline` and run the instructor-provided script (`SEED = 42`):

```powershell
cd 03_Serial_Baseline
python generate_smogcast_dataset.py
```

*(The `64×64` dataset is already included in `03_Serial_Baseline/SmogCast_Dataset/`. Re-run the generator with the `256×256` grid setting to recreate `SmogCast_Dataset_256/`.)*

### Step 2: Compile `serial.cpp`

Compile with `-O3` optimization enabled:

```powershell
g++ -O3 -std=c++17 serial.cpp -o serial.exe
```

### Step 3: Run the Simulation

Execute the compiled binary against a dataset directory:

```powershell
.\serial.exe SmogCast_Dataset
```

Expected verification outputs for both `64×64` and `256×256` runs are saved in `03_Serial_Baseline/sample_output_64x64.txt` and `03_Serial_Baseline/sample_output_256x256.txt`.

## AI Assistance Disclosure

AI tools were used during Phase 1 strictly for concept clarification (stencil stability, halo exchange, Amdahl's Law), C++ debugging/compilation troubleshooting, and structuring/formatting report drafts. All code execution, benchmark measurements, diagram creation, and final verification were performed and reviewed by both group members.