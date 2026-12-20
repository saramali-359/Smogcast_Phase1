# CC425 Parallel & Distributed Computing — SmogCast (Phase 1)

**Group Members:**
- Muhammad Hassan Nasim (F2023266200)
- Muhammad Saram Ali (F2023266535)

## Project Overview
SmogCast is a 48-hour 2D PM2.5 air-pollution dispersion simulator for a 120 km × 120 km grid representing Lahore. Phase 1 establishes the problem analysis, parallel decomposition design (OpenMP, MPI, CUDA), a verified single-threaded C++ serial baseline, and baseline performance characterization.

## Repository Structure
- `01_Problem_Analysis.pdf` — Problem formulation, stakeholder conflicts, acceptance criteria, and assumptions.
- `02_Decomposition_Design.pdf` — Dependency analysis, Foster's 4 steps, halo diagram, platform strategies, and rejected alternative.
- `03_Serial_Baseline/` — Synthetic dataset generator, serial C++ baseline (`serial.cpp`), `64×64` dataset, and sample outputs.
- `04_Baseline_Performance.pdf` — Hardware/compiler specs, repeated timing measurements, profiling, performance model, and Amdahl's Law analysis.
- `Contribution_Log.pdf` — Individual task breakdown for both group members.

## Prerequisites
- Python 3 (standard library only; no external packages required)
- C++17 compatible compiler (tested with `g++ 13.2.0`, MSYS2 on Windows)

## Step 1: Generate the Synthetic Input Dataset
Navigate to `03_Serial_Baseline` and run the instructor-provided Python script:

```bash
cd 03_Serial_Baseline
python generate_smogcast_dataset.py
