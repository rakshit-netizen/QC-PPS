**QC-PPS (Water-Wave-Hydrodynamics-Inspired, Quasicrystal-Based Photonic Programmable Surface)** is a capstone project on low-loss photon detection. It takes the 12-fold quasicrystal pattern seen in two-frequency Faraday water waves and turns it into a photonic structure in silicon.

The pattern is simulated in MATLAB, mapped to a refractive-index profile, and converted into air holes in a 220 nm silicon slab, with smaller or missing holes at the center to form a defect cavity. The goal is to trap light there and couple it to a superconducting nanowire single-photon detector (SNSPD).

**Progress so far**

- The GDSII mask layout has 3,433 holes in a 20 × 20 µm window.
- It passed a KLayout design rule check against assumed limits of 60 nm walls and 70 nm holes.
- A first FDTD test on an 8 × 8 µm central region, with the slab suspended in air, showed several resonances, including peaks near 1.55 and 1.64 µm.

**Still to do**

- Confirm whether the 1.55 µm resonance is a mode localized at the defect (the latest run stopped with an engine error).
- Measure Q factors and sweep the defect size.
- Add an input waveguide or coupler, and get the real cleanroom design limits.
