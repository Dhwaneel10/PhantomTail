# Phantom Tail — Aero-Servo-Structural Simulation Suite

Open-source aerodynamic, flight-control, and structural load dataset supporting the technical preprint:
**"Phantom Tail: Preliminary Coupled Aero-Servo-Structural Design of a Prandtl Bell Spanload and FishBAC Morphing Tailless UAV"**

## Contents
- `phantom_tail_vlm_day2.m` — Trimmed 3D VLM (MH 60 reflex airfoil, 6-knot cubic-spline FishBAC camber, Glauert Fourier Trefftz wake, VLM-derived roll-cancelled yaw morphing `Cn_dy`, and `+3.5g` split-strip 3-zone load export).
- `phantom_tail_vlm_day3.m` — Automated builder and runner for PI tailless lateral FBW (`PhantomTail_FBW_Lat.slx`) and coupled 2-DOF short-period bidirectional gust load alleviation (`PhantomTail_GLA.slx`).
- `PhantomTail_FBW_Lat.slx` & `PhantomTail_GLA.slx` — Executable Simulink models.
- `phantom_tail_aero.mat` & `phantom_tail_loads_3p5g.csv` — Exported aerodynamic derivatives and `+3.5g` half-wing load distributions.

## Reproducing Results
Tested in MATLAB/Simulink R2026b (no external toolboxes required):

    run('phantom_tail_vlm_day2.m');
    run('phantom_tail_vlm_day3.m');

## License
MIT License — Dhwaneel Sahil Pandya (ORCID: 0009-0007-9900-5774).
