# ProfileControl verification scripts

This directory holds the three standalone branch verifiers added on 2027-01-01 and a stage-bounded exact Krawczyk replay driver.

## Standalone checks

Run from this directory (Python dependencies are listed in the archived source bundle's `requirements.txt`):

```bash
python verify_profilecontrol_low_regime.py
python verify_profilecontrol_intermediate_branch.py
python verify_profilecontrol_high_regimes.py
```

## Krawczyk replay

`replay_stages_individually.py` imports `replay_certificates.py`, which imports `certify_reduced.py` and reads `cert_I1.json`, `cert_I2.json`, `cert_II.json`, and `cert_III.json` from its own directory. Those original source files and certificate payloads are preserved in the Library archive `profile_x5f_control_x5f_code.zip`; they are not duplicated in this GitHub folder yet.

After extracting the source archive into this directory, run each stage separately:

```bash
python replay_stages_individually.py I1
python replay_stages_individually.py I2
python replay_stages_individually.py II
python replay_stages_individually.py III
```

Recorded exact replay: I1 210/210, I2 210/210, II 171/171, III 22/22 (613 total). The combined orchestration timed out; use one stage per process.

## Important scope

The archived source zip has SHA-256 `c18f74ec98d319e6e2d1445d186aedeacf476951b9a72203de882ed9be59ee6f`. It is distinct from the smaller certificate zip in the repository root. This directory does not claim that the larger archive has been mirrored into GitHub.

The Lean file remains a conditional skeleton: `Certificate.identity` is still a structure field and the file has not been compiled with a pinned Lean/Mathlib toolchain. These scripts do not discharge that Lean obligation or establish a single global primal-dual certificate.
