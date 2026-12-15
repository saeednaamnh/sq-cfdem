# T — torque magnitude on a fixed spheroid in shear

**Purpose.** The Jeffery period (V3) depends only on the ratio Yᴴ/Yᶜ, so it cannot detect an
error common to all torques. This test checks the magnitudes.

**Case.** Built from `../V3_jeffery_orbit/caseV3` by `run_torque.sh`: the spheroid is held fixed
(no integrator) at the centre of simple shear, where the fluid velocity is zero, so there is no
drag and no self-disturbance. 5 × 5 × 5 mesh (centre = cell centre), fluid gravity off.
With shear rate γ̇ and the axis along

| axis | exact torque T_y | tests |
|---|---|---|
| y (vorticity) | 8πμc³ Xᶜ γ̇/2 | Xᶜ |
| z (gradient) | 8πμc³ (Yᶜ + Yᴴ) γ̇/2 | Yᶜ + Yᴴ |
| x (flow) | 8πμc³ (Yᶜ − Yᴴ) γ̇/2 | Yᶜ − Yᴴ |

The torque is read from the coupling property `hdtorque`.

    bash run_torque.sh ../V3_jeffery_orbit/caseV3 torque
    python3 analyze_torque.py torque          # reads γ̇, μ, ρ from each case; torque/torque_summary.json

**Reference.** Exact resistance functions of a prolate spheroid (Kim & Karrila 1991), computed
independently in `analyze_torque.py`.

**Results (REM 2026)**, λ = 2 and 3:

| | λ = 2 | λ = 3 |
|---|---|---|
| Xᶜ | +0.01 % | +0.01 % |
| Yᶜ + Yᴴ | +0.2 % | +0.3 % |
| Yᶜ − Yᴴ | −0.9 % | −2.3 % |

Yᶜ − Yᴴ is a small difference of larger numbers and hence the most sensitive combination.
λ = 5 was not completed: its particle could not be inserted into the small test cell.

**History.** This test exposed the torque prefactor error (a²c instead of c³, every torque too
small by λ²), fixed in e700ebd. The Jeffery test had passed because the factor cancels in Yᴴ/Yᶜ.

**Note.** A spin-down test is not possible in this LIGGGHTS build: angular velocity and angular
momentum cannot be set on superquadric particles.
