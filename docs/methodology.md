# Methodology

This page describes the equations implemented, so that every result can be audited. Section numbers of the standards are not quoted; consult your licensed copy for the normative text.

## 1. Liquid volume correction (2004 procedure)

Inputs: base density ρ₆₀ (kg/m³ at 60 °F), temperature *T* (°F, ITS-90), gauge pressure *P* (psig), commodity group.

1. **Temperature scale.** *T* is converted to IPTS-68 with an eighth-order polynomial in τ = *t*/630 (*t* in °C). 60 °F on ITS-90 equals 60.0068749 °F on IPTS-68.
2. **Commodity constants** K₀, K₁, K₂ are taken from the commodity group. For refined products the group is selected from ρ₆₀ (gasoline, transition zone, jet, fuel oil). For *special applications* the user supplies α₆₀ (K₀ = K₁ = 0, K₂ = α₆₀).
3. **Base density shift** from the ITS-90 to the IPTS-68 basis gives ρ\*.
4. **Thermal expansion coefficient** α₆₀ = (K₀/ρ\* + K₁)/ρ\* + K₂.
5. **CTL** = exp[−α₆₀ ΔT (1 + 0.8 α₆₀ (ΔT + δ₆₀))], with ΔT = T₆₈ − 60.0068749 and δ₆₀ = 0.01374979547.
6. **Scaled compressibility** Fp = exp[−1.9947 + 0.00013427 T₆₈ + (793920 + 2326 T₆₈)/ρ\*²] (units of 10⁻⁵ psi⁻¹).
7. **CPL** = 1 / [1 − 10⁻⁵ Fp (P − Pₑ)], where Pₑ is the equilibrium vapour pressure (0 for most crudes).
8. **15 °C base:** CTL₁₅(T) = CTL₆₀(T) / CTL₆₀(15 °C), with ρ₆₀ obtained from ρ₁₅ iteratively.
9. **Base density from observed density:** fixed-point iteration of ρ₆₀ = ρ_obs / (CTL·CPL) on unrounded factors, re-selecting refined groups at every step.

Validity limits enforced: −58 °F ≤ T ≤ 302 °F; 0 ≤ P ≤ 1500 psig; density limits per group; 230×10⁻⁶ ≤ α₆₀ ≤ 930×10⁻⁶ °F⁻¹ for special applications.

## 2. Dynamic measurement ticket

IV = closing − opening; CCF = CTL · CPL · MF; GSV = IV · CCF; CSW = 1 − %S&W/100; NSV = GSV · CSW.

## 3. Meter proving

Per run: CTSp = 1 + (Tp − Tb)·Gc (pipe prover) or [1 + (Tp − Tb)·Ga]·[1 + (Td − Tb)·Gl] (small-volume prover with detector rod); CPSp = 1 + P·ID/(E·WT); GSVp = BPV · CTSp · CPSp · CTLp · CPLp; ISVm = N/KF · CTLm · CPLm; MF = GSVp / ISVm.

* **Average data method:** pulses, temperatures and pressures are averaged over the runs before a single MF is computed. Repeatability = (max − min)/min of pulses.
* **Average meter factor method:** one intermediate MF per run, then the average. Repeatability is evaluated on unrounded intermediate MFs.
* Composite K-factor = KF / MF.

Default material constants and repeatability limits are typical published values and must be replaced by certificate values and the limits of your edition.

## 4. Rounding

All discrimination levels live in `RoundingProfile`. Rounding is half away from zero (decimal arithmetic), not banker's rounding. `chain_rounding=True` builds combined factors from already-rounded factors.

## 5. Uncertainty

**GUM (JCGM 100).** Sensitivity coefficients cᵢ = ∂f/∂xᵢ by central differences with step 10⁻³·u(xᵢ). u_c² = cᵀ V c, where V holds the variances and the user-defined correlations. Effective degrees of freedom by Welch–Satterthwaite; coverage factor k from Student's t (normal when v_eff is infinite). Percent contributions are shares of the uncorrelated variance; the correlation term is reported separately.

**Monte Carlo (JCGM 101).** Inputs are sampled as normal, rectangular, triangular, U-shaped (arcsine) or scaled-and-shifted t (Type A with finite dof). Correlated inputs (normal only) use a Cholesky factor of the correlation matrix. The adaptive procedure adds batches of ≥10⁴ trials until the mean, standard uncertainty and both interval end-points are stable to half of the numerical tolerance δ (half a unit of the second significant digit of u). The probabilistically symmetric and the shortest coverage intervals are both reported.

**Validation.** The GUM interval is accepted when both end-points are within δ of the Monte Carlo end-points. When it fails, the Monte Carlo interval should be reported. Two common reasons: a dominant rectangular input (the output is flatter than a Gaussian) and Type A inputs with few degrees of freedom (the Monte Carlo t distribution has a larger variance than s²/n).

**Templates** evaluate the same unrounded, vectorised CTL/CPL kernel used for tickets, so sensitivities to temperature, pressure and density come from the real equations. Commodity groups are frozen at the nominal density so that samples never switch groups.
