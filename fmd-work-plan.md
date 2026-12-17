# FMD project — state, bugs, build plan

Written 17 Dec 2026. Bugs below were found by running the notebook code, not by reading it.

## 1. What exists already

| Component | State |
|---|---|
| KD-tree (build, `get_nn`, `get_knn`) | **Correct.** Verified against brute force: 1,700/1,700 queries returned the identical neighbour set. Written from scratch. |
| Farm generator (`farmland`) | Works. Distribution is an arbitrary sinusoidal construction (median 46 head, max 1,742, mean 80). Declare as assumption. |
| Directed spatial network (`networkx`) | Builds, but edge logic is broken — see B3, B5, B6. |
| Per-farm stochastic SID, Poisson-sampled | Works mechanically. Compartments are wrong for FMD — see B2. |
| Inter-farm coupling (`inter_sum`, `inter_s`) | Works. Neighbour infectives normalised by herd size. |
| Culling loop with detection counter | Runs. Policy is never actually exercised — see B1. |
| Custom heatmap density function | Works on non-degenerate input. Division-by-zero on empty columns. |
| 3D parameter-space scatter | Works, but is a dead end for the report. |

Real deliverables so far: a correct from-scratch spatial index, a working stochastic network simulator, and a policy harness. The gap is validity, not quantity of code.

## 2. Bugs, ranked

### Critical — these invalidate current results

**B1. Seeding never tests the network.**
`step == 0` rolls `phi` independently for every farm, every run.
- `phi = 0.002` → P(no infection anywhere) = 0.998^85 ≈ 0.84. 84% of runs are empty.
- `phi = 0.2` → P(no infection) ≈ 6e-9. All 85 farms seed simultaneously.

Neither case has anything spreading between farms, so no culling policy can show a benefit. Every policy conclusion drawn so far is an artefact of this.
Fix: one index case — pick a single farm, infect one animal, then let the network do the work.

**B2. `D` means two different things.**
Every infected animal dies, and culled animals land in the same counter. FMD adult mortality is 1–5%, not 100%. With culling as the intervention, "ring culling causes more deaths" is a tautology.
Fix: separate `D_disease` from `D_culled`, and add `R`. Then N = S + I + R + D_disease + D_culled.

**B3. Edge weight increases with distance.**
`u = log(a_num * dist / b_num)`, then `|arctan(u)|`. The absolute value makes the weight non-monotonic. Measured, for two equal herds:

| distance | 0 | 0.1 | 0.5 | 1 | 2 | 4 | 8 |
|---|---|---|---|---|---|---|---|
| weight | 0.91 | 0.74 | 0.39 | 0.00 | 0.39 | 0.60 | 0.71 |

Minimum at d = 1; distant farms score as high as adjacent ones. Measured Spearman correlation between distance and weight across 20 networks: **+0.42** — further apart means stronger coupling. Ring culling is meaningless on this network.
Fix: a monotonically decreasing kernel, e.g. w = exp(-d/d0) or w ∝ d^-2, with d0 as a swept parameter.

**B4. The 3D cube cell overwrites `beta`.**
Cell 50 assigns `beta = np.linspace(...)`. Any `culling()` call afterwards raises `ValueError: truth value of an array...`. Confirmed by running. The notebook only appears to work because of execution order — restart-and-run-all will not reproduce the figures.

### High — these break comparisons

**B5. Farms are their own neighbours.** ~39.6 self-loops per network, mean weight 0.908. `inter_sum` then feeds a farm's own infectives back as external pressure, double-counting within-farm transmission. Exclude self from the k-NN result.

**B6. Computed edge probability is never used.** `if rand <= dnar` compares two independent uniforms, so every candidate edge connects with probability 0.5 regardless of `p`. Should be `if rand <= p`.

**B7. No seed anywhere.** Nothing reproduces between sessions. Needs a seeded `np.random.default_rng` threaded through generation and dynamics.

**B8. `dead_time` is in timesteps, not hours.** `counter >= dead_time` counts dt-steps, so changing `dt` silently changes the policy. Store the delay in days and convert: `steps = int(delay_days / dt)`.

**B9. Detection is instantaneous.** A farm is flagged the moment `dI > 0`. Real policy clocks start at *reporting*. Add a detection delay as a single parameter — this is the surveillance axis of the report.

### Medium

**B10.** `neighbour_culling` is accepted but unimplemented. This is ring culling, i.e. the actual comparison.
**B11.** Culled farms append `D = N` every step, producing the vertical jumps in the figures. Plot culled animals as a separate series.
**B12.** `heatmap_data` divides by `col_n` without guarding zero, and assumes data starts at 0.

## 3. Functions to write

Target: one module, imported by a thin notebook. Each returns data; nothing plots internally.

```
build_network(n, k, kernel_scale, rng)      -> G          # B3, B5, B6, B7
seed_index_case(G, rng)                     -> farm_id    # B1
step_network(G, dt, params, rng)            -> None
apply_policy(G, policy, t, params)          -> None       # B8, B9, B10
run_epidemic(G0, policy, params, seed)      -> dict
sweep(param_grid, policies, n_runs)         -> DataFrame
```

`run_epidemic` returns the summary row, not curves:
`farms_lost, animals_culled, disease_deaths, duration_days, peak_prevalence, final_size`

Policies as a common interface so they're interchangeable in the sweep:
`policy_none`, `policy_ip_cull(delay)`, `policy_ring_cull(delay, radius)`

Validation functions, which become the report's validation section:
```
test_conservation()        # S+I+R+D+culled == N at every step
test_dt_invariance()       # halving dt leaves summary stats unchanged
test_kdtree_bruteforce()   # already passes — write it down
test_threshold()           # predicted outbreak threshold vs simulated P(outbreak)
```

## 4. Build order

1. `build_network` with the fixed kernel, no self-loops, seeded. Plot weight against distance and confirm it decreases.
2. `seed_index_case`. Confirm outbreak size is now bimodal — most runs fizzle, some take off. That bimodality is the signature of a working network epidemic.
3. Compartments: add `R`, split culled from disease deaths. Run `test_conservation`.
4. `run_epidemic` returning the summary row.
5. `policy_ip_cull`, then `policy_ring_cull`.
6. One sweep over between-farm transmissibility × detection delay, both policies.
7. Threshold validation figure.
8. Report.

## 5. Where this goes next

The transferable method is *stochastic simulation on a network, plus policy comparison under parameter uncertainty*. That is not specific to disease. Directions worth considering once this ships:

**Methods to pick up**
- Parameter fitting to observed data (approximate Bayesian computation is the usual entry point for simulators with no tractable likelihood)
- Global sensitivity analysis (Sobol indices) — which assumption actually drives the conclusion
- Survival analysis for delay distributions — response delays are rarely a fixed number
- Decision analysis / optimal control — choosing actions when objectives conflict, rather than ranking fixed policies

**Problem areas the same machinery fits**
- Detection and response timing in any monitored system — the "what is faster detection worth" question generalises well beyond outbreaks
- Cascading failure in infrastructure and supply networks
- Resource allocation under uncertainty where network structure, not the average, decides the outcome

**Reading that sharpens the policy framing**
- Tildesley et al. (2009), *The role of pre-emptive culling in the control of foot-and-mouth disease* — optimal strategy depends on transmissibility and kernel width; a direct check on your own sweep
- Probert et al., *Decision-making for foot-and-mouth disease control: objectives matter* — why the choice of outcome metric is itself a modelling decision
