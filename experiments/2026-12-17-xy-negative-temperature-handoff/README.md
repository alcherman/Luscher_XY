# The constrained XY model at negative temperature — handoff

State of the work on 17 December 2026. This folder holds the results, graphs, simulation code and raw data. The draft Letter and the raw transcripts of the reviewing agents (which quote the draft) are kept out of this public repository.

This folder is self-contained and separate from the `supervillain` package: the scripts here are a plain NumPy/Numba Metropolis code written for this study, not the samplers of this repository. They were run with Python 3.11, NumPy 1.26 and Numba 0.61, and have not been tested in this repository's `.venv`.

**Read this first:** everything here was produced by AI agents (Claude, with OpenAI Codex agents as adversarial reviewers) working with Amey. No human has checked the derivations or the code line by line. Each result below says how it was obtained and how far it can be trusted.

## The question

The model is the one in our Letter on β ≥ 0: planar spins with angle φ on a hypercubic lattice in D dimensions,

- energy H = Σ over bonds of [1 − cos(φ_i − φ_j)],
- hard rule |φ_i − φ_j| < ε on every bond,
- weight e^(−βH).

The Letter covers β ≥ 0. Here β < 0. The energy per bond is bounded, so every negative β makes sense. At β < 0 the weight favours the largest allowed angle on each bond, so energy now works against the entropic preference for alignment.

Aleksey's exploratory simulations showed the transition line ε_c(β) coming down to ε = π/2 at negative β. The questions were: does it reach π/2 at finite β or only at β = −∞, does that depend on D, and what lies beyond the line.

## The answer in one picture

| | |
|---|---|
| ![D ≥ 3](graphs/cartoon_phase_diagram_D3plus.png) | ![D = 2](graphs/cartoon_phase_diagram_D2.png) |

These two are cartoons, not to scale. The measured D = 3 diagram they are drawn from is `graphs/full_phase_diagram_D3.png`.

### Three operators

All three are built from the spins and carry no vortex charge.

| Name | Definition | Charge under spin rotation | Momentum |
|---|---|---|---|
| M | Σ e^(iφ_x) | 1 | 0 |
| M_s | Σ (−1)^x e^(iφ_x) | 1 | π |
| N | Σ (−1)^x e^(2iφ_x) | 2 | π |

Here (−1)^x is +1 on one sublattice and −1 on the other. `graphs/operators_cartoon.png` shows what each one looks like on the lattice in each phase.

### Phases in D ≥ 3

| Phase | What has an expectation value | What is broken | Colour in the cartoon |
|---|---|---|---|
| Ordered, spins aligned | M | spin rotation | pink |
| Disordered | nothing | nothing | grey |
| Néel antiferromagnet | M_s only | rotation and translation by one site, with the combination (translation × rotation by π) kept | blue |
| One sublattice frozen | M and M_s | rotation and translation by one site, nothing kept | purple |
| Axes ordered, arrows random | N only | rotation down to Z₂, and translation, with (translation × rotation by π/2) kept | green |

In words:

- **One sublattice frozen.** One sublattice points along a fixed direction; the spins on the other sit at +ε or −ε from it at random. At β = −∞ this is the flat phase of an integer height model, φ = ε·h with neighbouring heights differing by ±1.
- **Axes ordered, arrows random.** Each spin lies along a fixed axis, perpendicular on the two sublattices, but which way it points along the axis is random. So e^(iφ) averages to zero and e^(2iφ) does not.

## Results and how far to trust each

### 1. Exact statements

- For ε ≤ π/2 there are no vortices at any β.
- As β → −∞ at fixed ε < π and fixed lattice, the model becomes integer heights with unit steps, φ_i = ε·h_i, with an explicit non-uniform weight (note, section 2).
- At ε = π, rotating every spin of one sublattice by π maps β → −β and M ↔ M_s. So the unconstrained model at β < 0 is the ordinary XY antiferromagnet, with the Néel transition at −β_c. For ε < π this map is not a symmetry: it turns the allowed window into an excluded one.

### 2. The line where the magnetization is lost (numerical)

Values of ε_c/π. Half-width of the bracket in parentheses, in units of the last digit.

| β | D = 2 | D = 3 | D = 4 | D = 5 | D = 6 |
|---|---|---|---|---|---|
| 0.2 | 0.606(29) | 0.871(4) | 0.944(4) | 0.987(4) | — |
| 0.1 | — | 0.840(4) | 0.903(4) | 0.933(4) | 0.955(4) |
| 0 | 0.552(6) | 0.804(4) | 0.861(4) | 0.896(4) | 0.914(4) |
| −0.1 | 0.540(6) | 0.772(4) | 0.767(11) | 0.752(12) | 0.752(12) |
| −0.2 | 0.539(5) | 0.716(4) | 0.692(9) | 0.653(8) | 0.643(6) |
| −0.3 | 0.521(6) | 0.665(12) | 0.627(6) | 0.605(5) | 0.599(4) |
| −0.5 | 0.505(5) | 0.597(5) | 0.568(5) | 0.559(5) | 0.549(5) |
| −0.75 | 0.5 | 0.558(3) | 0.546(3) | 0.539(3) | 0.533(3) |
| −1 | 0.5 | 0.544(2) | 0.534(2) | 0.529(2) | 0.525(2) |
| −2 | 0.5 | 0.5195(12) | 0.5171(12) | 0.5147(12) | 0.5123(12) |
| −4 | 0.5 | 0.5097(6) | 0.5086(6) | 0.5086(6) | — |
| −8 | — | 0.5049(3) | 0.5043(3) | — | — |

Graphs: `graphs/line_D2.png` … `line_D6.png`. Full table: `sim/overnight/final_lines.json`.

- Box sizes are small: L ≤ 64 in D = 2, ≤ 24 in D = 3, ≤ 12 in D = 4, ≤ 8 in D = 5, ≤ 6 in D = 6. There is no finite-size extrapolation, and the brackets are scan spacings, not statistical errors.
- The β = 0 column for D ≥ 3 agrees with the Letter (0.80, 0.86, 0.89). In D = 2 these small boxes give 0.552 against the Letter's 0.565; trust the Letter there.
- **D ≥ 3, β < 0: the transition is first order**, with hysteresis. A run started aligned stays aligned well past the transition. The values above for β < 0 in D = 4, 5, 6 and β ≤ −0.5 in D = 3 therefore come from runs started half aligned, half axes-ordered (`sim/mixed.py`), which settle into whichever phase wins. At β = −0.1 in D = 3 the transition is continuous and leads straight to the disordered phase.
- Missing entries: the aligned phase won at every ε scanned, so the scan window was too narrow.

### 3. D ≥ 3: the line reaches π/2 only at β = −∞ (numerical, with a large-D argument)

For large |β| the line follows ε_c − π/2 ≈ s₁/|β|. The product |β|(ε_c − π/2), read directly off the table above for β ≤ −2:

| D | 3 | 4 | 5 | 6 |
|---|---|---|---|---|
| s₁ | 0.123 | 0.108 | 0.093 | 0.078 |
| 2D·s₁ | 0.74 | 0.86 | 0.93 | 0.93 |

- The product is constant from β = −2 to −8 in D = 3 and 4 (0.1225 and 0.1075 at each β). The scan spacing gives ±0.008 on s₁.
- D = 5 rests on β = −1 and −2 (the β = −4 point gives 0.108 and is an outlier); D = 6 on β = −1 and −2.
- Large D predicts 2D·s₁ → 1, from a first-order crossing at 2D|β|(ε − π/2) = 1 (note, section 5).
- `graphs/approach_to_half_pi.png` prints slopes from a straight-line fit through the origin over all β ≤ −0.5. In D = 3 that fit gives 0.145, which is too high: it is pulled up by β = −0.5 and −0.75, where the 1/|β| law does not yet hold. Use the table here.

**Comparison with Cherman's D = 3 data** (`../2026-10-17-xy-3d-negative-kappa` in this repository; his κ is our β, by `docs/xy.md`): his brackets at ε/π = 0.52, 0.51, 0.505 are κ in [−2.1, −2.0], [−4.4, −4.0], [−8.8, −8.0], with locators −2.04, −4.18, −8.39. That is |κ|(ε − π/2) = 0.128 to 0.132, against 0.123 ± 0.008 here. The two agree within the brackets. His runs use boxes of 6 to 12, four starting states, and locate the loss of the magnetization through its Binder ratio.

### 4. D = 2: the line reaches π/2 at a finite β* ≈ −0.5 to −0.6 (numerical plus a standard argument)

The exponent η at ε = π/2, from boxes L = 32 and 64:

| β | 0 | −0.25 | −0.5 | −0.75 | −1 | −1.5 | −2 | −3 | −4 |
|---|---|---|---|---|---|---|---|---|---|
| η | 0.213 | 0.224 | 0.254 | 0.262 | 0.292 | 0.417 | 0.511 | 0.596 | 0.666 |

η crosses 1/4 near β = −0.5. If the usual rule holds (vortices destroy power-law order once η > 1/4), then for β < β* the boundary is the vertical line ε = π/2. At β = −∞ and ε = π/2 the model is square ice with η = 3/4, checked with a transfer matrix (note, section 6).

Two reviewers pointed out that at large |β| there are two fluctuating fields and the "η > 1/4" rule may not apply as is. **What the D = 2 model does to the right of π/2 below β* is not settled.** It is marked "?" in the cartoon.

### 5. The phases beyond the line in D = 3 (numerical, L = 8 to 24)

The measured diagram is `graphs/full_phase_diagram_D3.png`. Each region was checked by asking whether M², M_s², N² stay fixed or fall like 1/volume as the box grows:

| Check | Result |
|---|---|
| Green: is N a real order? | At β = −1, ε = 0.55π: N² = 0.954, 0.953, 0.952, 0.951 for L = 8, 12, 16, 24. M² falls from 0.0067 to 0.0003. Same from two different starting states. |
| Grey pocket: is it really disordered? | M², M_s², N² all fall by about 8 between L = 8 and 16. |
| Left purple against pink | At ε = 0.45π, M_s² ≈ 0 for β ≥ −0.75 and 0.03–0.09, independent of L, for β ≤ −1. Onset near \|β\|ε² ≈ 1.5–1.8. |
| Right purple against Néel | At β = −1, M² is finite for ε ≤ 0.925π and zero for ε ≥ 0.95π. At β = −2 the boundary is at 0.95–0.975π. |
| ε = π mirror | M_s² at −β equals M² at +β within noise for \|β\| = 0.3, 0.4, 0.5. Transition between 0.4 and 0.5; the known value is 0.454. |

Where three phases meet in D = 3 (grid spacing 0.025π in ε):

- aligned / axes / disordered near (0.78π, −0.1),
- axes / frozen / disordered near (0.83π, −0.55),
- aligned / frozen / axes near (0.57π, −0.65).

`graphs/full_phase_diagram_D4.png` is the same plot for D = 4 from data already on disk (L = 6, 10). It shows the same layout but **has not been checked** the way D = 3 was. In both measured diagrams the purple shading merges "one sublattice frozen" and Néel; the cartoons separate them.

## What is not established

1. **Large boxes.** Everything is L ≤ 24 in D = 3 and smaller above. Some runs at large L and β ≤ −2 did not equilibrate. The Néel/frozen boundary rests on L = 8 and 16 only.
2. **Order of the dashed boundaries** in the cartoon (continuous or first order) is not determined.
3. **Orders at other wavevectors** were not looked for. Only momentum 0 and π were measured.
4. **D = 2 to the right of π/2 at negative β** (item 4 above).
5. **Proofs.** That ε ≤ π/2 is ordered at every β < 0 in D ≥ 3, and that the heights are flat with the true weight, rest on heuristics and these simulations.
6. **Literature.** References in the note and the analogies below were recalled by the agents and not looked up: nematic phases in XY models with a cos 2θ coupling (for "axes ordered"), and three-state antiferromagnetic Potts and height models in D ≥ 3 (for "one sublattice frozen").
7. **Cherman's data** has been compared only for the three D = 3 points in result 3, read from his report. His D = 2, 4, 5 data and his raw histories have not been looked at. A run that watches only M sees the black line as "order lost".
8. **The update** is single-spin Metropolis plus a reflection move. No cluster algorithm.

## What supersedes what

`note/note.pdf` (12 pages) was written first, from boxes with L ≤ 10. Its derivations (β = −∞ limit, large D, two dimensions) stand. Its numbers and phase list are older than this README:

| In the note | Now |
|---|---|
| Phases F, S, N, P | F = aligned, S = one sublattice frozen, N = axes ordered, P = disordered. |
| S continues smoothly into the Néel state at ε = π | Néel is a separate phase, in a sliver next to ε = π. |
| s₁ ≈ 0.12 in D = 3 | Confirmed (0.123); values for D = 4, 5, 6 added. |
| Nature of the F–N transition left open | First order for β ≤ −0.2 in D = 3 and for every β < 0 scanned in D = 4, 5, 6. |
| "Is N a phase in large boxes?" listed as the first open question | Holds up to L = 24. |

`graphs/earlier-maps/` are the first heat maps and are kept only for the record.

## Folder layout

| Path | Contents |
|---|---|
| `README.md` | this file |
| `brief.md` | the brief given to the reviewing agents (it refers to `letter.tex`, the draft Letter, which is not in this public repository) |
| `note/` | the 12-page note, LaTeX and PDF |
| `notes/round1-synthesis.md` | where the agents agreed and disagreed after the first round |
| `graphs/` | all figures, and the two scripts that draw the cartoons |
| `sim/` | simulation and analysis code |
| `sim/overnight/` | raw data from the larger runs |

## Running it on your machine

Requirements: Python 3.11 with the packages in `requirements.txt`.

```bash
pip install -r requirements.txt
```

All scripts are run from inside `sim/` (the cartoon scripts from inside `graphs/`), because they use relative paths.

**Redraw every graph from the stored data** (a minute in total, no simulation):

```bash
cd sim && python3 ana2.py && python3 ana3.py && python3 plot3.py && python3 plot4.py 3 && python3 plot4.py 4
```

```bash
cd graphs && python3 cartoon.py && python3 operators_cartoon.py
```

This was re-run on a clean copy on 17 December 2026 and reproduced the three `*lines.json` files exactly.

**Simulation scripts:**

| Script | What it does | Output | Cost |
|---|---|---|---|
| `scan.py D L sweeps` | Metropolis kernel and lattice builder, used by all others; coarse scan of the plane | `scan_D*.json` | minutes |
| `line.py D L sweeps` | quick scan for the line, aligned start | `line_D*.json` | minutes |
| `overnight.py [workers]` | larger boxes: line, regions, D = 2 exponent. Resumable, skips finished jobs. `--test` runs a 24-job sample | `overnight/results.jsonl` | 82 core-hours |
| `mixed.py [workers]` | half aligned, half axes-ordered start, for first-order transitions | `overnight/mixed.jsonl` | not timed; well under the overnight run |
| `grid.py D [workers]` | whole plane from three starting states | `overnight/grid_D*.jsonl` | not timed; well under the overnight run |
| `check3d.py` | early independent D = 3 check | prints | minutes |

**Warning:** `mixed.py` and `grid.py` overwrite their output file when started. If that happens by accident, `git checkout -- sim/overnight/` brings the data back.

Analysis: `ana.py` loads `results.jsonl` (`python3 ana.py D` prints tables), `ana2.py` and `ana3.py` extract the line, `plot3.py` and `plot4.py` draw the graphs.

### Data format

One JSON object per line. ε is always stored as ε/π.

- `results.jsonl` (5,366 runs): `kind` (`line`, `region` or `eta`), `D`, `L`, `eps`, `beta`, `seed` (1 = aligned start, 2 = axes-ordered start when ε > π/2), `sweeps`, `acc` (acceptance), `secs`, and the averages below.
- `grid_D3.jsonl`, `grid_D4.jsonl` (3,060 runs each): `start` is `A` (aligned), `F` (one sublattice frozen) or `N` (axes ordered).
- `mixed.jsonl` (462 runs).

| Field | Meaning |
|---|---|
| `m2`, `m4` | ⟨\|M\|²⟩, ⟨\|M\|⁴⟩, with M normalised per site |
| `ms2`, `ms4` | the same for M_s |
| `q2`, `q4` | the same for N |
| `absA`, `A2` | ⟨\|A\|⟩, ⟨A²⟩, where A is the difference of \|magnetization\|² between the two sublattices |

## Suggested next steps

1. Compare with the rest of Cherman's data, including his measurements of the higher harmonics in the region beyond the line.
2. D = 3 at larger L with a better update, first on the Néel/frozen boundary and the three meeting points.
3. Check D = 4 the way D = 3 was checked.
4. Settle D = 2 to the right of π/2: measure the stiffness and M, M_s, N correlations for β < β*.
5. Look up the literature in item 6 above before quoting it.
6. The first 1/D correction to s₁.
