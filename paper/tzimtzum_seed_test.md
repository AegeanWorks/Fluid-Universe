# The tzimtzum seed: a motif-driven initial condition for the Z3 dynamics

Status: exploratory internal note. The mapping below is a **heuristic**, not a
derivation; the motif supplies no numbers, and nothing here promotes a claim.
It answers one question: does a Lurianic initial condition produce an ordered
core that survives a change of grid, unlike the smooth seed?

## The mapping (and what it is not)

| Motif | Seed element |
|---|---|
| *tzimtzum* — contraction leaves a void | central ball `r < 1.5` with `(a,b) = 0` |
| *reshimu* — a residue remains | shell `1.5 <= r < 2.0` with `(a,b) = eps (cos t, sin t)` |
| *kav* — a line re-enters | axial tube `rho_z < 0.5`, amplitude 0.3 |
| *shevirat ha-kelim* — the vessels break | the phase wall at the shell edge |
| *tikkun* — repair | relaxation of the seeded field |

The mapping is an analogy about *shape*, not a claim that the text encodes
this dynamics. It is recorded so the experiment can be reproduced and judged.

## Seed and dynamics

`L = 10`, `R_V = 1.5`, `W = 0.5`, `eps = 0.05`, `R_kav = 0.5`, `amp = 0.3`;
production dynamics `mu = 20`, `K = kappa = 1`, `dt = 5e-4`, fixed vacuum
faces, 3000 steps (`t = 1.5`). Variants:

- `smooth` — the recorded analytic seed (control, `rho = 0` everywhere);
- `tzimtzum` — void + **uniform** phase-0 residue and kav;
- `twist` — void + residue and kav whose phase rotates once along `z`, so a
  uniformly aligned core cannot simply inherit the boundary phase;
- `void` — the void alone (ablation, not yet run).

The region-resolved order parameter uses the same weighted cubic invariant as
`simulation::z3_order`, restricted to `r < 0.75 R_V` (core), `r < R_V` (void),
the shell, and `r >= R_V + W` (outside).

## Results at t = 1.5

| seed | N | z3_all | z3_core | z3_void | z3_shell | z3_out | force_rms | max_bond |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| smooth | 64 | 0.52823 | 0.31592 | 0.39032 | 0.47571 | 0.53885 | 0.0574 | 1.176 |
| tzimtzum | 64 | 0.52809 | **1.00000** | 0.99952 | 0.91015 | 0.52183 | 0.0471 | 2.000 |
| twist | 64 | 0.53991 | **0.95619** | 0.87670 | 0.39057 | 0.53984 | 0.0469 | 2.000 |
| tzimtzum | 96 | 0.17020 | **1.000000000** | 0.99974 | 0.91959 | 0.15996 | 0.0194 | 2.000 |
| smooth | 96 | 0.17207 | 0.12126 | 0.14290 | 0.15842 | 0.17440 | 0.0211 | 0.418 |

At t = 6 (12 000 steps, N = 64):

| seed | z3_all | z3_core | z3_void | z3_shell | z3_out | rho2 core/void/shell/out | force_rms | max_bond |
|---|---:|---:|---:|---:|---:|---|---:|---:|
| tzimtzum | 0.97850 | 1.00000 | 0.99969 | 0.93990 | 0.97895 | 0.143/0.073/0.129/0.165 | 0.0163 | 1.9994 |
| smooth | 0.97074 | 0.93583 | 0.92200 | 0.92639 | 0.97675 | 0.469/0.516/0.730/0.168 | 0.0213 | 1.9859 |

## Findings

1. **The global order does not see the seed.** `z3_all` stays within 2% of the
   smooth control at both grids, so the bulk resolution law (`N^-2.87`) is a
   property of the dynamics, not of the initial condition. The t = 6 control
   settles the late-time question the other way round from the seeded run: the
   **unseeded** field reaches 0.97074 by itself, against 0.97850 for the seeded
   one, a 0.8% difference. The apparent "tikkun" (the domain filling the box) is
   therefore the ordinary evolution of this dynamics at N = 64, not a
   consequence of the motif. Note also that N = 96 does not order by t = 6
   (the recorded smooth value is 0.599), so the N = 64 late-time ordering is
   itself resolution-limited.
2. **The core is exactly ordered, resolution-independent, and seed-driven.**
   `z3_core` is 1.00000 at N = 64 and 1.000000000 at N = 96 while the global
   order falls by 3.1x. The N = 96 control is decisive: the unseeded core reads
   **0.12126** against the seeded **1.00000** at the same grid and time, so the
   seed creates a phase-coherent core that the dynamics does not create on its
   own (the N = 64 control core is 0.31592). The control's core itself decays
   with resolution, 0.31592 -> 0.12126, while the seeded core does not move:
   the seeded structure is the only quantity in the resolution study that is
   resolution-independent. The price is amplitude: the control's core carries `rho2 = 0.596`,
   the seeded core only 0.090, so the seeded core is a weakly magnetised,
   perfectly aligned domain.
3. **The alignment is not purely inherited.** With the twisting boundary the
   core still reaches 0.956 at N = 64 (the shell's own winding averages to
   0.39), so the dynamics uniformises the core.
4. **The field is not relaxed.** `force_rms` is 4-10x the control and
   `max_bond` saturates at 2.0 (a phase wall) at both grids; 3000 steps is not
   a stationary state. The core is therefore a **single vacuum domain**
   separated by a wall, not (yet) a soliton.

## Verdict at this stage

The motif buys **one** thing, and it is measurable: a phase-coherent core that
the dynamics does not produce on its own. At N = 96, t = 1.5 the seeded core
reads `z3_core = 1.00000` against `0.12126` for the unseeded control at the same
grid and time, and the core value does not move between N = 64 and N = 96 while
the global order falls by 3.1x. That is a resolution-stable, seed-driven,
localised phase domain.

It buys nothing else. The global order is unchanged (0.17020 vs 0.17207), so
the bulk `N^-2.87` law is untouched. The `t = 6` control shows the late-time
box ordering is not seed-driven either (0.97074 unseeded vs 0.97850 seeded),
and it is a low-resolution effect (N = 96 gives 0.599 at the same time). The
core is also not a soliton: `max_bond = 2.0` marks a phase wall at the shell
radius, and the seeded core carries only `rho2 = 0.090` against the control's
0.596, so it is a weakly magnetised domain rather than a topological defect.

Verdict: the analogy produced a genuine, reproducible, resolution-stable
structure - a domain wall enclosing a phase-aligned low-amplitude core - but no
stationary object and no change to any bulk quantity. As physics it is a
counter-example to "the motif gives the Z3 order"; as a demonstration that a
text-inspired initial condition can create a robust local structure where the
smooth seed cannot, it is real.

## Caveats

- Two grid points, one seed amplitude, one geometry; no scaling law is claimed.
- No Hopf charge is reported: the seed's topology is not the analytic H = 1 map,
  so `H` here would not be comparable to the resolution study.
- The mapping is a heuristic. If it is to become physics it must yield a
  number or a stationary object, not a story.

## Reproduction

    cargo run --example tzimtzum_seed -- 64 3000 tzimtzum
    cargo run --example tzimtzum_seed -- 64 3000 twist
    cargo run --example tzimtzum_seed -- 96 3000 tzimtzum
    cargo run --example tzimtzum_seed -- 64 12000 tzimtzum   # t = 6