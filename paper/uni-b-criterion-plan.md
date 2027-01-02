# uni-b-criterion: analytic selection criterion for the coefficient vector b

## Background (grounded in the repo)
- The potential is V(Phi) = sum_i b_i M_i(Phi) over the 33 monomials M_i of degree <= 3 in the
  Z3-invariant trace ring (generators L1,L2,L3,x1,x2,x3,u,v); ||b|| = 1
  (`examples/z3_joint_global_coeffs.txt`, `examples/z3_joint_global.rs`, monomial order there).
- The recorded 33-term b has the joint CKM+lepton optimal orientation u_j as its GLOBAL minimum
  (ADR-412, iterative lift over the 26-dim cubic critical family at u_j with 7-dim Hessian PD
  lambda_min7 > 1e-4 and positive margins against deep-minimum representatives).
- ADR-422 (+ rigorous ADR-433) proved no sparse support below 11 terms (u_j) / 10 terms (Ts)
  lifts; the failure is a family property.
- OPEN (ADR-419 consequence a): an analytic criterion SELECTING b — for the two global cubics
  and the 194 recorded sparse lift/reduction vectors (13 recorded lifts + 41 first-generation +
  140 second-generation reductions), which b is picked and why.

## Key structural fact (the hook)
All recorded admissibility conditions are linear or spectrahedral in b:
- criticality at u_j: b . grad M_i(u_j) = 0 (linear, the 9x33 gradient-matrix kernel);
- Hessian PD at u_j: lambda_min7(H(b)) > 0 (SDP-representable; recorded gate 1e-4);
- positive margins vs representatives: b . (M(d) - M(u_j)) > 0 (LINEAR in b for fixed reps d).
So the admissible set A(u_j) = { b : ||b||=1, critical, PD, positive margins } is a convex,
SDP-representable patch of the sphere. Any analytic criterion is then an optimization over A —
exactly solvable, not searchable. Same construction at Ts with its own reps.

## Candidate criteria (each an optimization over A)
C1  max-conditioning: maximize lambda_min7 at the target (most stable b).
C2  max-margin: maximize min_k b.(M(d_k) - M(target)) (largest separation from competitors).
C3  max-depth-ratio: maximize the flow depth of competitors relative to V(target).
C4  min-support bias: minimize L1/entropy of b restricted to the frontier supports.
C5  symmetry equalization: equalize the three torus directions (closest to isotropic Hessian).

## Milestones
M1  Cone formalization: example `examples/z3_b_cone.rs` — load the 33-monomial machinery,
    the recorded reps (ADR-411 fixtures) and emit the linear constraint system + Hessian
    linearity proof-in-code (b -> H(b) affine); unit test against the recorded b
    (admissible, critical to 1e-12).
M2  Criterion solves: for each C1..C5 solve the SDP/LP over A (exact, seeded, deterministic);
    emit the selected b_Ci per criterion + the optimum value.
M3  Confrontation with the record: b-space distances ||b_Ci - b_recorded|| (33-dim), and the
    same for the 10-term Ts support; verdict table: which criterion (if any) selects the
    recorded vector within tolerance; whether the selected b keeps u_j global (flow test).
M4  Paper section + ADR: state the criterion analytically or record that none of C1..C5
    selects it (itself a sharpened negative: the selection is not conditioning/margin/
    sparsity-driven).

## Falsifiable predictions (register before M2 runs)
- If C1 or C2 selects something at finite distance from b_recorded while still having u_j
  global, the recorded b is not criterion-unique -> the criterion must be refined.
- If the optimum of C2 sits AT b_recorded (distance < 1e-6), the recorded lift protocol
  unknowingly solved the margin-SDP -> analytic criterion found.
- If every criterion's b_Ci loses u_j as global minimum, selection lives outside A's
  optimizers -> next lever: criteria on the frontier supports (C4/C5) instead of the cone.

## Non-goals
- No new chain scans; no relaxation of the ADR-433 certificate; no fit-level J_PMNS work.
