# Round 1 synthesis (coordinator)

Four seats worked independently: Astra (exact beta = -inf model, D = 2), Sol (tree, large D),
Claude-A (D >= 3 near pi/2, with small Metropolis runs), Claude-B (skeptic, exact enumerations).
Notation: B = |beta|, delta = eps - pi/2, s = B*delta, k = 2D - 1, u = k*s.
m = uniform magnetization, m_s = staggered magnetization, m_e/m_o sublattice magnetizations,
A = |m_e|^2 - |m_o|^2, Q_s = N^-1 sum (-1)^i exp(2 i phi_i).

## Agreed by at least two seats independently

C1 (exact). As beta -> -inf at fixed 0 < eps < pi and fixed finite lattice, every bond goes to
theta = +-eps and every square has two + and two - bonds. Configurations are phi_i = eps*h_i with
integer heights, |h_i - h_j| = 1 (homomorphisms Z^D -> Z; six-vertex/square ice in D = 2).
No vortices survive, also for eps > pi/2. (Astra, Claude-A, Claude-B)

C2 (exact). The limiting measure on h is NOT uniform. Inward fluctuations of size 1/(B sin eps)
give an eps-independent weight W(h). Three forms were given:
 (Astra)   W = int prod du_i prod_<ij> exp(-|u_j-u_i|) 1[(h_j-h_i)(u_j-u_i) > 0], u_0 = 0.
 (Claude-A) W = int_{X_b>0} prod dX_b exp(-X_b) prod_p delta(sum_{b in p} sigma_b X_b).
 (Claude-B) W = sum over linear extensions of prod_k 1/|cut(A_k)|.
Checks: 4x4 torus ratio 9571/11025 for one flip (Astra); K_{2,3}: P(|h|=2) = 2/11 vs quadrature
0.18179 at beta = -400 (Claude-B); W_max/W_min = 1.617 on the 4x4 torus (Claude-B).
TO DO: show the three forms are the same.

C3 (exact). At eps = pi/2 with beta -> -inf taken at eps = pi/2 exactly, vortices never appear
(strict inequality), the model is the same height model, and (-1)^i exp(2 i phi_i) is constant:
perfect staggered nematic order |Q_s| = 1. The limits do not commute: holding s = B*delta fixed
gives homomorphisms to the 4-cycle (even sites +-x, odd sites +-y) with vortex squares weighted
through s. One-square vortex weight v(s) = (2/3)(4s)^3 exp(-4s), max 0.896 at s = 3/4, verified
against exact convolution at B = 50 (Claude-B); same toy found by Claude-A.

C4. For eps <= pi/2 there are no vortices at any beta, so D = 2 is critical for every beta and
D >= 3 is expected to be magnetized for every beta (heuristic: localized heights; theorems exist
only for uniform homomorphisms at large D and for beta = 0 real heights). The boundary of the
m-ordered phase therefore never goes below pi/2.

C5. D = 2, eta at beta = -inf: uniform ice gives eta = 3 (a/pi)^2, a = min(eps, pi - eps)
(Astra: Cardy-Jacobsen-Sokal normalization, transfer matrix 0.749 at pi/2; Claude-B: recalled).
With the true weights W Astra's simulation gives ~2.9 (a/pi)^2. Above pi/2 the leading
correlation is staggered.

C6. D = 2 contact with pi/2 at FINITE beta*: eta(pi/2, beta) rises from ~0.20 (beta = 0) to ~0.73
(beta = -inf), crossing 1/4. Astra's quick runs at eps = pi/2: eta = 0.201, 0.245, 0.285 at
beta = 0, -0.5, -1, so beta* ~ -0.6. Claude-B guesses -0.9. For beta < beta* the boundary of the
critical phase is pinned at eps = pi/2 and the transition there is not BKT. (Astra, Claude-B)

C7. On the tree for beta < 0 the first linear instability is not the magnetization.
v_n -> cos(n eps) as beta -> -inf; near pi/2 the staggered n = 2 mode leads. For eps <= pi/2 the
tree never has a stable disordered state at beta < 0. The Letter's remark "we expect |v_n| <= t
for beta > 0" must not be extended to beta < 0. (Sol, Claude-A, Claude-B)

C8. Scaling near pi/2: the control variable is s = B*delta, and at large D it is u = k*s.
 - Sol (tree, heuristic, global optimality unchecked): magnetized branch for u < 1, a symmetric
   four-lobe branch (m = 0, nematic) for 1 < u < 3 entered discontinuously at u = 1, and loss of
   stability of the symmetric branch to a dipole at u = 3.
 - Claude-A (Metropolis, L <= 10, two starts): m = 0, |Q_s| ~ 1, rho_v ~ 0.21-0.245 for
   s in about (0.12, 0.7) in D = 3; windows (0.15,1.2), (0.12,0.7), (0.15,0.6), (0.07,0.4) for
   D = 2,3,4,5; data at B = 10, 20, 40 collapse in s; edges look first order.
 - Coordinator's remark: Sol's u = 1 and u = 3 give s_1 = 1/k and s_2 = 3/k = 0.2 and 0.6 in D = 3,
   0.11 and 0.33 in D = 5, to be compared with Claude-A's 0.12, 0.7 and 0.07, 0.4.

C9. For s > s_2 and for eps < pi/2 at large B: "phase S", one sublattice frozen, the other split
between +-eps: m ~ (1 + cos eps)/2, m_s ~ (1 - cos eps)/2, Ising order parameter A != 0,
translation broken. It must switch on along a line beta_I(eps) inside the magnetized phase;
Claude-A: beta_I between -1.5 and -1 at eps = 1.2 and between -1 and -0.5 at pi/2 (D = 3),
i.e. B eps^2 ~ 1.8; Claude-B: natural variable B eps^2 as eps -> 0. At eps = pi this is Neel order.

## Open disagreements / unverified

Q1 (D = 2). Claude-A's L = 12 runs show the m = 0 window opening at s ~ 0.15, i.e. approaching
pi/2 only as beta -> -inf, while C6 says that for beta < beta* the region just above pi/2 is
disordered at any delta > 0 (dilute but relevant vortices, enormous correlation length). Is C6
right, and is the s ~ 0.15 edge in D = 2 a finite-size crossover?

Q2 (D >= 3). Is the nematic wedge s_1 < s < s_2 a true phase as L -> inf? Claude-B's crude
entropy count says it is marginal for D <= 5 and excluded for D >= 6 (needs
v > 2^{-4/(D(D-1))} against v_max = 0.896), while Sol's large-k calculation and Claude-A's runs
find it at every D with width ~ 2/k. Which is right at large D? Is s_1 > 0 strictly, so that the
m-boundary reaches pi/2 only as beta -> -inf with delta_c = s_1/B?

Q3. What is the nature of the two edges (first order? continuous at u = 3?) and what is the phase
for s slightly above s_2: phase S directly, or something else?

Q4. Phase diagram at moderate negative beta and pi/2 < eps < pi: Claude-A reports the nematic
phase extending from the wedge up to just below beta = 0 (e.g. Q_s^2 = 0.73 at beta = -0.5,
eps = 2.1, m = 0), with the disordered phase confined to small B near eps = pi. Sol's tree gives
first exits of the uniform state at (eps, B) = (2.2, 0.424) [staggered n=2], (2.6, 1.090)
[uniform n=3], (2.9, 0.981) [staggered n=1] in D = 2. How do these fit together, and where does
the Letter's beta >= 0 line continue?

Q5. Sampling: Claude-B argues small-step single-spin Metropolis is effectively non-ergodic at
large B (h -> h+-2 flips cross a barrier exp(-2D B (1 - cos eps))) and that Delta h = 2 domains
mimic disorder near pi/2. Does this undermine Claude-A's wedge?

Q6. The stiffness of the W-weighted model (eta = 2.9 vs 3 (a/pi)^2), flatness in D = 3 with W.

Q7. Interpretation of the collaborator's Monte Carlo line: most likely the boundary between the
magnetized phase and the nematic phase (D >= 3), reaching pi/2 only as beta -> -inf; in D = 2 the
BKT line reaching pi/2 at finite beta*.
