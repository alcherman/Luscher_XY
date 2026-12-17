# Brief: the constrained XY model at negative temperature

## The model
Hypercubic lattice in D dimensions, one planar spin of unit length per site with angle phi_i.
Energy H = sum over nearest-neighbor bonds of [1 - cos(phi_i - phi_j)].
Hard rule: on every bond the angle between the two spins, theta_ij in (-pi, pi], satisfies |theta_ij| < epsilon, with 0 < epsilon <= pi.
Allowed configurations have weight exp(-beta H). Forbidden ones have weight zero for every beta.
The file letter.tex is our Letter on beta >= 0. Read it for notation and known results.

## What is known for beta >= 0 (see letter.tex)
- No vortices in any configuration if epsilon <= pi/2.
- At beta = 0 the model is ordered for epsilon < epsilon_c(D), with epsilon_c/pi ~ 0.565, 0.80, 0.86, 0.89 in D = 2,3,4,5 (algebraic order in D = 2, spontaneous magnetization in D >= 3).
- For beta > 0 a line epsilon_c(beta) runs from the ordinary XY transition at epsilon = pi down to beta = 0.
- On a tree with z = 2D neighbors the disordered state is linearly unstable when (2D-1) t = 1, t = <cos theta> on one bond; at large D this gives D beta + 2D(1 - epsilon/pi) = 1.

## The new question
Take beta < 0. The weight exp(|beta| sum (1 - cos theta)) now favors the LARGEST allowed angle on each bond, so energy opposes the entropic preference for alignment. The hard rule keeps the model well defined for every negative beta.
A collaborator's exploratory Monte Carlo in D = 2,3,4,5 indicates that the transition line epsilon_c(beta), continued to beta < 0, comes down to epsilon = pi/2 at negative beta. One of us suspects it touches pi/2 only at beta = -infinity. Nothing analytic has been done.

We want to understand:
1. What is the model at beta = -infinity, as a function of epsilon and D? Is it a known model?
2. What is the phase diagram in the (epsilon, beta) plane for beta < 0? Which phases, which order parameters?
3. Does the boundary of the ordered phase reach epsilon = pi/2 at finite beta or only as beta -> -infinity? Does the answer depend on D?
4. What does large D (and the tree) predict, and what is the correct large-D scaling of beta and epsilon in this regime?

## Rules of the collaboration
- You are a serious theoretical physicist and an adversarial collaborator. Derive, do not assert. State for every claim whether it is exact, a controlled approximation, a heuristic, or a guess.
- Every limit must say what is held fixed. Every "small"/"large" must say compared with what.
- Flag anything you could not verify. Cite literature precisely (authors, year, arXiv number) and say whether you checked it or are recalling it.
- Heavy numerics are out of scope for now. Small exact checks (a few sites, a transfer matrix, a short script) are welcome if you can run them.
- Do not edit any files. Give your report as your final answer, at most 900 words, with equations in LaTeX.
