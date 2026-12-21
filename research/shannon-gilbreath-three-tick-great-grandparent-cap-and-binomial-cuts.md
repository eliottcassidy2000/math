# Sharp three-tick last-reflection cap and its three-bit table

This extends [Littlewood's two-tick grandparent cap](https://github.com/eliottcassidy2000/math/blob/1f68f114f8b633b254f3097803d1ea9102a4b285/research/littlewood-gilbreath-last-reflection-grandparent-suffix.md) and [parity-rounded grandparent refinement](littlewood-gilbreath-parity-rounded-grandparent-reset.md). The grandparent alone is not the last possible useful ancestor: the *great-grandparent* contributes a sharp three-tick average, rather than replacing the previous cap by its own cap.

## Exact local rectangular bound

Let x,y,z,w be successive columns, with x' = |x−y|, y'=|y−z|, z'=|z−w|. At a reflection r of x, put a=y(r), b=z(r), c=w(r); assume a≤A,b≤G,c≤C. If neither of the next two updates is a reflection, then writing d=|a−b|, e=|d−|b−c||,

    x(r+3) = a−x(r)−d−e.

The maximum possible nonnegative three-tick height over the rectangular cap box is bounded by

    R_3(A,G,C) = min(A,G,floor((A+C)/2)).

For the proof, a−d≤b and c≥b−|b−c|≥a−2d−e, hence a+c≥2(a−d−e)+e. The three terms follow immediately. Sharpness for each positive target H equal to the displayed minimum: choose b=H, c=min(C,H), a=2H−c, x(r)=0; then d=H−c and e=0. The caps hold and there is a reflection followed by two non-reflections. If the minimum is zero the bound already settles the branch. Exhaustive checks over A,G,C=0..18 give all 6,859 sharp maxima.

## Sharp marked three-bit version

Keep p_i=y(r+i) mod2 for i=0,1,2. Then the ancestor parities are

    a mod2 = p_0,  b mod2 = p_0 XOR p_1,  c mod2 = p_0 XOR p_2.

Round A,G,C down to these residues, giving A',G',C'. If a rounded cap is negative the parity pattern is impossible. The same inequalities, retaining d≥p_1, e≥p_2, imply the exact maximum of the formal expression a−d−e is the largest integer H of parity p_0 XOR p_1 XOR p_2 at most

    min(A'−p_1−p_2, G'−p_2, floor((A'+C'−p_2)/2)).

If H<0 then no nonnegative three-tick branch survives; if H>0 the following realizes it. Choose b=H+p_2, c largest of required parity at most min(C',b), d=||b−c|−p_2|, a=b+d, x(r)=0. If c is available at b or b−1 then d=p_1 and the first constraint pays for a. Otherwise c=C', so d=b−C'−p_2; the last constraint pays for a. The y_1 and y_2 parities are correct and y_2=p_2 exactly. Thus a−d−e=H. The parity-zero terminal case can be treated as a bound without requiring a positive first reflection. I enumerated every compatible cap triple A,G,C=0..10 and all eight parity patterns: 9,261 checks agree, including signed formal maxima (only the nonnegative branch is needed).

## How to use it on the whole timeline

As before Q(s,t) is the sum of predecessor parity bits, B the starting cap. The old grandparent reset uses G(r)−Q(r+2,t) at r≤t−2. For r≤t−3 use the minimum of that old term and

    R_3(A(r),G(r),C(r))−Q(r+3,t).

Keep the initial no-reflection term B−Q(s,t), the last-tick predecessor cap A(t−1), and the r=t−2 grandparent term. A branch with no later reflection has the stated upper bound; taking the maximum over its last reflection proves the full ledger. This is a genuine refinement of the previous ledger since the minimum is kept for each branch.

For the stronger marked formula, condition the Pascal coset on its first three chronological bits, evaluate R_3^marked there and price the remaining suffix by its exact conditional minimum. At most eight boundary syndromes suffice. Do not independently minimize the old and new charge terms over differently chosen parity words before the branch comparison. The unmarked cap triple is piecewise constant and nonincreasing; each of its plateaus needs only its last reset tick for the longest available suffix. The marked variant must retain the prefix-bit conditions, not silently assume they are constant across a plateau.

For a strict local example set t=3, B=3, A(0)=6,A(2)=1,G(0)=5,G(1)=3,C(0)=0, with y parity sequence (0,1,0). The old grandparent bound includes 5; the new one is 3. The actual admissible trajectory starting (x,y,z,w)=(0,6,3,0) gives x at the three subsequent times (6,3,3). Thus no cap-only method can improve the three-tick rectangular branch here.

## A general binomial family of deeper ancestor cuts

Let a_j be the j-th ancestor's height at the last reflection (a_0=y(r)), and y_i=y(r+i). Inverting difference gives z_i≤y_i+y_(i+1) and analogous bounds at deeper columns. Iteration and the hockey-stick identity give

    a_j ≥ a_0 − Σ_(i=1)^j binom(j,i) y_i.

Proof: the initial difference between ancestors l−1 and l has magnitude equal to the time-one height of ancestor l−1, itself bounded by Σ_(i=0)^(l−1) binom(l−1,i) y_(i+1). Sum those magnitudes and use the binomial partial-sum identity. After k ticks with no further reflection, x_k≤a_0−Σ_(i=1)^(k−1)y_i. For j<k put M_j=max_i binom(j,i). Then

    x_k ≤ floor(((M_j−1) A_0 + A_j)/M_j).

The first new cut j=2 is the sharp great-grandparent average. At j=3 the next cut is (2A_0+A_3)/3. One may keep all these cuts, or jointly minimize the linear inequalities in the nonnegative y_i rather than selecting one. The deeper cuts alone need not be sharp (integral feasibility has additional constraints). This is a valid multiscale reset bound, not a claim of an actual wider prime-anchor replay.

Archive sources for the structural bridge: [shared diamond](heraclitus-gilbreath-shared-diamond-nine-mixed-source-certificate.md) (common source must persist across levels), [normalized two-stride reset](shannon-gilbreath-streaming-two-stride-reset-65536.md) (carry more than the cap), and [the all-distance weighted Pascal decoder](heraclitus-gilbreath-all-distance-weighted-pascal-decoder.md) (exact boundary constraints instead of a scalar minimum). The new cap rule is proved directly. None of these finite-ancestry bounds proves Gilbreath for all primes.
