# All-width physical Collatz bands: sharp large-sheet symbolic confinement cost

The [one-shell interval charge](https://github.com/eliottcassidy2000/each-problem/commit/bb9277dab7932065bd43cf49e5be8efdea6d4338), [two-sheet count](https://github.com/eliottcassidy2000/each-problem/commit/7e1cec9823c8c974a873d5561c3fa9cc79703e60), and [three-sheet reset](https://github.com/eliottcassidy2000/each-problem/commit/6566bddae2fd4b987ee9633226d685b1ecd0e2b9) give small-width literal counts. This note treats arbitrary sheet number, including growing widths, by an exact transfer conjugation to a killed centered random walk. It identifies the sharp symbolic confinement coefficient as width grows; no lower bound for actual odd integer starts is asserted.

## Exact conjugation

Put α=log_2 3, r=α/(α−1)>1, σ²=α(α−1). Let B_j=floor(θ+jα) be any mechanical floor clock and d_j=B_j−B_(j−1)∈{1,2}. In a d-sheet band (sheet coordinates 0,...,d−1), a sheet transition i→j at clock step d_s is legal exactly when e=d_s+i−j≥1, so the matrix is 1[j≤i+d_s−1]. Write C_h(d,θ) for the total number of such length-h sheet histories. All starting and final sheets are included.

Let G_s be iid positive geometric variables with
    Pr(G=e)=(r−1)r^(−e), E G=α, Var G=σ².
From starting sheet i, let X_t=i+B_t−B_0−Σ_(s≤t)G_s. Let τ be its first exit from {0,...,d−1}. For every allowed path ending at sheet j, the probability weight is (r−1)^h r^(−B_h+B_0−i+j), by exact telescoping of the exponent. Hence
    C_h(d,θ)= [r^(B_h−B_0)/(r−1)^h] Σ_i E_i[r^(i−X_h) 1_(τ>h)].
The prefactor is within a fixed factor r of ρ_∞^h with
    ρ_∞=r^α/(r−1),
    log_3 ρ_∞=H_2(1/α)=0.9499555271883304...
The endpoint weight lies between r^(−d+1) and r^(d−1). This equality holds for each named mechanical word, not only for an intercept-averaged model. More generally it holds for any integer clock increments with a uniformly bounded cumulative discrepancy from αt; for all mechanical subblocks that discrepancy is less than one.

## Uniform elementary confinement bound

On a block of L consecutive steps, the centered random sum Y=Σ(α−G_s) has variance Lσ² and fourth moment ≤C L² with absolute C. Survival across that block implies |Y|≤d+1, because initial and final sheet differ by at most d−1 and mechanical discrepancy is <1. Take L=ceil(8(d+1)²/σ²). By Paley–Zygmund on Y², with probability at least an absolute p_0>0 we have |Y|≥sqrt(Lσ²)/2>d+1, necessarily killing the path. This bound is uniform in block start sheet, clock intercept, and d. Apply independent consecutive blocks and the exact conjugation. There are absolute positive c,C such that
    C_h(d,θ) ≤ C d r^d ρ_∞^h exp(−c h/d²).
This is a polynomial-in-width entropy gap, stronger than the simple one-step geometric tail bound ρ_∞(1−r^(−d)).

## Sharp large-width confinement coefficient

Define lower/upper long-word rates uniformly over mechanical intercept:
    R_d^- = liminf_(h→∞) inf_θ h^(−1) log C_h(d,θ),
    R_d^+ = limsup_(h→∞) sup_θ h^(−1) log C_h(d,θ).
No assertion about existence of a fixed-d Lyapunov limit is needed. Then
    lim_(d→∞) d²(log ρ_∞−R_d^-) =
    lim_(d→∞) d²(log ρ_∞−R_d^+) = π² σ²/2.

Proof. Fix T>0; use blocks L=floor(T d²). Divide sheet positions by d and time by d². Donsker's invariance principle for the centered iid geometric increments gives Brownian motion of variance σ² per unit time. The deterministic mechanical drift is bounded by 1/d after rescaling, uniformly even over moving intercepts. Let u(T,x) be Brownian survival in (0,1) up to T from x, and v(T,x) the probability of surviving and ending in [1/3,2/3]. The largest block-survival probability over all sheets and all intercepts tends to p(T)=max_[0,1]u(T,x). The smallest block-survival-and-return-to-middle probability for starts in the middle third tends to q(T)=min_[1/3,2/3]v(T,x)>0. For clarity, this uniformity follows by taking arbitrary sequences of scaled starting points, extracting a convergent subsequence, and using invariance with an expanded/contracted interval by ε; compactness and the absence of atoms on Brownian extremum/terminal walls give the stated extrema as ε→0. Boundary starts do not cause an exception for the upper bound (their positive-time survival tends to zero).

Independent-block Markov bounds give upper rate log ρ_∞+(log p_d(T))/L and lower rate log ρ_∞+(log q_d(T))/L, where p_d,q_d are the finite discrete extrema. For the lower bound start in the middle third and require return there at each block, then use e_s=d_s for any final incomplete block to keep its sheet unchanged (positive probability independent of the number of complete blocks). Constants r^d from endpoint reweighting do not affect the long rate. Thus at fixed T, taking d→∞ gives the lower bound −log p(T)/T on the scaled gap of R_d^+ and the upper bound −log q(T)/T on the gap of R_d^-.

The killed heat kernel on (0,1) has sine eigenfunctions with eigenvalues exp(−σ²π²j²T/2). The leading j=1 term is positive on the middle third and dominates all higher terms uniformly there; the upper survival maximum also has this same exponential rate. Hence as T→∞ both −log p(T)/T and −log q(T)/T tend to π²σ²/2. Since R_d^-≤R_d^+, the squeeze establishes both limits. This matches the diffusion constant from the exact conjugate clock, not a heuristic unweighted sheet count.

## Transfer to actual high odd iterates

Fix W large and horizon h=floor(log_3(W/(10 log W))). Suppose a genuine positive odd orbit stays in [W,2^d W) for its first h accelerated odd transitions. Write log_2(x_0/W)=θ+i_0 with 0≤θ<1 and 0≤i_0<d. Its cumulative halving exponents are
    E_j=B_j+i_0−i_j,
    B_j=floor(θ+jα+ε_j),
    ε_j=Σ_(s<j)log_2(1+1/(3x_s))≤h/(3W ln 2).
The mechanical floor walls are separated by at least 1/(2 ln 2·3^h) from the nonzero integer gaps |3^u−2^v|. At the chosen horizon positive correction can advance at most one wall; thus there are h+1 base mechanical words and each has its own phase interval with left buffer ε_max. Total buffered phase length is at most 1+(h+1)ε_max=O(1). This is the physical phase charge, not multiplying every word by the whole band.

A fixed legal valuation word ending at sheet i_h specifies one odd residue mod 2^(E_h+1) by exact affine recurrence and odd endpoint. Its possible starts in initial sheet i_0 and phase interval I occupy length ≤C 2^i0 W|I|. Since 2^(E_h+1)≥c 3^h 2^(i_0−i_h), it contributes at most 1+C 2^d W|I|/3^h representatives. Sum over each word's own buffered interval and all its allowed sheet histories. Uniformly in d this yields
    # starts ≤ C d (2r)^d exp[(logρ_∞−c/d²)h] (h+W/3^h).
In particular every fixed integer sheet number has a strictly smaller exponent than the full range bound H, with gap of order at least 1/d². If d=o((log W)^(1/3)) and d≥1, the exponential improvement exp(−c log W/d²) eventually dominates the width prefactor exp(O(d)); apart from explicit powers of log W this is a genuine growing-band improvement. For any fixed d the finite transfer may supply much better constants (notably d=1,2,3); the sharp coefficient proved above concerns large d symbolic exponential rates, not a sharp asymptotic for physical integer populations. No statement covers arbitrarily many exits and reentries.

## Exact transfer checks

Use rational tilt r=3 solely to verify the telescoping algebra exactly (the entropy bounds use r=α/(α−1)). For d=1..8, θ=t/16 with t=0..15, h=1..20, fixed-endpoint counts agree with the geometric-weighted transfer identity in all 65,280 cells. The following uses only arbitrary precision integers.
```python
checks=cases=0
for d in range(1,9):
 for t in range(16):
  B=[((3**(16*j)*2**t).bit_length()-1)//16 for j in range(21)]
  C=[[int(i==j) for j in range(d)] for i in range(d)]
  P=[row[:] for row in C]
  for h in range(1,21):
   delta=B[h]-B[h-1]
   N=[[0]*d for _ in range(d)];Q=[[0]*d for _ in range(d)]
   for a in range(d):
    for i in range(d):
     for j in range(d):
      e=delta+i-j
      if e<1:continue
      N[a][j]+=C[a][i]
      Q[a][j]+=P[a][i]*2*3**(d+1-e)
   C,P=N,Q
   for i in range(d):
    for j in range(d):
     if not C[i][j]:assert P[i][j]==0
     else:assert P[i][j]==C[i][j]*2**h*3**((d+1)*h-(B[h]-B[0])-i+j)
     checks+=1
   cases+=1
assert (cases,checks)==(2560,65280)
```

## Archive crosswalk

- [Stabilized address wedge and sliding width](https://github.com/eliottcassidy2000/math/blob/ff21109996514960bedab4199ce69fdfea3a2408/05-knowledge/results/collatz_stabilized_address_wedge_and_sliding_width_20261209.md) preserves actual height in the symbolic carrier.
- [Double-protected thin word count](https://github.com/eliottcassidy2000/math/commit/25ca6ed5f3882940ddf261c21e1b6136df261cf2) is the independent-switch regime under two full slope walls, not the same population as a fixed physical band.
- [Named phase interval charge](https://github.com/eliottcassidy2000/each-problem/commit/7e1cec9823c8c974a873d5561c3fa9cc79703e60) keeps physical residue width attached to its own interval.
- [Pinned high-only correction cap](https://github.com/eliottcassidy2000/each-problem/commit/4b41f2f22f73bb876ed641fd93f55158a5e0260d) and the shell-specific cycle width exclusions are compatible, but this finite-duration result does not exclude ordinary positive divergence, large-width cycles, or Gilbreath.
