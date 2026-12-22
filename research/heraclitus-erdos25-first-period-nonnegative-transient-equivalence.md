# Erdős #25: an exact first-period carrier for the entire logarithmic defect

Start from [Chojecki's first-kill decomposition](https://www.ulam.ai/research/erdos25.pdf) and [Littlewood's first-period, one-sided gauge reduction](https://github.com/eliottcassidy2000/math/blob/c5ae7c3d33217fc5c27e095b2ac6c33d7c496961/research/littlewood-erdos25-vanishing-local-error-entropy-critical-scale.md). Their estimates lead to a stronger **exact nonnegative reduction**: retain the actual first-period hits, not their maximal harmonic excess. All other hits contribute a known deterministic main term with bounded error.

Let A be the delayed survivor, using activation at n_i and 0≤a_i<n_i as in the original question. Let E_i be the disjoint first-kill sets; E_i consists of a_i+n_i t with t≥1 in a periodic set S_i. Let P_i be any positive finite period of S_i, e_i its first-kill density, and δ=1−Σ_i e_i the independent-of-activation Haar survivor mass (no probabilistic independence of rows is assumed). Define the **first-period carrier**
```
B = union_i { a_i+n_i t : 1≤t≤P_i, t∈S_i }.
```
With H_U(X)=Σ_{1≤x≤X,x∈U} 1/x there is an absolute O(1) identity
```
H_{N\A}(X) = H_B(X) + sum_i e_i log⁺(X/(n_i P_i)) + O(1).
```
In particular H_A(X)/log X = δ−H_B(X)/log X+o(1). The original logarithmic density exists **if and only if** the carrier's does. It equals δ exactly when B is logarithmically null. Any change of the periods P_i, even arbitrary period multiples independently by row, changes B only by a logarithmically null symmetric difference. This does not prove that B has a density or that it must be null.

## Uniform bounded error

Fix i and put P=P_i, K=|S_i∩[1,P]|, d=K/P=n_i e_i, and θ=a_i/n_i in [0,1). In complete quotient blocks jP<t≤(j+1)P for j≥1, the weighted sum of the K hits lies between d/(j+2) and d/j. Its difference from d log((j+1)/j) is at most 2d/j². If such a block is the last partial block, its partial sum and the corresponding logarithmic integral are both between zero and d/j. Consequently for every real Y≥0, the weighted sum on P<t≤Y is d log⁺(Y/P)+O(d), with an absolute implicit constant. If Y<0 there are no hits and the logarithm term is defined to be zero.

Use Y=(X−a_i)/n_i and scale by 1/n_i. Replacing X−a_i by X costs at most e_i log 2 in the main term: if a_i≤X/2 the ratio is bounded by two, and if a_i>X/2 then n_i>X/2 and X/(n_iP_i)<2. Summing O(e_i) over i gives the asserted absolute O(1), because the first-kill sets are disjoint and Σ e_i≤1. For the normalized main term, the kernel log⁺(X/(n_iP_i))/log X is bounded by one and tends to one at each fixed i, so dominated convergence gives Σ e_i. More explicitly it can be integrated from the step function Σ_{n_iP_i≤t} e_i against dt/t on [1,X].

For period invariance take the smaller of the two periods separately in each row (it is one of the periods and still a period). Its carrier is contained in both. Apply the relation to each containing carrier and the smaller carrier; their differences have o(log X) weight. The same then holds for their symmetric difference. In particular no artificial huge common multiple can create a positive logarithmic defect if a smaller period removed it.

## Consequences and controls

There is no need to distinguish bounded positive from negative local fluctuation after the first period; the block comparison disposes of both with summable error. Nor is it necessary to turn a worst case inside one period into a uniform pointwise estimate: it is enough to count the actual integer set B, for example by a covering certificate. Any sequence X_k→∞ with log X_(k+1)/log X_k→1 suffices to test existence of H_B(X)/log X by monotonicity. This is a reduction to a named subset, not to a sum of suprema over unrelated endpoint choices.

For a direct numerical control, 80 deterministic residue assignments on moduli 2,…,8 used the exact quotient periods obtained by the lcm of earlier moduli divided by their gcds with n_i. At 2,080 evaluation points through X=1500 the absolute error was below 0.396, before any normalization.

## Three archived transfer tests

- [S327's primorial return replay](https://github.com/eliottcassidy2000/math/blob/8aee08f7e0c3e2640555c6c028881363dc4e08fd/05-knowledge/results/session327_clock_orbits_and_activation_20261114/replay_exact_primorial_return.py): a named first period is an observable only after accounting for the physical slot, rather than just the abstract period length.
- [June's AP84 transient census](https://github.com/eliottcassidy2000/math/blob/06eb385730b39e3b3634e6cacf81af74eba91368/05-knowledge/hypotheses/HYP-3457-lrc14-ap84-finite-transients.md): isolate the initial finite regimes from a later repeat law instead of bounding both by the same coarse maximum.
- [Berggren angle languages and harmonic density](https://github.com/eliottcassidy2000/math/blob/56ba26ff8058cfb4d0273aade5d61b9a532b5948/01-canon/theorems/THM-3536-berggren-angle-languages-signed-c4-and-harmonic-density.md): transfer positive exact counting to harmonic weights without forgetting the named periodic residual. Here the bounded harmonic error per row is weighed by its disjoint density.

This leaves the leading task: determine the logarithmic behavior of the actual first-period carrier for arbitrary delayed sieves.
