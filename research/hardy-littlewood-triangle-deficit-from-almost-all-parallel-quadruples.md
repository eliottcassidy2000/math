# The twin triangle deficit from almost all separations of parallel prime pairs

This is a different arithmetic route from [root-conditioned Chowla](https://github.com/eliottcassidy2000/math/blob/0ed88a4a1c6eb259a8298b856bc1dd7082f15d74/research/hardy-littlewood-pooled-octave-chowla-with-single-log-saving.md) and the weighted twin windows. A special **four-prime** Hardy–Littlewood conjecture, required only for a density-one set of admissible moving separations, would suffice. The estimate allows an uncontrolled zero-density set: the Selberg upper bound and singular-series moments remove it. No four-prime asymptotic is proved.

For (1\le h<X), write (R_X(h)) for the number of starts (p\le X-h) with (p,p+2,p+h,p+h+2) all prime. For h≠2 let (S(h)) be the four-form singular series of ({0,2,h,h+2}). Put (S(2)=0) as a bookkeeping exception only. Let (s_2=2C_2) denote the twin singular series. All and only (h\equiv0\pmod6) are admissible among the distinct four-form shifts: modulo 2 and 3 require this, and at a prime at least 5 there are at most four occupied residue classes.

**Sufficient open estimate.** For some (epsilon_X\to0) there are exceptional sets (E_X), of size (o(X)), such that for all multiples of 6 with (1\le h<X) outside (E_X),
```
|R_X(h) − S(h)(X−h)/log⁴X| ≤ ε_X X/log⁴X.
```
No prediction is needed on the exceptional set or at any inadmissible shift. A relative uniform error on the model outside a density-zero set would also suffice, by its bounded first moment. This is not simply the usual separate fixed-shift conjecture: it concerns a moving family and does not require a result for any prescribed fixed h.

## The square identity and exceptional shifts

If (A(X)) counts twin starts through (X), then exactly
```
choose(A(X),2) = ∑_{1≤h<X} R_X(h).
```
Each unordered pair of starts gives a unique separation. The overlapping four-form exception (h=2) is just (3,5,7), and for any inadmissible h at least one of the four primes must equal 2 or 3, giving O(1) starts per h. Thus all these shifts cost O(X), negligible at scale (X²/\log^4X).

For admissible h the [uniform prime-tuple Selberg bound, Lemma 2.3 of Lichtman–Teräväinen](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/on-the-hardylittlewoodchowla-conjecture-on-average/C19085D31D180641DCE8C6208B5061DA) applied with the n-range extended to X gives (R_X(h)\ll S(h)X/\log^4X). The lemma's additive 1 is harmless here (or can be kept separately); replacing X by X+2 also covers h+2. For every fixed (r>1), the series satisfies (sum_{h<X}S(h)^r\ll_r X), proved below. Hence after division by (X²/\log^4X), both the actual mass and predicted mass on a set of relative size δ are O_r(δ^(1−1/r)). In particular no poor row in the discarded set can change the limiting constant.

## The singular mass is exactly the square of the twin constant

For a prime (ell\ge5), compared to the generic four-distinct factor, the four-form factor is multiplied by (1+O(1/\ell)) only when (ell\mid h(h-2)(h+2)); this follows by counting coincident residues. The generic factors have absolutely convergent product, since each is (1+O(\ell^{-2})). The factors at 2 and 3 are bounded. These statements also majorize all truncated products (S_y(h)). Outside the single exceptional shift (h=2), the majorant for the r-th powers is a constant times a product of three factors of the form
```
g(|h+a|)=∏_{ℓ divides |h+a|}(1+C_r/ℓ),   a∈{−2,0,2}.
```
Each fixed moment of g has bounded mean: expand the product with an enlarged constant over squarefree d, count multiples of d, and use convergence of ∑_d μ²(d)C^ω(d)/d². Hölder handles the product of the three translates. This proves the moment bound.

For each prime, averaging its local factor over h mod (ell) gives the **square** of the local twin factor. Indeed for uniform independent ((p,h)) mod (ell), the positions (p) and (p+h) are independent uniform residues, and each must avoid the same two marked residues (one at (ell=2)). By CRT, for fixed y the mean of (S_y(h)) is the product of these squared local twin factors; omitting h=2 changes the limit by zero. Passage to the full series is uniform in mean. To see this, outside local zeros, the absolute log-tail is at most
```
O(1/y) + O(∑_{ℓ>y, ℓ divides h(h−2)(h+2)} 1/ℓ).
```
Each such prime divides one of the three nonzero integers of size at most X+2. Counting divisibility shows the mean of the second term is O(1/y + log X/X). Markov's inequality followed by the uniform second-moment bounds for both (S_y) and (S) makes their mean absolute difference tend to zero, first with X large and then y large. Consequently (sum_{h\le u} S(h)=s_2²u+o(u)). Partial summation gives
```
∑_{1≤h<X} S(h)(X−h) = (s₂²/2) X² + o(X²).
```
Insert this and the stated sufficient estimate into the square identity. Taking the nonnegative square root proves (A(X)\sim s_2X/\log²X), hence the [subquadratic triangle deficit](https://github.com/eliottcassidy2000/math/blob/ae43bc09941bdcb596ab648163116eb65a832b4e/research/hardy-littlewood-triangle-deficit-isolated-gap-and-two-log-scales.md).

## Exact scope

The CRT independence above averages only local factors. It does **not** give independence of primality. The affine forms in two variables make that distinction concrete: (p,p+2) are affinely related, as are (p+h,p+h+2), so the main finite-complexity hypothesis in [Green–Tao, Linear Equations in Primes](https://arxiv.org/abs/math/0606088) fails. Averaging h adds a second direction but does not break either marked twin pair. The result is a conditional transfer and an exceptional-shift bound, not a proof of the sufficient estimate.
