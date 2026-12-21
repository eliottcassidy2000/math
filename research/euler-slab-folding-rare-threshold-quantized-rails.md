# Rare early folding thresholds lie on quantized square rails

The [discrete overlap threshold](slab-discrete-two-mode-folding-threshold-square-rails.md) has typical scale m^(-1/2) and lower envelope 1/(2m). At the rare scale 1/m there is an exact staircase in the counting asymptotic. For fixed T>0 not a positive half-integer, as X→∞,
```
#{2 ≤ m ≤ X : m η_m ≤ T} = floor(T+1/2) sqrt(X/2) + O_T(1).
```
This is a statement about the projected two-mode threshold. The full-kernel comparison still requires tail control.

Indeed write x for a minimizing parity point and put h=m−2x². If m η_m≤T, then with z=x√(2m−1)/m the bound is |z−1/z|≤T/m. Since |z−1|≤|z−1/z| for z>0, this makes z=1+O_T(1/m), and x²=m²/(2m−1)+O_T(1). Hence h is a bounded integer and h≡x mod 2. Conversely on any fixed-h rail m=2x²+h with x≡h mod 2, the candidate x minimizes for all sufficiently large x: it lies within O_h(1/x) of m/√(2m−1), whereas every other parity point is at least 2−O_h(1/x) away. By monotonicity of z−1/z it suffices to compare the two neighboring parity points. The numerator is exactly |(2h+1)x²+h²|, so
```
m η_m = |h+1/2| + O_h(x^(-2)).
```
For fixed bounded h and large m the rails are disjoint; the spacing between consecutive 2x² grows unboundedly. Thus each h with |h+1/2|<T contributes sqrt(X/2)/2+O_h(1) sites (its one permissible parity). There are 2 floor(T+1/2) such h.

In particular the only finite accumulation values of m η_m are the positive half-integers, each arising on two reflected rails h=j and h=−j−1. The leading pair h=0,−1 recovers the old sharp envelope, but unlike the natural-density law this gives the count of exceptional sizes that break folding much sooner.
