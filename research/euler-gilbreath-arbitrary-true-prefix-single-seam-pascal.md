# One broken adjacency after any genuine prime prefix

This extends [the 2,3 splice](./shannon-gilbreath-one-broken-adjacency-unbounded-apex.md) and uses the [actual consecutive tail construction](./euler-gilbreath-actual-consecutive-prime-blocks-invisible-deep-height.md). It is not a counterexample to Gilbreath.

Fix any genuine initial block of primes p_1=2,…,p_m, a tail length L+1≥2, a reduced class modulo M, and H. There are infinitely many lists of actual primes
```
p_1,…,p_m,q_0,…,q_L
```
in which the only false adjacency is p_m→q_0, the q_i lie in the chosen class and are genuinely consecutive, and *all* left entries at newly created depths m,…,m+L exceed H. The true prefix's earlier entries are unchanged. The tail can be fixed up to translation.

The seam grows according to the following precise binary rule: at new depth n, the dominant reference value is G−X rather than X exactly when every binary 1 of m−1 is present in n−1. Here G=q_0−p_m and X is the newest tail gap in that depth. At depth m use X=0.

## Proof

Index first-row gaps from zero. The artificial jump G sits at s=m−1. Use an admissible geometrically spaced bank and [Banks–Freiberg–Turnage-Butterbaugh, Theorem 1](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/167/3/83188/consecutive-primes-in-tuples) as in the two cited notes. It produces infinitely many translates of one consecutive L+1-term tail with positive gaps growing by arbitrarily large fixed factor and with arbitrarily large minimum gap by scaling the bank. Thus G tends to infinity while the tail gaps remain fixed.

At original depth n≥m+1, put r=n−1 and truncate the initial gap row at index r. Compare to the two-spike array having G at index s and X=q_(r−s)−q_(r−s−1) at index r, all other entries zero. Let G>X. The right boundary of this reference starts at X. At each step its other parent is a cell that never sees the last spike; it is either 0 or G. Folding by zero does nothing, folding by G exchanges X and G−X. The parity of the total number of G parents is binom(r,s) mod 2: equivalently temporarily replace the last X by zero and read the parity of the resulting single-spike apex, which is Pascal's rule. Lucas's theorem gives the claimed binary mask.

The absolute-difference map D obeys
```
|(D^r a)_0−(D^r b)_0| ≤ Σ_i binom(r,i)|a_i−b_i|.
```
The omitted genuine prefix gaps contribute at most 2^(m+L) times their maximum P (use P=0 if m=1). Choose the first tail gap >4H+4·2^(m+L)P, which makes that contribution <X/4 at every depth with X>0. Choose the growth factor so large that the omitted earlier tail gaps contribute at most X/4 in every one of these finitely many rows (e.g. bound each by X divided by the factor, and sum the binomial weights). Then X-mode apices exceed X/2>H and G−X-mode apices exceed G−3X/2>H on sufficiently late translates. At n=m compare to the single G spike at the last position of the gap row. Its apex is G and the fixed prefix error is bounded independently of G. That gives the missing first new depth and completes the proof.

A bounded exact startup, even an arbitrarily long one, cannot on its own turn actual-prime tails plus their internal adjacency into a height estimate. The coupling that is still missing is genuine connection from the verified prefix to the tail. This leaves open any proof that uses every actual adjacency.