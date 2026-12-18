# A growing-depth rarity bound for actual dilated hub starts

The [fixed-depth Selberg bound](https://github.com/eliottcassidy2000/math/blob/84ea8b903a6076747d742e22323ee32eb5cd6394/research/gilbreath-dilated-hub-actual-prime-start-selberg-rarity.md) gives explicit inverse powers of log X, with a constant depending on the number of returns kept. A different elementary sieve, applied only to the marked endpoints common to *every* word, gives a quantitative bound uniform for growing depths.

Let N_m(X) count starting primes of actual consecutive-prime runs lying wholly below X of the specified cap-291 hub shape, with any positive integer dilation and any word choices. For an integer prefix depth r<=m put z=(log X)/4, R=60060r, K=143r+1, and Λ=log(log z/log R). Uniformly for 1<=r<=sqrt(log X), as X tends to infinity,
```
N_m(X) <= O(log X) + O(X exp(−(1/2−o(1)) K Λ)).
```
In particular when m>=ceil(c log log X) for any fixed c>0, the fraction of starting primes is at most
```
exp(−(143c/2+o(1)) (log log X)(log log log X)).
```
No Cramér or prime-tuples hypothesis is used. This is a bound on how many starts occur, not on the longest run; the fixed-depth Selberg theorem is stronger in its own range.

## Proof: keep only the mandatory offsets

Each return has the [same 144 marked endpoint offsets](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md), including both ends. Concatenate r returns of advance 60060. Neighboring sets share their seam endpoint, giving a single fixed set A of K marked offsets between 0 and R, regardless of the choices of return words. A start x>z and dilation d must make every x+da prime for a in A.

For each R<p<=z with p not dividing d, all K mandatory offsets are distinct modulo p and the start avoids K forbidden residues. Use CRT over this set of primes, with modulus P at most the product of primes up to z. By the prime number theorem P<=sqrt(X) for large X, so counting the allowed residue classes in [1,X] bounds the number of starts for this d by
```
2X product_(R<p<=z, p∤d) (1−K/p)
 <= 2X exp(−K Σ_(R<p<=z,p∤d) 1/p).
```
Mertens' reciprocal-prime theorem gives the full sum Λ+O(1/log R); see [Goldmakher's elementary derivation](https://web.williams.edu/Mathematics/lg5/mertens.pdf). The relative error is o(1) uniformly: Λ is bounded below because r<=sqrt(log X), the error tends to zero when r grows, and if r stays bounded then Λ tends to infinity.

For d<=Y=exp(KΛ/2), omitting the factors of d loses at most log Y/(R log R) from the reciprocal sum. This is o(Λ) uniformly by the same split: for growing r use K<=R and log R→∞; for bounded r one can use the stronger bound `Σ_(p>R,p|d) 1/p <= Σ_(p<=log d) 1/p + 1/log log d` up to an absolute bounded error. For the latter, split the primes dividing d at log d and bound the tail by log d/(log d·log log d); the main sum is O(1+log log log(d+e^e)), which is o(Λ) since log d<=KΛ/2 and K is bounded. Thus the small-d union bound is X exp(−(1/2−o(1))KΛ). No factor of 108^r is paid, since the offsets used are mandatory.

For d>Y, each such start spends its own first prime gap of length at least d. These gaps have disjoint interiors and total length at most X, giving at most X/Y starts. Add the O(z) small starting primes and use the prime number theorem when dividing by π(X). For r=ceil(c log log X), Λ is asymptotic to log log log X, which gives the displayed estimate.

The shared endpoints replace a growing-family Selberg constant by one explicit CRT product. This only applies to the fixed hub shape and does not prove Gilbreath.
