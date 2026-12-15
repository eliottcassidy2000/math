# Two Gram rows lose square-root height at each fixed prime

The [varying-prime obstruction](https://github.com/eliottcassidy2000/math/blob/999ebaf79442673580052c78f5f2a761e0245150/research/two-gram-rows-no-uniform-square-root-height.md) can be made with the prime held fixed. For **every fixed prime p≡1 (mod 4)** and every C>0, there is an arithmetic progression of positive depths k on which no two-row repair of L=[1] has both entries bounded by C sqrt(p^k). Thus three is the exact minimum row count for a square-root bound uniform in depth even at a single such prime. This concerns the height bound, not solvability of the congruence.

More generally fix finitely many pairs (j,N) of positive integers and start inside any prescribed infinite arithmetic progression of exponents. There is a subprogression on which **none** of j p^k−N is a sum of two squares. The proof produces an odd valuation at some prime q≡3 mod 4 for each pair, uniformly throughout the final progression.

## One step: compare the two signs in the same binary residue class

Suppose k must satisfy k≡r (mod T). Fix one pair (j,N), choose a positive k₀ in the progression with j p^k₀>N, and write `v=v₂(j p^k₀−N)`. Enlarge T to a multiple T' of the order of p modulo 2^(v+2), while keeping the class k₀. Choose a positive integer a sufficiently large that −a≡k₀ (mod T') and N p^a>j. As 2-adic numbers,
```
j p^k₀−N  ≡  j p^(−a)−N   mod 2^(v+2).
```
They have the same valuation v and the same signed odd part modulo 4. The first expression is positive; the second is the negative of (N p^a−j)/p^a. Since p^a≡1 mod 4, the positive integers j p^k₀−N and N p^a−j have **opposite** odd parts modulo 4. At least one therefore has an odd valuation at an odd prime q≡3 mod 4. In particular q≠p.

If the first integer supplies that witness, take exponent e=k₀. If the second supplies it, take e=−a: the same odd q-valuation holds for the rational number j p^e−N because its denominator is a p-power. Let b be that odd valuation. The actual positive exponents satisfying
```
k ≡ e mod lcm(T', ord_(q^(b+1))(p))
```
retain the current progression and this **exact** valuation. The progression is nonempty since e≡k₀ mod T'. Negative exponents were used only to find the witness, not to define the repair modulus. Repeat for each pair. The previously frozen witnesses persist under taking subprogressions. This proves the claim without a prime-distribution theorem or a density conjecture about the exponential sequence.

## Gram consequence and a quick example at 5

A two-row repair (x,y) for L=[1] gives x²+y²=j p^k−1. If both coefficients are bounded by C sqrt(p^k), then 1≤j≤ceil(2C²+1); apply the finite-pair result. One row always exists without that height bound since −1 is a square modulo p and Hensel lifts it. Three rows give height <sqrt(2p^k), by representing 2p^k−1≡1 mod 8 as three squares. Thus the optimal uniform budget at each fixed prime really is three. The limsup of the minimum two-row height divided by sqrt(p^k) is infinite, with a positive-density subsequence beyond each fixed bound C. No uniform polynomial growth rate for that ratio is asserted.

For p=5 and C=1 there are only j=1,2. At k=3, 5³−1=4·31 and 2·5³−1=3·83; the witnesses 31 and 3 each occur exactly once. The congruence k≡3 mod 186 keeps these valuations: 5^93≡1 mod 31² by 5³=1+4·31, and 5^6≡1 mod 9. Thus all those depths already fail the unit square-root cap.

Archive transfers: [four-port collision depth](https://github.com/eliottcassidy2000/math/commit/9891eb24e468b0fe3409811ab2de65eb3a561474) motivates freezing a first differing digit, not just a mod-q zero; [marked global twist cylinders](https://github.com/eliottcassidy2000/math/commit/5ad595e1db614b4f3648c68f3d141fa19cf1e2af) distinguish opening a new compatible condition within a shared progression from selecting an unrelated point; [the odd-center ternary parity gate](https://github.com/eliottcassidy2000/math/commit/d724314d08a5486fe6e13fc18a93016cdbb8c0c8) is a parallel example of a divided digit that changes a true lattice outcome. None of these transfers asserts a global absolute-shtuka height estimate.
