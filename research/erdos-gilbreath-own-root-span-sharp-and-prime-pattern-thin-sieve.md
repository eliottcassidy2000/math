# Sharp own-root span on polynomial widths, and a thin-strip sieve for prime patterns

[Nemenyi's balanced Fibonacci lattice](https://github.com/eliottcassidy2000/math/blob/1de0f80b1100a89d7dc3e70beb1465c1f1e94540/research/nemenyi-gilbreath-own-root-prime-chamber-logarithmic-span.md) proves that k actual prime roots in one golden phase interval of width w require span ≫ k log(2+k)/w. Two follow-ups are unconditional: the scale really is attainable when w is polynomially small in k, uniformly over the prescribed interval, and the balanced strip also gives a joint upper sieve for a fixed number of prime marks with different phases. Neither requires actual adjacency.

## The logarithmic lower bound is sharp in this range

Fix B>0. For all sufficiently large k and any prescribed golden phase interval J of width k^(−B)≤w≤1/2, there exist k distinct primes whose own phases lie in J and whose overall span is O_B(k log k/w).

Indeed for α=(√5−1)/2 the log-weighted number of primes in (X,2X] with {α(p+1)}∈J is
```
|J|·(θ(2X)−θ(X)) + O(X^(1−η)),
```
with absolute η>0 uniformly over J. This is the single-class specialization of [Banks–Shparlinski, Theorem 4.2](https://arxiv.org/pdf/0708.1015#page=7) with an interval discrepancy inequality, as in the [one-prime chamber sieve](https://github.com/eliottcassidy2000/math/blob/4c1095f3eb40543676418f0f56b98db490d8146a/research/erdos-gilbreath-one-actual-interior-prime-every-ferrers-chamber.md). Take X=k^A with A>B/η and A>B+1, increasing it slightly as needed. The prime number theorem supplies ≫wX/log X such primes. Partition (X,2X] into intervals of length C k log X/w. For a sufficiently large constant C the average count per interval is at least k, and the interval length is O_B(k log k/w). The interval in the integers may depend on J; the argument does not put every J into a single short block.

## Thin-strip upper sieve for several prime marks

Take distinct integer offsets h_1,…,h_s, and prescribed intervals J_1,…,J_s of width at most 1/2. Let U=∩_i(J_i−αh_i) on the circle and w=|U|. In an integer interval I of length H≥1, put V=Hw and Δ=∏_{i<j}|h_i−h_j|, with Δ=1 for s=1. The number of x∈I for which all x+h_i are prime and their own phases {α(x+h_i+1)} lie in J_i is at most
```
C_s · Π_{ℓ|Δ}(1−1/ℓ)^(−s) · (1 + V/(log(2+V))^s).
```
Here the product is over distinct primes. Open versus closed endpoints can change the count by at most O_s(1), because the irrational phases at distinct x never coincide. The same bound applies when one imposes consecutiveness as an extra condition. For two roots in a common chamber and separation h, the phase intersection has width max(w−||αh||,0), so it is this actual overlap, not just w, that prices the fixed-gap pattern.

For each connected piece of U, use the balanced Fibonacci coordinates from the cited span proof. In the new coordinates a strip of area V' has diameter and perimeter O(√V'), and x=qu+q'v with gcd(q,q')=1. For squarefree d, let ν(d) be the product over ℓ|d of the number of distinct residues −h_i mod ℓ. In each integer-aligned d×d square, exactly dν(d) lattice points satisfy d|∏(x+h_i). Boundary tiles therefore give
```
# divisible by d = V' ν(d)/d + O(ν(d)(√V' + d)).
```
This is uniform in the offsets and strip translation. For V' bounded the unsieved elementary golden-spacing bound suffices. Otherwise omit primes ≤2s in the upper sieve and take its level D=(V')^(1/8), z=D^(1/u) for a sufficiently large fixed u depending on s. The remainder sum is (V')^(5/8+o(1)), by ν(d)≤s^ω(d). Away from the divisors of Δ there are exactly s residue roots; deleting the exceptional prime factors entirely from the generic upper product costs at most Π_{ℓ|Δ}(1−1/ℓ)^(−s), up to a constant depending on s. The dimension-s upper fundamental lemma (e.g. [Iwaniec, *Rosser's sieve*](https://www.impan.pl/shop/publication/transaction/download/product/102606?download.pdf=)) gives the displayed order. Cases in which any of the s prime values is ≤z cost at most sz translations. Finally U has at most s connected pieces; each small piece V'≤√V contributes O_s(√V), and all remaining logarithms are comparable to log V. Combining the pieces yields the claimed bound.

These statements constrain simultaneously named roots even when the strip is too thin for an unbalanced residue count to see. They do not supply next-prime edges for the sharpness examples and do not settle the boundary originating at 2.
