# A quantitative, unconditional right-edge budget on the real prime tape

The [qualitative divergence theorem](https://github.com/eliottcassidy2000/math/blob/7860fadcb3221dc18d14f52fc2439b936651ba24/research/gilbreath-prime2-right-edge-odd-budget-diverges-unconditionally.md) proves that every fixed budget is eventually forced by an actual prime prefix. [The named dyadic-shell argument](https://github.com/eliottcassidy2000/math/blob/d0dcee201eea24e42e2f4b9e37a5247174c9e865/research/gilbreath-prime2-shiu-forces-named-dyadic-shells.md) localizes the toll but leaves its growth unspecified. Combining the localization with the **uniform length range** in Maynard's prime-run theorem yields an explicit rate (still nowhere near a bound for prime gaps).

**Theorem.** Let log* be the iterated base-2 logarithm, stopping at 1. Fix T≥0. After the first N genuine odd primes, *every* continuation by increasing odd integers has at least
```
(1/2) log* N − C_T
```
odd half-gap right-edge drivers at depths ≥T, with the contributions certified in disjoint ranges of v₂(depth+1). Negative lower bounds are interpreted as zero. The constant depends on T and the constants of the prime-run input, not on the endpoint or the continuation.

## Quantify one shell

Use [Maynard, Dense clusters of primes in subsets, Theorem 3.3](https://arxiv.org/html/1405.2593), with modulus 4 and ε=1/2. For every sufficiently large x and m≤c log log x, either reduced class mod 4 has at least
```
c' π(x)·8^(−exp(Cm))
```
starts p≤x of strings of m+1 consecutive primes in that class, with physical span at most (1/2)log x. The constants do not depend on m within this range. If the linked fragment is not anchored in a reader, see Theorem 3.3 of [the same paper](https://arxiv.org/abs/1405.2593).

Given k, take m=2^k (discard the last prime of each run to retain length 2^k) and let x_0=exp(exp(A·2^k)) for a sufficiently large fixed A. Take x_j=x_(j−1)² for j=1,2,3,4. By the prime number theorem, the lower bound for either class at x_j is bigger than x_(j−1)+log x_(j−1) once k exceeds a fixed threshold. Indeed its logarithm is at least log x_j−O(log log x_j)−(log 8)e^(C2^k), and the loss is o(log x_j) for A>C. The length condition holds by enlarging A to dominate 1/c. So successively choose strings with classes 1,3,1,3 mod 4, each beyond the preceding upper bound including its span. Their index spans are disjoint, and all four strings occur below 2x_4.

Take ℓ(k)=1+ceil(log₂(2x_4)), so their total prime-index span is strictly less than 2^ℓ(k). In the reversed source-point address at an arbitrary continuation endpoint, at most one of the two disjoint pair spans crosses a boundary of width 2^ℓ(k). In the other pair choose one source index in each length-2^k run whose reversed address is zero mod 2^k. The addresses agree at bits ≥ℓ(k), and the two true residue bits differ. Thus some odd source driver term by Lucas has index j divisible by 2^k but not 2^ℓ(k). In half-gap depth t=j−1 this is exactly **k≤v₂(t+1)<ℓ(k)**. All the data needed for this witness occur below prime magnitude 2^ℓ(k).

## Stack disjoint shells

Choose k_0 large enough for the estimates and 2^k_0−1≥T, and set k_(i+1)=ℓ(k_i). These are strictly increasing. Every completed shell gives a distinct odd driver beyond T, independently of all later data, and the first s shells use only primes below 2^k_s. Since there are at most N odd primes below integer N, the first N true odd primes contain all witnesses with 2^k_s≤N.

The bound ℓ(k)≤C_1 exp(A 2^k) implies that, for one fixed sufficiently large D and all k≥k_0,
```
ℓ(k)+D ≤ 2^(2^(k+D)).
```
Therefore log*(k_(i+1)+D)≤2+log*(k_i+D). Let s be the greatest completed shell count with 2^k_s≤N. Since N<2^k_(s+1),
```
log* N ≤ 1 + log*(k_(s+1)+D)
       ≤ 1 + 2(s+1) + log*(k_0+D).
```
This yields the claimed rate. The factor 1/2 comes from two exponentials per guaranteed new shell, not from a prime density heuristic. Nothing here provides an upper bound on the number of forced drivers or suggests this tiny lower rate is optimal.

The useful transfers are [the same-address Collatz comparison](https://github.com/eliottcassidy2000/math/commit/a579ec3cc517e62d9434e9a25160ad2f9de0dbdf), [the depth-growth versus endpoint-height distinction in the marked Möbius relay](https://github.com/eliottcassidy2000/math/commit/74a08c35629cd0bbc1ea54097a5b982e185514cf), and the [distinct-prime/same-prime overlap atlas](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923). The quantitative gain uses distinct valuation shells rather than summing competing lower bounds on the same tail. This does not prove Gilbreath: the growth still falls far short of covering the actual next gap or all potentially deep hot drivers.
