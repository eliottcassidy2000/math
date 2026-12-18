# Shared-modulus faults in the chord square reader: sharp Dickman coefficient

**PROVED** for groups indexed by the exact modulus. Fix an odd prime p, let m=p^e→∞ and L=log m. A physical answer is j² mod a, a≥2, at cost a; the input is 0≤j≤(m−3)/2 and the target is gcd(m,j). All copies of the same exact a may be corrupted or erased together for the price of one fault. Distinct moduli are distinct groups even if they share a prime factor. For t unknown corrupted groups and s known erased groups let b=2t+s; assume b→∞. Write S for the optimal fixed bank cost.

If log b/log L→A with 1<A<∞, then
```
S = (1+o(1)) b² / [2(1−ρ(A))],
```
where ρ is the Dickman function. If A=∞, S=(1/2+o(1))b². If 0≤A≤1, S/b²→∞. In particular the marker exponent A=2 gives coefficient 1/(2 log 2). This is a different fault model from the [individual-report slope](https://github.com/eliottcassidy2000/abstract-structures/blob/c4549ea4513cc3b5bcfb0f337fe4dbbf5ad7cf43/concepts/exact-vs-noisy-traces/square-read-bank-supercritical-fault-slope.md); no assertion is made about faults shared across different moduli.

## Lower bound from one named incompatible pair

We may remove repetitions. Pairs with different gcd labels must disagree on ≥b+1 distinct groups: otherwise erase up to s disagreement groups and split the rest between two sets of at most t changes. Conversely that distance suffices.

Let y=L/4 and M=lcm(1,…,floor(y)). By the prime number theorem log M=(1+o(1))y, so the pair 0,M lies in the input window for large m and has different gcd labels (0 has gcd m and M<m). All moduli dividing M agree on this pair. A y-smooth integer not dividing M is divisible by a first prime power q^h>y for some q≤y. The sum of the reciprocals of these first excluded powers is O(y^(-1/2)): for q≤√y use 1/q^h<1/y and for √y<q≤y sum 1/q². By a union bound, among integers up to x, at most O(x/√y) are smooth but miss M. Thus the number of moduli ≤x that distinguish the pair is at most
```
x − Ψ(x,y) + O(x/√y).
```
For fixed c>0 at x=cb, Dickman's fixed-parameter limit gives a distinguishing count at most (1−ρ(A)+o(1))cb if A is finite. For A≤1 this is o(b); for every fixed K almost all b+1 mandatory distinguishing groups then lie above Kb, proving divergence. If 1<A<∞ write d=1−ρ(A). The k-th cheapest distinguishing modulus for k=⌊ub⌋ is at least (u/d−o(1))b for any fixed 0<u≤1. Summing by lower Riemann sums yields cost ≥(1/(2d)−o(1))b². For A=∞ the trivial b+1 distinct-group lower bound suffices.

## Upper bound by excluding the low-prime register

Let Y=L log L and buy the cheapest N=(1+ε)b distinct integers with some prime factor >Y, rounding N upward. For finite A>1 these moduli have the same limiting density d on every scale x=cb by Dickman's limit. The list fits below B=K b for fixed K>(1+ε)/d, and its total cost is ((1+ε)²/(2d)+o(1))b² by inverting the counting asymptotic and summing. For A=∞ this works with d=1: among integers ≤x the sum of log q over all dividing prime powers q^h with q≤Y averages O(log Y), by the elementary prime sum Σ_(q≤Y) log q/(q−1)=O(log Y). Each Y-smooth j≥√x contributes log j≥(log x)/2 to that sum. Hence the smooth fraction is O(log Y/log x + x^(-1/2))=o(1) at x=cb.

For any two distinct inputs the positive square difference n is <m². Every bought modulus that divides n has a prime factor >Y dividing n. There are at most 2L/log Y such primes, and each divides at most B/Y positive integers through B. Hence the number of bought collision groups is at most 2BL/(Y log Y)=o(b), uniformly over all pairs. Every pair therefore disagrees on more than b groups for large m. Let ε decrease to zero.

The fixed-u smooth-number input is documented in [Hildebrand–Tenenbaum, *Integers without large prime factors*, introduction](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.101.pdf#page=5). The underlying distinction matches the [older whole-cycle hypergraph enumerator](https://github.com/eliottcassidy2000/math/blob/dc29df04e3e5993ca0493e041e1c65d89a67c530/04-computation/k_uniform_hypergraph_enum.py): a shared fault must be budgeted on whole groups. Here it forces a new quantitative mechanism: cheap smooth moduli all fail on one explicit pair, while the least expensive nonsmooth moduli separate every pair. This says nothing about Collatz descent.
