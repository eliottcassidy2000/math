# The unique one-extra quota endpoint has two physical primorial fences

At the final surviving width in the [all-band quota theorem](https://github.com/eliottcassidy2000/math/blob/76a9f9bf1598ce2d224aae41d3ecd108dbf02044/research/gilbreath-one-extra-optimal-quota-all-bands-two-adic-cutoff.md), set
```
Q=2^j≥4, 2≤m≤Q−1, e=2^v₂(m), n=Q²+mQ+e,
P=n/e−Q.
```
Orient the witness with Q+1 **reversed left coefficients**, in the notation of the [physical gap inverse](https://github.com/eliottcassidy2000/math/blob/9f0f4d87edd39b9630d27fbea21f72181a112d46/research/gilbreath-pascal-plateau-inverse-prime-gap-primorial-fence.md). In that orientation, the high addresses in the original binary gap vector are the symmetric difference of {0} with

    { e−1, 2e−1, …, Pe−1 }.

Thus the endpoint produces a repeated e-gap word followed by **exactly eQ all-low gaps**, not a two-pulse vector. Both sections remain in the same physical frame. If the levels are literal half-gaps a and a+b with a,b>0 and all the consecutive primes exceed max(P,eQ+1), then

    product of odd primes ≤P      divides ea+b,
    product of odd primes ≤eQ+1   divides a.

In particular, all odd primes through min(P,eQ+1) divide b as well. These are necessary conditions for that marked orientation, not unconditional occurrence of any such prime collar or an exclusion of its arbitrary-height parity lifts.

## Inverting the endpoint

At s=e, the forced unique selected bits are the j consecutive bits starting at address e. The lower coefficients over F₂ are precisely the Q addresses 0,e,…,(Q−1)e; the upper coefficient lies at n−e. Reverse the n addresses: all reversed coefficients are supported at indices eq+e−1, for q in

    {0} ∪ [n/e−Q,n/e−1] = {0} ∪ [P,P+Q−1].

The physical input inversion is subset zeta over F₂, so indices without all log₂(e) low bits set vanish. Among the eligible physical indices eq+e−1, inversion gives 1 plus the number modulo two of j in [P,P+Q−1] that are subsets of q in binary. Now P=BQ+1 with B=(Q+m)/e−1. For q<P the number is zero. At q=BQ+z for 1≤z≤Q−1, the eligible j are exactly BQ+y with y nonzero and contained in z, numbering 2^popcount(z)−1. At q=(B+1)Q, the only eligible j is q: all other j have a nonzero low bit while this q has none. Thus the inverted pure vector is exactly the indicated AP of high addresses. Finally XOR the marked pulse at address zero, as in the earlier physical inverse.

For the arithmetic claim, the full blocks of e physical gaps numbered 1,…,P−1 (zero-based) each contain one high gap and e−1 low ones. Their endpoints give P primes in an arithmetic progression with full increment 2(ea+b). The trailing low block separately gives eQ+1 primes with increment 2a. At an odd prime no larger than the number of points of one progression, a nonzero increment modulo that prime forces a represented zero. If the physical primes are larger than the testing primes, that is impossible. This proves both divisibilities and their simultaneous consequence for b.

The assumptions can also be relaxed by testing each progression only at primes below its first physical prime; disjoint repetitions of a residue can sometimes rule out smaller starts too. No such relaxation is used in the theorem above.


## The fence on a is sharp for modular admissibility

The least possible low height a for an admissible literal pattern is exactly the odd primorial through eQ+1. Necessity is the trailing progression. For sufficiency fix a to this primorial, and choose a positive b by CRT as follows. At odd primes p≤eQ+1, take b=0 modulo p, collapsing all positions to one residue. At every odd p with eQ+1<p≤n+1, take b=−ea modulo p, so that the repeated block increment vanishes. For e>1, relative to the last repeat endpoint, the positions in the periodic section have offsets among 0,2a,…,2(e−1)a because all repeats share that endpoint modulo p. The first block differs by its extra high pulse at gap 0: its first position has offset 2ea, and subsequent positions before its endpoint have offsets 2a,…,2(e−1)a, in a possibly different order. Thus all positions are already represented by the trailing progression, which has only eQ+1<p points. For e=1, the first gap is low, all ordinary repeat increments vanish, and the single exceptional initial position contributes −2a relative to the last repeat endpoint. In that case use a separate choice when p=Q+2, if it is prime: this cannot occur for Q≥4 even. For larger odd primes p>Q+1 the trailing progression plus the initial position still has only Q+2<p points. Primes beyond n+1 cannot see enough positions to obstruct, and parity avoids 2. This proves the sharp modular bound for all e, including the extra initial pulse rather than silently dropping it.

For an independent finite replay of the inversion, enumerate every Q=4,8,16,32,64 and every m=2,…,Q−1. Reverse the Q+1 marked addresses and apply fast binary zeta in place. The result agrees sitewise with the arithmetic progression of high addresses and its initial toggle.
