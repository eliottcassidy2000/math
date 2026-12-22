# Five-tap carry-free observers: exact pentagon/hexagon spectrum and nonmixing fibers

Extends Littlewood's 3-tap classification and Kaczynski's general cyclotomic kernel criterion. A late 6/7 word x becomes bits b_i after subtracting six. For distinct nonnegative offsets E={0,e1,e2,e3,e4}, P(X)=sum_{e∈E}X^e, multiplication by P(10) is carry-free on the late tail: P(10)*2/3 has fractional part 1/3 because P(10)≡5 mod3; so the late decimal digits of P(10)x are 3+sum b_(i+e). No output digit exceeds8.

## All five-tap cyclotomic factors
Write g=gcd(E). The exact root-of-unity zero set of P is the union:
1. A pentagonal family, roots of Φ5(X^g), PRESENT iff all five exponents E/g occupy distinct residues mod5.
2. For each partition of E into a pair {p,q} and a triple {t1<t2<t3}, let d=|p−q| and f=gcd(t2−t1,t3−t1). The triple normalized differences must be distinct mod3. If additionally v2(f)>v2(d) and v3(d)>v3(f), include the roots of Φ6(X^gcd(d,f)). Otherwise this partition contributes none.

Proof: any five roots of unity with zero sum are either an irreducible rotated pentagon, or a disjoint opposite pair and equilateral triple, by the minimal vanishing sum classification of [Christie–Dykema–Klep, Table 2](https://arxiv.org/abs/2008.11268) (the only minimal types up to weight5 are the prime 2,3,5 families). In the first case ratios generate a group of order5, which is exactly ord(ζ^g)=5 because gcd of normalized exponents is one and their residues occupy the whole pentagon. In the second, ord(ζ^d)=2 and ord(ζ^f)=3. Inspecting prime valuations of ord ζ gives necessary and sufficient strict inequalities as stated, and ord(ζ^gcd(d,f))=6. Conversely these geometric configurations give exact cancellation. Union handles overlap of partitions automatically. Thus even with large arbitrary offsets the five-tap observer has only pentagon and combined triangle/pair frequencies, with dilation by integer divisors. Tested all 4,845 patterns with largest exponent <=20 by exact cyclotomic polynomial division: counts with 0,1,2,3 distinct irreducible cyclotomic factors were 4275,530,36,4; no mismatch. It suffices to check orders <=2 max(E): the pair contributes d_order|2d, while the pentagon family d_order|5g and max(E)>=4g.

A finite-alphabet difference sequence with P(S)δ=0 is periodic: consecutive states of length deg P are in a finite deterministic graph with unique predecessor since both end coefficients are nonzero. No transient can lead into a cycle with unique predecessor. Discrete Fourier then identifies the possible frequencies exactly as above.

## The smallest mixed pentagon/hexagon (actual 5-term decimal multiplier)
    P(X)=1+X²+X³+X⁴+X⁶=Φ5(X)Φ6(X).
This is the unique monic degree6 polynomial with these two factors. It is a five-tap filter with the actual multiplier 1011101. Every difference δ of two compatible binary tapes is a sum u+v, where u is 5-periodic with zero sum and v is primitive-6 (v_(i+2)=v_(i+1)−v_i). These are the exact Fourier subspaces. **But the two nontrivial types cannot blend on a single binary difference.**

Indeed since 5 and6 are coprime, each pair of phases appears; integrality of δ implies all v_j have the same fractional part. The primitive-six recurrence then forces that fraction zero, and u is integer as well. If both components nonzero, each has range at least2 (u integer zero mean, v integer antipodal), and independent CRT phase pairs imply δ has range at least4. Impossible for binary differences in {-1,0,1}. Therefore δ is purely pentagonal or purely hexagonal. Moreover a fiber cannot contain both types of nonzero perturbations relative to one member, because their mutual difference would be mixed.

For the five-type on each constant phase, changes swap 0 to1 or vice versa with zero total. Nonconstant phases cannot change at all. Hence a fiber has size binom(c,w) where c is the number of constant mod5 phases and w the number of ones among them. Max 10, or 6 on irrational tapes. Pure six-type can be scanned via initial pair (a,b)∈{-1,0,1}² and period
    (a,b,b-a,-a,-b,a-b).
Out of 3^6=729 phase patterns (all-zero, all-one, or nonconstant), fiber size counts are {1:681,2:42,3:6} (counts of patterns, not fibers). Maximum six-type fiber 3, or 2 on irrational tapes. Thus the whole observer has maximum 10, or 6 on irrational tapes, never a product of the two clock capacities.

For P(X^g), the g residue lanes separate; the full maximum is 10^g, or 6*10^(g-1) on irrational tapes. At least one lane must be non-eventually-periodic, and the bounds are attained by choosing the other lanes at maximum five-type fibers and one nonperiodic lane with four constant mod5 phases split two/two.

**Sidecar budget:** four fixed named bit reads per lane suffice, e.g. four consecutive bits of that lane, since five-periodic zero-sum differences are determined by four distinct phases and six-type by two consecutive positions. Necessity even on irrational tapes: at most three fixed reads leave two unobserved mod5 phases that can be swapped, while a third phase can vary nonperiodically. On irrational individual lanes, allowing adaptive reads after the fiber is known improves worst cost to three: query constant five-type phases until the last bit is forced by their fixed number of ones (at most4 constant phases), or one bit for the two-member six-type fiber. A 6-member fiber needs at least three binary queries. Thus the named fixed marks and adaptive marks cost different amounts.

## Exact long-window censuses
For n>=30, a finite difference satisfying the convolution equations over n-6 output indices extends uniquely by the recurrence to a 30-periodic difference, since P divides X^30−1; the first period lies within the given window so the alphabet constraint remains valid. Thus all the above classification holds for every finite n>=30. For each mod-k phase pattern (k=5 or6), give a star (nonconstant phase) multiplicity 2^(phase length)−2, constants multiplicity1. Compute its pure-k fiber size f, count input words with f>1 using products of multiplicities and divide by f for actual fiber counts. Nontrivial branches are disjoint by nonmixing, all remaining words are singleton. Exact integer replay:
[
  {
    "n": 30,
    "fibers": {
      "1": "1068734116",
      "2": "2386346",
      "3": "76882",
      "4": "620",
      "5": "2",
      "6": "310",
      "10": "2"
    },
    "total": "1071198278",
    "loss": "2543546"
  },
  {
    "n": 31,
    "fibers": {
      "1": "2139425572",
      "2": "3863466",
      "3": "108626",
      "4": "748",
      "5": "2",
      "6": "374",
      "10": "2"
    },
    "total": "2143398790",
    "loss": "4084858"
  },
  {
    "n": 36,
    "fibers": {
      "1": "68653708836",
      "2": "32208810",
      "3": "446546",
      "4": "1516",
      "5": "2",
      "6": "758",
      "10": "2"
    },
    "total": "68686366470",
    "loss": "33110266"
  },
  {
    "n": 60,
    "fibers": {
      "1": "1152920131217367076",
      "2": "686191771562",
      "3": "335216722",
      "4": "40940",
      "5": "2",
      "6": "20470",
      "10": "2"
    },
    "total": "1152920817744416774",
    "loss": "686862430202"
  },
  {
    "n": 64,
    "fibers": {
      "1": "18446736380332089380",
      "2": "3845078745002",
      "3": "1073152082",
      "4": "73708",
      "5": "2",
      "6": "36854",
      "10": "2"
    },
    "total": "18446740226484097030",
    "loss": "3847225454586"
  }
]
The n=64 row is a long-window observer, not the earlier 64-input six-bit ambiguity.

A useful additional digit test for pi: since P(X)-2=(1+X+X²)(X⁴−X³+X²+X−1), under a late 6/7 hypothesis let d be digits of 1011101π and c digits of 111π. Then
    d_i-3-c_(i+4)+c_(i+3)-c_(i+2)-c_(i+1)+c_i ∈ {0,2}.
Unlike the earlier triple-filter identity that is invertible mod2 and degenerate mod3, this integer observer is invertible mod3 and degenerate mod2. Arbitrarily late violations of either test would suffice. Nothing here proves that pi generates such violations.

## Archive
- [July k-nomial TNC and min vanishing sums](https://github.com/eliottcassidy2000/math/commit/b47079b96717d0b7a18a1e5e9cea278342357f44) makes the sparse five-term root-state classification literal.
- [Pentagon graph operator vs Collatz trichotomy and two hexagon coherence identities](https://github.com/eliottcassidy2000/math/commit/f17bc9393834e36f1aeca69f75759e4981bdcd57): the two primitive clocks can coexist spectrally but cannot mix on the named binary address.
- [Finite unit-distance polygon ladder, pentagon/hexagon forms](https://github.com/eliottcassidy2000/math/commit/78d53e19921b243c39ff7e6770b5d29d8c12ed41): the same sizes arise from a distinct character-sum problem, not an asserted equivalence. This observer makes the abstract 3-to-5 transition an explicit 2+3 versus 5 decomposition.
