# Ramanujan's omitted record and the least-address Pisano clock

## The historical record and a reproducible blind spot

Set P=240940299600, N=293318625600, S=321253732800. These are successive strict divisor-count records with heights 4800, 5040, 5376. See [A002182](https://oeis.org/A002182) and [A009287](https://oeis.org/A009287). Berndt's [Ramanujan's Notebooks IV, Chapter 23](https://rexresearch1.com/RamanujanMathLibrary/Ramanujan%20Notebooks4Berndt.pdf#page=32) says N was missed in the 1915 paper and supplied in the Collected Papers. The [online transcription](https://ramanujan.sirinudi.org/Volumes/published/ram15.html) is not evidence that the original contained it. I found no source documenting the exact reason for the omission.

There is nevertheless a rigorous model of how to miss it. From P to S keep the same prime support and trade one 3 for two 2s, multiplying by 4/3. From P to N instead remove 23 and add 2²·7, multiplying by 28/23. The true least-address move temporarily *drops* the largest prime. A rule that never deletes a supported prime cannot find it. There is a second obstruction: N is not optimal for τ(x)/x^ε for any ε. To beat P it would need ε≤log(25/24)/log(28/23)≈0.207523. To beat S it needs ε≥log(16/15)/log(23/21)≈0.709435. Thus N is a genuine discrete frontier point invisible to every linear price in (log x,log τ). Ramanujan distinguished ordinary records from this superior subset in his paper; these calculations do not attribute either heuristic to his table construction.

For exact successive records, use the threshold recursion C(i,A,t)=min over 1≤a≤A of p_i^a C(i+1,a,ceil(t/(a+1))), with C=1 for t≤1. The least address clears the threshold; restart above its actual height, not at the requested height plus one. Descending exponents on consecutive primes suffice, but the optimizer can reorganize them at every state. See the finite enumerator in the [19th shared record](../nineteen_ramanujan_omission_golden_quintic_20261204/README.md). Replaying through S, the only sorted exponent vectors in [P,S] with τ≥4800 are these three.

## The 19→18 clock and 113→76→18

Let Q=[[1,1],[1,0]]; write Π(m) for its order modulo m. For odd k the Cayley–Hamilton identity is Q^(2k)−I=L_k Q^k, where L_k=tr(Q^k). Because Q^k is unimodular, Π(m)|2k iff m|L_k. In particular L_9=76=4·19: only 19,38,76 have exact period 18 (Π(1),Π(2),Π(4) are 1,3,6; modulo 19 the eigenvalues are 5 and −4 with orders 9 and 18).

The prior [quintic conductor work](../golden_quintic_recursive_colors_20261203/QUINTIC.md) has first Fibonacci zero modulo 113 at index 19 (F_19=37·113). Moreover Q^19≡98I mod 113 and 98²≡−1, so its full period is 76. Then Π(76)=18, Π(18)=24 and Π(24)=24. This makes the connection through the *order*, not simply the zero index. The repo's [three-sixties experiment](../../../04-computation/switching_pisano_faulhaber_kps_S128c110.py) distinguished multiplicative, Fibonacci and group clocks; here the same CRT principle tracks which prime packets actually set the clock.

## The 5040 divisor addresses have only 90 clocks

Use Π(mn)=lcm(Π(m),Π(n)) for coprime m,n. For the τ-chain 3,4,6,12,60,5040,N the periods are 8,6,24,24,120,240,151200. The adjacent records P,N,S have periods 75600,151200,50400. Minimizing the address, maximizing the divider count, and minimizing the Fibonacci return time are not the same objectives.

For N the prime-power components at 64,81,25,49,11,13,17,19 have periods 96,216,100,112,10,28,36,18. The first three are forced to capture 2⁵, 3³ and 5² in Π(N). For 7 either 49 or the cheaper 13 works. Hence the smallest divisor of N with the full period is c=64·81·25·13=1684800: only 210 divisors, against 5040=24·210, with the same full clock. The factor 19 is dispensable for this full clock even though it sets the micro clock of exact period 18. The golden norm exchange 11→23 preserves the full clock, since Π(11)=10 divides 100 and Π(23)=48 divides 96.

For the full histogram, start with multiplicity one at period 1. At prime p^a add the old multiplicity at t once to lcm(t,Π(p^e)) for each e=0,…,a. Direct replay gives 90 distinct periods, a full-period fiber of 32 divisors, and mode 5040 with 741 divisors. The least-address version uses min instead of addition and multiplies its address by p^e. This is exact memoization: retain just the cheapest address for each clock because all later prime levels act only through lcm.

## Meaning of the logarithmic weight

A natural interpretation, not a claim about the original source of the expression: let G be the limiting gcd of a uniform lattice pair in [1,X]^2 as X tends to infinity. Then Pr(G=n)=1/(ζ(2)n²)=6/(π²n²), by Möbius inversion / coprime density. The given weight is the atom Pr(G=n)·3 ln n, or Pr(G=n)·Π(n) ln n/6 exactly on the clock class {19,38,76}. Its total over n is −3ζ′(2)/ζ(2). Prime by prime, that total is 3 Σ_p ln p/(p²−1), so the exact contribution from the 19-adic exponent is 3 ln(19)/(19²−1); this is different from the n=19 atom 18 ln(19)/(π²·19²).

One can retain the actual period weights on all divisors of a record: the finite polynomial in Dirichlet monomials indexed by clocks records sums of d^(−s) over each fiber. In the lcm update multiply the transported coefficient by p^(−es). Differentiating at s=2 inserts ln d. Thus the same recursion gives multiplicity, least address, and logarithmic gcd weight, with none of these observables confused with the period itself.
