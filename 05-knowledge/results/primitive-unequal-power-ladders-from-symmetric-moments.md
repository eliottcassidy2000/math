# Primitive unequal power ladders from symmetric moment seeds

For every degree **3 through 11, and also 13**, there are infinitely many primitive identities of k positive kth powers versus k−1 positive kth powers, with all 2k−1 bases distinct across both sides. The construction uses symmetric Prouhet–Tarry–Escott seeds, not consecutive bases or homothetic copies of one identity. It gives a uniform sufficient condition for additional degrees; degree 12 is not supplied by the seeds here.

## Break the symmetry only at the last read

Let A,B be disjoint sets of k−1 distinct integer offsets, each of size k−1. Require equality of the moments of degrees 0,…,k−2 and of degree k, and assume the common gcd of all offsets is one. The degree-(k−1) moments differ: otherwise Newton identities would make the two monic polynomials with roots A and B identical. Swap sides if needed so that
```
D = k (Σ_(b∈B) b^(k−1) − Σ_(a∈A) a^(k−1)) > 0.
```
The binomial expansion has just one noncancelling term:
```
Σ_(b∈B) (t+b)^k − Σ_(a∈A) (t+a)^k = D t.
```
Set c=Dv and t=D^(k−1) v^k with positive integer v. Then Dt=c^k, so append c to the A-side. For all sufficiently large v, every shifted base is above c and positive, and the shifted sets remain disjoint. The unmatched c changes with v, while every difference among the old shifted bases stays the same. Thus even without primitivity these are not merely different common dilations.

The chosen seeds have symmetric combined support A∪B. Any common divisor of the shifted bases divides all their differences, hence divides every 2a and 2b; it is at most two since the offsets have gcd one. If the offsets have mixed parity, even that divisor is impossible. If all offsets are odd, then t is even: D is even since k is even in the negation case, or the differing moment counts both signs in the internally symmetric case. Thus the shifted offsets are odd. The entire positive identity is primitive in both cases.

## Two parity rails of seeds

- If k is odd, take each of A and B closed under negation. All odd moments then vanish, including degree k. The positive offsets need to match even moments only through k−3.
- If k is even, take B=−A. All even moments agree, including degree k. The signed seed A need only have vanishing odd moments through k−3.

These are the standard even and odd symmetric ideal moment conditions, as in [Borwein–Lisoněk–Percival](https://www.daemonology.net/papers/pte.pdf). The conversion above retains the first unmatched moment as a linear lever in the center t; it does not claim the seed classifications are new. The degree-8 signed seed comes from their size-seven parametrization, and the seeds for degrees 10, 11 and 13 are from their table. The size-twelve seeds also have a broader parametric setting in [Choudhry–Wróblewski](https://hrj.episciences.org/161).

For odd k the table lists positive offsets only, so include both signs. For even k use the literal signed list and its negative.
```
k | A seed | B seed | D
3 | 1 | 2 | 18
4 | 1,2,-3 | −A | 144
5 | 4,7 | 1,8 | 14400
6 | 8,7,-1,-5,-9 | −A | 151200
7 | 1,11,12 | 4,9,13 | 8467200
8 | 7,-24,-33,50,38,13,-51 | −A | 782183001600
9 | 5,14,23,24 | 2,16,21,25 | 87178291200
10 | 98,82,58,34,-13,-16,-69,-75,-99 | −A | 303968253004416000
11 | 71,131,308,180,307 | 99,100,301,188,313 | 625599997396881002496000
13 | 35,47,94,121,146,148 | 22,61,86,127,140,151 | 10520685951309464426496000
```
Direct integer sums verify all the displayed moment equalities and constants. For instance k=5 permits the opposite-offset footprints of (4,7) and (1,8), whose square sums agree, giving D=14400 and t=c^5/14400. Taking c=60u also gives t=54000u^5, a much smaller starting subfamily with the same primitivity (there is a difference of one among retained offsets). The construction can similarly use the least c whose kth power is divisible by D, provided it is grown sufficiently.

**Scope:** this gives primitive positive k-versus-(k−1) families in the stated degrees, not a proof that every higher rung exists. The common reflection is a literal moment cancellation mechanism. It explains why relaxing consecutive positions gives a new degree of freedom rather than contradicting the [adjacent-block impossibility theorem](https://ems.press/journals/em/articles/13269). The seed condition is sufficient, not asserted necessary for arbitrary unequal power-sum identities.
