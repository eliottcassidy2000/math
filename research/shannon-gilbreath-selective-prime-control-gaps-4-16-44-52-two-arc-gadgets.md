# Selective prime control words for gaps 4,16,44,52: a two-triangular-chart gadget identity

2026-12-22. Extends [Erdős's cousin-prime delta-4 identity](https://github.com/eliottcassidy2000/math/blob/aa43f3ad6b88970d74d91350c8ed33229d53c88b/research/erdos-gilbreath-selective-prime-control-obstructions-cousin-prime-identity.md). A word in {-1,0,+1}^L is selectively obstructed at p when its normalized unit-acceleration sequence has a nonzero-residue lift at every smaller odd prime but no lift at p. All claims concern this necessary residue model, not actual prime occurrences.

## 1. Complete two-arc gadget identity

For prime p=3 mod4, m=(p+1)/2, prepend p-2 zeros. This forces initial rest at every q<=p in any nonzero-residue lift. Then take m plus signs, a fixed gadget w=(e_1,...,e_g), and m+s-1 minus signs, where s=sum e_i>=-1. Define J_i=sum_(l=1..i)(i-l+1)e_l and J=J_g. The position after the first run is T_m, after i gadget steps it is T_m+i m+J_i, and its final velocity after the gadget is m+s. The descending arc then has positions

    C - T_r, r=m+s-1,...,0,
    C=m²+(g+s)m+J+s(s-1)/2.

Under the affine normalization 8x+1, the two arcs give the positive and reflected quadratic residue sets (at q<p both are complete):

    R_q union (A - R_q),    A=8C+2,
    R_q={a²:a in F_q}.

The g-1 interior gadget positions contribute the extra marked points

    B_i=(p+2)²+4i(p+1)+8J_i,  1<=i<g.

At target p, the first arc contains all squares including zero, and the descending arc contains at least every nonzero square, because s>=-1. Expanding A,

    A=2p²+4(g+s+1)p+4(1+g+2J+s²).

Thus a FIXED gadget whose two-arc center vanishes mod p for infinitely many target primes must satisfy the integer identity

    1+g+2J+s²=0.

Conversely this identity makes A=2p(p+4j) where j=(g+s+1)/2 is a positive integer (parity follows from the identity). Since -1 is nonsquare at p, A=0 makes the union cover p, giving obstruction. The full control length is always **2p+2j-3**, independent of the internal gadget length and velocity separately.

For p>4g+5, selectivity forces p+4j to be prime: it is 3 mod4, and if composite has a prime factor q=3 mod4 smaller than p (because 4j<=4g+2<p). Such a q divides A, so the two arcs already cover all F_q. Conversely if p+4j is prime then no smaller odd q divides A. The two square sets with A!=0 miss at least (q-5)/4 residues, by the elementary quadratic character count in Erdős's note. Since there are only g-1 gadget marks, every q>4g+5 is automatically safe. Thus selectivity is precisely a prime-pair condition together with a FINITE list of residue tests on the actual gadget positions. This is a reusable exact gadget synthesis rule, not numerical matching.

## 2. Two different six-control gadgets give a gap-16 family

Take w=--+0++ (g=6,s=1,J=-4), hence j=4. The other gadget -0-+++ has the same g,s,J and j. These are not equivalent to the original j=1 cousin gadget; they have the identical two-arc reflected coefficient A=2p(p+16), but distinct five interior positions.

For the first gadget the J_i are -1,-3,-4,-5,-5,-4. Its interior marks are

    p²+8p,
    p²+12p-12,
    p²+16p-16,
    p²+20p-20,
    p²+24p-16.

At q=3,5,7,11,13,17,19,23 (all primes <=4g+5), check the R_q union with these five points, considering only p!=0 and p+16!=0 mod q. Both gadgets pass every allowed residue at q=3,11,13,17,19,23. Both require p mod5 in {1,3}. At mod7 the first permits {1,3,6}; the second {1,3,4}. Thus the palette of two gadgets works precisely when p,p+16 are prime, p=3 mod4, p>29, p mod5 in {1,3}, and p mod7 in {1,3,4,6}. (The prime pair condition already forces p=1 mod3.) Full selective control length **2p+5**.

Examples with first gadget: (31,47), (43,59), (211,227), (223,239), (463,479), (631,647). Examples using the second to cover the additionally allowed mod7=4: (151,167),(571,587),(823,839). Direct integrated target checks p=31 and p=151 covered every target residue; smaller-prime admissibility follows from the exact finite table and large-q argument.

## 3. Two further fixed gadgets, gaps 44 and 52

A deterministic length-at-most-24 search, restricting first gadget sign not +, final sign not -, and s>=-1, gives four distinct selectively admissible j values: 1,4,11,13. The minimal gadget lengths within this specified two-arc construction are 2,6,19,22 respectively. In particular:

    j=11, w=000+-----++++0000++, g=19, s=2, L=2p+19.
    j=13, w=-----++++00000++++--++, g=22, s=3, L=2p+23.

For each, prime condition is p,p+4j prime, p=3 mod4, p>4g+5. The additional exact allowed residues (only primes where the allowed set differs from excluding 0 and -4j) are:
j=11: [{"q":5,"allow":[4]},{"q":7,"allow":[4]},{"q":11,"allow":[2,3,9]},{"q":13,"allow":[2,3,5,6]},{"q":17,"allow":[1,2,3,5,8,10,11,15,16]},{"q":19,"allow":[1,2,3,4,5,6,7,8,9,10,11,12,15,16,17,18]},{"q":23,"allow":[1,3,4,5,6,7,8,9,10,11,12,13,14,16,17,18,19,20,21,22]}]
j=13: [{"q":5,"allow":[1]},{"q":7,"allow":[1]},{"q":11,"allow":[1,4,8,10]},{"q":13,"allow":[1,5,8]},{"q":17,"allow":[1,3,4,6,7,8,10,11,12,13]},{"q":19,"allow":[1,2,3,4,6,7,9,10,12,14,15,16,17]},{"q":23,"allow":[1,2,3,4,5,6,8,9,10,11,12,13,14,15,16,18,19,20,21,22]}]
All other primes up to 4g+5 pass every nonzero p with p+4j nonzero mod q; all higher q are automatic. There is no claim these are the only useful gadgets of arbitrary size or shape.

Examples of actual selectively obstructed primes from these filters: gap44 (103079,103123), (161879,161923), (168599,168643); gap52 (37591,37643), (43051,43103), (204751,204803). These prime pairs were tested by a sieve through 2,000,000. Direct literal integration at p=103079,37591 gives target coverage exactly p in 206177 and 75205 controls respectively. The exact smaller-prime filters establish selectivity without individually checking all those smaller fields. The gap52 endpoint 37643 is the prime already marked in the Pell relay archive; the equality is a numerical echo not a proof the Pell digit and control word identify.

All these finite local filters have nonempty allowed classes, so CRT supplies a class of potential p and p+4j with no local obstruction. Under Dickson/prime tuples there would be infinitely many such pairs per surviving CRT class. No infinitude is claimed unconditionally.

## 4. Reproducible finite gadget search

For each p mod3=1,2, put m=(p+1)/2 in F3, relative x=T_m,v=m. The initial complete triangular run visits relative residues {0,1}, hence throughout the gadget the relative residue 2 is forbidden at mod3. DFS over controls -1,0,+1, update v←v+e, x←x+v, and prune x=2. Keep actual integer s,J updated by s←s+e, J←J+s. At every depth <=24 test first/last normalization, s>=-1, 1+g+2J+s²=0 and p+4j!=0 mod3. Deduplicate by literal gadget w. For each survivor, each odd q<=4g+5 and each residue p in F_q^* excluding -4j, compute A and the exact set R_q ∪(A-R_q)∪{B_i}. Reject gadget if no p-residue avoids full coverage at some q. This process visited 29,721 distinct candidate gadgets passing the preliminary conditions and yielded counts 1,3,204,1346 successful gadgets for j=1,4,11,13 respectively. The mod3 pruning is necessary because the initial plus run already visits its complete triangular image.

This extends the earlier cousin-prime theorem to a genuine explicit family of separated prime-pair offsets. It is not a solution of general selective minima or Gilbreath.

Three fresh archive parallels:
- [Pell relay low-layer GCD at 37643](https://github.com/eliottcassidy2000/math/commit/8b54ded7080d1b986d39f7b631a6f09197c20dd7) is the unrelated occurrence of the same prime; its actual marked bank proof keeps the number, as we keep the complete gadget parameter rather than its apparent triangular shape.
- [Erdős #52 near-quadratic products from a small prime boundary](https://github.com/eliottcassidy2000/math/commit/180f731debb50b41fcc2221ed120af50c821ef48) uses a signed boundary to preserve actual supports; our new gap52 word similarly uses signed boundary data, not merely the count of pulses. The problem number echo is separate from the theorem.
- [July wide-birth triangular continuation/shear delay](https://github.com/eliottcassidy2000/math/commit/e364bf39845edb368b50db197c23126409e1e7c6) separates a sheared sequence from its unsheared triangular endpoints; here the interior gadget has exactly one scalar integrated-delay obstruction and preserves two actual quadratic charts.

Next: extend beyond the two-arc gadget family, especially target p=1 mod4 where two complementary square sets no longer cover the field, and seek a uniform selective construction not depending on prime-pair existence.
