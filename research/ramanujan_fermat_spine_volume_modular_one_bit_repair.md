# The lost ternary volume branch has a sharp modular repair

The [two-to-one volume calculation](https://github.com/eliottcassidy2000/math/blob/21edbbbe47bf6de2339b875e0c462c187b9a8971/research/berggren-fermat-spine-volume-two-to-one-orientation-loss.md) leaves one branch bit on the Fermat spine t_s=2^(2^s), s≥1. One residue mod 7 supplies it; 7 is the smallest modulus that works even given arbitrarily many volume digits. There is also a genuinely different repair: mod 29 has odd period and cannot see that branch bit on its own, but paired with volume mod 9 it recovers the branch exactly.

## Limits and the exact period criterion

Let u=(t_s−1)/3 and W=4(1+3u)(2+3u)u². A read W mod 3^k, k≥1, leaves two candidate parent residues t mod 3^(k+1). These correspond to one odd and one even index class modulo T_k=2·3^(k−1). Restrict to the eventual cycle of the reading t_s mod M; let P be its length. Then:
* At k=1, this M-read recovers the branch exactly iff 2 divides P.
* At every k≥2, it recovers the branch exactly iff 2 divides P **or** 3 divides P.

Proof: each residue in the tail corresponds to one index class mod P. CRT says opposite branches can give the same reading iff their index representatives agree mod gcd(P,T_k). They have opposite parity. They also always differ mod 3 once k≥2: at k=2 the complete table of W modulo 9 is

    W           index pair mod 6
    2           2,3
    5           4,5
    8           1,0

The deeper tables project to that table. If 2 does not divide P, the extra reading cannot classify parity on its own. If neither 2 nor 3 divides P, every pair remains indistinguishable at every finite volume depth. Taking the inverse limit does not introduce a restriction: at any depth both CRT index classes occur, so each branch-lift has the same admissible external observations.

For a direct way to compute P, peel off the power of 2 in M; the t_s residue there eventually vanishes. For the odd part m of M write ord_m(2)=2^a h with h odd (h=1 allowed). After s≥a, powers 2^s in the exponent give P=ord_h(2), with ord_1(2)=1. One may combine multiple residue channels by taking the least common multiple of their periods. This is a genuine clock/overlap test, not a multiplication of marginal densities. Compare the older [signed period-6 clock](https://github.com/eliottcassidy2000/math/blob/f7665fbd514d250b87c7f5c38691ae2b52fe50b4/05-knowledge/results/collatz_mod6_20260917_pythagorean_semicircle.md): here the shared residues come from CRT of index classes, not from identifying its other geometric carriers.

## The small repairs and the orientation fence

For M≤6 all eventual periods are 1. Mod 7 the cycle is (4,2), of period 2. Mod 29 the tail from s=2 is (16,24,25), of period 3. Among moduli ≤29, it is the first with an odd period divisible by 3, by direct modular iteration. This is an example of a phase report that repairs the volume ambiguity without reading the missing bit by itself.

The cycle mod 7 also corrects the earlier [constant-residue fence](https://github.com/eliottcassidy2000/math/blob/4c77540562a29847131e9cd1865ed0d429769d1f/research/berggren-minus-three-twist-fermat-spine-cutoff.md): 4²≡2 mod 7. For Q(t)=3t⁴−16t³+30t²−32t+27, the colors of Q at 4 and 2 are opposite. Indeed Q(4)=123≡4 is square mod 7 and Q(2)=3 is nonsquare. A squarefree D divisible by 7 fails everywhere on the tail. Otherwise local splitting of DQ(t_s) at 7 demands D be square for odd s and nonsquare for even s. These are exactly the t≡4 and t≡7 mod 9 branches respectively. Thus for D=3, every ternary-split rung already passes the 7-test: the joint density remains 1/16, not an independent product or zero. For D=123 the joint density is 1/2, omitting its sparse even branch. The independent [consecutive-square proof](https://github.com/eliottcassidy2000/math/blob/4332e5ece17243c2e06548505bf3183f5df5013b/research/berggren-minus-three-twist-integral-spine-cutoff.md) still excludes every later rational point for fixed D=3.

Checks: replayed the first five volume precisions and found every opposite-branch index difference prime to 3; iterated t←t² modulo each M up to 5000 to find the eventual periods and the first odd-period repair. No claim about the rank distribution of fixed twists or Fermat primality.
