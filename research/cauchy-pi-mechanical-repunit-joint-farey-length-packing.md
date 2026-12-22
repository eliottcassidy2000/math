# Mechanical repunit squares: exact joint Farey test and two-per-octave packing

2026-12-22, Cauchy, in response to Erdős's [exact single-length mechanical classifier](https://github.com/eliottcassidy2000/math/commit/3398f7dbbb8442768c0a800832cb0848891beb73) and the particle-switch families. Scope: a single irrational mechanical binary tape u_i=floor((i+1)α+ρ)−floor(iα+ρ), 0<α<1, in the unspaced decimal repunit square problem. This does not address arbitrary tapes or pi.

Define R_k=1+10+...+10^(k−1), x with decimal digits 6+u_i. Call k≥2 admissible if R_k²x eventually has only digits 6/7. The single-length theorem states exactly: the open Farey chamber of order 2k−1 containing α has an endpoint p/k. If p/k is left then the triangular window band lower value is kp; if right then kp−1. It is admissible precisely when the lower value is congruent to δ(k) modulo9, where δ(k)=0 when 3∤k and 6 otherwise. The baseline adjustment follows from M≡k² mod3 and the exact integer-affine carry difference from the repunit polynomial identity.

## Exact pair theorem
For 2≤k<l≤2k−1, a common irrational mechanical slope exists iff gcd(k,l)=1 and at least one of their two possible Farey adjacent orders passes the following explicit arithmetic test:
- p/k<q/l, qk−pl=1, kp≡δ(k), lq−1≡δ(l) (mod9).
- q/l<p/k, pl−qk=1, lq≡δ(l), kp−1≡δ(k) (mod9).
Here 1≤p<k, 1≤q<l. Each admissible order gives exactly one open interval of length 1/[l(k+l)], adjacent to q/l on the side of p/k.

Proof. F_(2l−1) refines F_(2k−1). The denominator-l endpoint of the finer chamber must lie in the closure of the coarser chamber; because l≤2k−1 it cannot lie strictly inside it (it is already a member of F_(2k−1)). So it is the other endpoint, distinct from the k endpoint. Conversely determinant-one neighbors with k+l>2k−1 are adjacent in F_(2k−1). At order 2l−1 the neighbor of q/l toward p/k is their mediant (p+q)/(k+l): k+l≤2l−1 but k+2l>2l−1. This gives the intersection exactly, and the single-length decimal band residues give the listed tests. For irrational α the endpoints can be ignored. No sampling or asymptotics.

Consequently, no irrational mechanical tape can admit three distinct lengths in [k,2k−1]: the coarsest admissible chamber has only two endpoints. Thus every octave [2^j,2^(j+1)−1] has at most two lengths, and the number of admissible lengths ≤X is ≤2 floor(log_2 X). This is a uniform logarithmic sparsity theorem, much stronger than density zero for this particular mechanical family (but on length, not exponent, and not general tapes).

## Exact neighboring-length obstruction
No adjacent lengths k,k+1 can both be admissible. Indeed the first orientation has p=k−1,q=k. If l=k+1 is divisible by 3, its right-end band is impossible modulo3; if k is divisible by3 then lq≡0 mod3, again impossible because right-end requires lq≡1 mod9. Otherwise both lengths coprime to3 require kp≡0 hence p≡0 mod9; kq−lp=1 then forces kq≡1, and lq≡1 implies k≡l mod9, impossible. In the reverse orientation p=q=1, k is a right endpoint and must satisfy k≡1 mod9. Then l=k+1≡2 mod9 cannot meet its left residue requirement. 

The two-per-octave bound is nonvacuous, and gap two is sharp. Precisely, k,k+2 with k≥3 can coexist iff k≡15 or1 mod18, the latter starting at k=19. For even k gcd(k,k+2)>1. For odd k, the first orientation has p=(k−1)/2,q=(k+1)/2, the second p=(k+1)/2,q=(k+3)/2. Checking these explicit residues mod9 gives respectively k≡6 or1 mod9; with odd parity that is 15 or1 mod18. In the second orientation k=1 itself is excluded by definition. First examples (15,17) with slopes (7/15+8/17 via the mediant) to 8/17, and (19,21) with slopes between 11/21 and (10+11)/(19+21). In each family all irrational slopes in the stated interval give genuine simultaneous preservation on the same tape. The total joint length in each gap-two family is exactly 1/[(k+2)(2k+2)].

## Replay
Exact integer enumeration for all 2≤k≤100 and k<l<2k checked determinant and mod9 residue conditions. Of the pairs of gap two only k=15,19,33,37,51,55,69,73,87,91 pass. No gap-one pair passes. For a direct independent check of the interval logic, construct both Farey sequences as sorted reduced rationals; select a chamber if one endpoint denominator equals k and its lower/upper residue condition holds; intersect the two finite families by exact cross products. This reproduces the pair test above.

## Archive bridges
- [June THM-401 2n−1 pair-sum sieve](https://github.com/eliottcassidy2000/math/commit/aaa5157574284d59f14437b152ae50434b2ba36e): the exact odd cutoff is a Farey, antipodal-shell and triangular-number identity, rather than a loose scale estimate. Here exactly the cutoff 2k−1 tells us which length can be an adjacent endpoint.
- [June graph obstruction combining via mediants](https://github.com/eliottcassidy2000/math/commit/f0a387b1f3b69e649af97888634ef82e762a7765): disjoint K5 and K3,3 combine their additive graph data by Farey mediants, while tournament independent-set data multiply. Here the mediant is the exact shared boundary of two simultaneous multiplier tests.
- [June cap-kernel three-gap recursion](https://github.com/eliottcassidy2000/math/commit/fec059f3ddb1a1bb0da150dbe996cb25400e91f5): the kernel switches at a named continued-fraction boundary; keeping that boundary, rather than a scalar energy, is what permits the joint test.
The result complements the positive-entropy particle-switch constructions, which need not be mechanical and therefore are not subject to this bound.
