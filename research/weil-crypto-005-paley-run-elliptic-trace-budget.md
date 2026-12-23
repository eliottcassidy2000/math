# Paley tournament runs: exact centered fourth-moment elliptic budget

Session 109/223, [pinned 000005 overview](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000005-pq-voprf/README.md). The power-residue motif motivates pure quadratic-character and elliptic-curve mathematics. No hidden-shift methods, cryptographic security analysis or implementation.

For an odd prime p write chi for the quadratic character on F_p, chi(0)=0, and S_h(x)=sum_{a=0}^{h-1} chi(x+a), 2<=h<=p. A monochromatic nonzero run of length R on the cyclic residue line produces R-h+1 translates with |S_h|=h when R>=h. For p=3 mod4 these are consecutive equal arrows relative to a Paley tournament vertex. Seeking an exact parallel to Andrica's loss of log, we use the Hasse bound on genuine elliptic traces. Stronger classical Burgess character-run bounds already exist; this is a transparent trace-accounting identity and a conditional transfer, not a new record of character sum estimates or a statement about primes in intervals.

## Exact fourth moment
M_2=sum_x S_h(x)²=ph-h² by the standard pair character equality sum_x chi((x+a)(x+b))=-1 for a!=b. Write M_4=sum S_h^4. Partition the ordered quadruple of indices by multiplicities:
 
M_4 = h(p-1)+3h(h-1)(p-2)-4h(h-1)
       +12 sum_(a,b<c distinct) [-1-chi((b-a)(c-a))]
       +24 sum_(a<b<c<d) [-1-A_p(a,b,c,d)].
 
Indeed type 4 gives p-1; type 2+2 gives p-2; type 3+1 is a pair sum; type 2+1+1 is a pair sum with x=-a omitted. For four distinct offsets let E be the smooth projective curve y²=(x+a)(x+b)(x+c)(x+d), and A_p=p+1-#E(F_p). The monic quartic has two rational points at infinity, so the affine character sum equals -1-A_p. Hasse gives |A_p|<=2sqrt p. For primary context see the character sum formulation of Hasse in [Dummit's course notes](https://dummit.cos.northeastern.edu/teaching_fa23_7359/7359_lecture_16_weil_conjectures_tate_module.pdf). The centered quadratic Q=(S_h²-h)² is nonnegative; its exact summed value is M_4-p h²+2h³. Every all-sign window contributes h²(h-1)². This spends only two rather than three leading Gaussian diagonal terms.

In particular all terms of type 2+1+1 are nonpositive, and the full off-diagonal sum is bounded above by (h)_4 (2sqrt p-1). Hence
 R <= h-1 + 2p/[h(h-1)] + 2h/(h-1)²
                + (2sqrt p-1)(h-2)(h-3)/[h(h-1)]
for h>=3 (and if R<h the inequality is immediate). Taking h approximately (4p)^(1/3) gives R<=2sqrt p + (3/2)4^(1/3)p^(1/3)+O(1). This is a log-free square-root analogue obtained from an honest local trace bound, weaker than Burgess.

## Actual weighted elliptic trace gate
For h>=4 let T_h= - average A_p(a,b,c,d) over all 4-subsets of [0,h-1]. In the above formula replace 2sqrt p by T_h, retaining the signed trace rather than an absolute bound. Thus a uniform T_h<=(2-delta)sqrt p for h=round((4p)^(1/3)), any fixed delta>0, would give R<2sqrt p for large p directly by the centered-moment method. Group by gaps r,s,t>0, r+s+t<h: the weight of the corresponding elliptic trace curve (0,r,r+s,r+s+t) is exactly h-r-s-t by translation invariance. Those are the three independent gap legs plus a common parent shift. The weighted average is over actual elliptic curves, not independent random signs or simply the j-invariant; twists matter.

The sharp power of the architecture is that off-diagonal traces already have square-root scale over the entire cyclic field, whereas for consecutive *prime* counts the analogous averaged fourth-moment estimate is the unproved arithmetic input. Hasse is not RH for the Riemann zeta function and cannot be substituted into the Andrica argument.

Exact finite replay: all 130 choices of odd prime p=5..47 and h=2..min(12,p), the direct M_2 and M_4 vs the multiplicity formula, 13724 four-distinct-offset trace checks, all pass. Includes both Paley tournament and Paley graph characteristics.

## Archive roots
- [Paley elliptic trace erased principal rows](https://github.com/eliottcassidy2000/math/blob/main/research/weil-paley-elliptic-three-erased-trace-rows-and-odd-unicycles.md): the four-point term is a physical named trace, the weighted sum here prices exactly those entries.
- [Fermat semilinear j-disc and 2-torsion](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/fermat_semilinear_cross_ratio_elliptic_j_exact_image_and_two_torsion_20261212.md): the cross ratio of the four-offset curve controls j, but its twist is part of the trace.
- [BSD dihedral ternary cross-ratio trace filter](https://github.com/eliottcassidy2000/math/blob/main/research/euler-bsd-dihedral-ternary-cross-ratio-trace-filter.md): three relative gap coordinates are an actual elliptic register, not only a coincidence of four vertices.
- The peer [Andrica optimized moment theorem](https://github.com/eliottcassidy2000/math/commit/ec0a30dcd504eef760f8d562c9ecc232b0c5e5d6) has the analogous interval-plateau logic but requires a prime-specific estimate.

No general Andrica, BSD, Fermat-prime or cryptographic claim.
