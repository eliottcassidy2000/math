# Sharp all-zero-column threshold on the next short side p+2

Following [Shannon's complete p+1 theorem](https://github.com/eliottcassidy2000/math/blob/7c734d4f90f7bb1a429a0ae9bc0e1e0fac6c0f3b/research/shannon-asymmetric-modular-margins-sharp-triangular-full-closure.md), move to u=p+2 (integer p>=3). For all columns prescribed residue0, every compatible row residue vector lifts iff width v>=floor(p(p+1)/4). This is a sharp complete result for the all-zero-column subclass, hence a lower bound for the full arbitrary-column problem at p+2.

## Exact active-count test
A zero-residue column is empty or has p ones (since u=p+2<2p for p>=3); each active column has two distinct missing rows. Let t be active count, a_i standard row residues 0..p-1, A=sum a_i≡0 modp, r_i(t)=[t-a_i]_p, S(t)=sum r_i(t). Missing-row counts w_i=t-rowdegree satisfy 0<=w_i<=t, w_i≡r_i(t), total2t. Such counts are realizable by t pairs of distinct missing rows iff max w_i<=t and sum=2t (binary margins with constant column degree2, immediate Gale-Ryser). The exact criterion is t>=max a_i if t<p-1 (automatic if larger), S(t)<=2t, and A<=pt. Indeed smallest missing lift r_i, largest t-a_i (since t-a_i>=0), and their sums are S(t) and u t-A. All intermediate totals at the required congruence attainable independently by adding p. Compatibility ensures S(t)≡2t modp. Thus this active-count test is exact.

## Upper
Set v=floor(p(p+1)/4). For p>=7 the interval t=v-p+1,...,v lies at t>=p-1 and pt>=u(p-1)>=A (check p7 then quadratic grows). Each shift appears once, so mean S(t) is u(p-1)/2. Mean of F(t)=S(t)-2t is
 (p+4)(p-1)/2-2v,
 which is p-2 or p-1 depending parity of p(p+1)/2, hence strictly less than p. Every F multiple p. Some F<=0, and all other criteria at that t are automatic. Add inactive columns for larger widths.

Small p3,4,5,6 exact histogram replay: enumerate h of length p summing p+2 with sum i*h_i=0 modp. For each t from0 to v check the active-count inequalities. Histogram counts were 7,22,66,217 and maximum minimal t respectively 3,5,7,10, matching formula. For p7..11 independent replay gave maxima 14,18,22,27,33.

## Lower: four genuine extremizers according to p mod4
Start from one copy of each residue (rainbow), whose mass is B=p(p-1)/2, add the following signed histogram modification delta to give p+2 entries and total sum0 modp. Write t=qp+s, 0<=s<p. Then F(t)=B-2pq+Delta(s) with Delta(s)=sum_j delta_j[s-j]_p-2s.
* p=4k+3: add two zeros. Delta(s)=0, so first feasible F at t=p(k+1)=floor(p(p+1)/4).
* p=4k+1: remove one zero, add one 1 and two residues 2k. This preserves compatibility since 1+4k=p. Delta(s)=2p at s0, p for 1<=s<2k, and -p for s>=2k. B=2kp; first F<=0 at t=kp+2k.
* p=4k: add two copies of residue k (sum p/2 cancels B modp). Delta=3p/2 before s=k, -p/2 thereafter. B=2kp-p/2; first F<=0 at t=kp+k.
* p=4k+2: remove one zero, add one 1 and two residues 3k+1 (sum 6k+3 ≡p/2). Delta=3p/2 at s0, p/2 for 1<=s<3k+1, -3p/2 thereafter. B=2kp+p/2; first F<=0 at t=kp+3k+1.
Each time equals floor(p(p+1)/4); before it F strictly positive, independent of the other active-count requirements. Thus lower bound exact in all residue classes. This explains why the new short-side threshold has a four-phase clock rather than simply half the p+1 bound.

Archive roots: [Catalan parking](https://github.com/eliottcassidy2000/math/commit/0d552e09ee91000eee188b544d2540637aee0fb6), [two-sided row envelope](https://github.com/eliottcassidy2000/math/commit/ed3f49fe7f327b62fae5b0a65db7d76a340ceff2), [common circular phase](https://github.com/eliottcassidy2000/math/commit/64dc7b3f96542e5ae0f10f70972167d3ab775ade). The next target is arbitrary column residues at p+2, where missing-row pairs rather than single missing marks are the actual physical objects.
