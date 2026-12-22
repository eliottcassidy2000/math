# The second noncrossing-hull correction counts exceptional triples

Extends [Riemann's fixed-defect first-order correction](https://github.com/eliottcassidy2000/math/blob/92b7963c6df65f50d8766a0d9288c5da2db321c1/research/riemann-gilbreath-noncrossing-cumulants-fixed-exceptional-block-correction.md), Parmenides's one-triple asymptotic, and [Lagrange's clean-bank noncrossing criterion](https://github.com/eliottcassidy2000/math/blob/74a34108046079edbd1217290f0875223d0ed404/research/lagrange-gilbreath-coarse-single-high-clean-banks-noncrossing-cumulants.md).

**Theorem.** Uniformly partition K cyclically labelled vertices into m pairs and a fixed list of larger labelled blocks b_1,...,b_t≥3. Put B=sum b_i, let J count the blocks of size three, and let K=2m+B tend to infinity at fixed pattern. The probability that the noncrossing hull is one block is

    e^(-1) [1+(B-5/2)/K+(B(B+1)/2-63/8-6J)/K^2+O_B(K^-3)].

The second-order coefficient distinguishes the number of exceptional triples, whereas the first-order term distinguishes only B. A single triple has the same second-order coefficient -63/8 as pure pairs, despite reversing the first correction. Two triples yield +9/8, but a single sextuple gives +105/8, with the same B=6. These are conditional fractions on the specified partition pattern; not all such patterns are minimal physical banks.

## Minimal intervals and exact joint inclusion-exclusion

The hull is one block iff no proper nonempty closed cyclic interval is a union of original blocks. Take inclusion-minimal closed intervals. Any two distinct such intervals are disjoint (for the bounded sizes below and K>12, an overlap would give a strictly smaller closed interval intersection). The only minimal obstructions relevant through K^-2 are:

* an adjacent pair (length 2);
* a consecutive exceptional triple (length 3);
* a crossing pair of chords on four consecutive sites (length 4);
* an irreducible matching on six consecutive sites (length 6, exactly four possible matchings).

The latter counts are the connected matching numbers 1,1,4 on 2,4,6 sites; direct enumeration checks them below. Any length-4 or length-6 pair-only interval that is not irreducible contains a proper closed linear subinterval, because its nontrivial noncrossing hull has an interval block or its complementary interval.

For r length-two, t length-four, u length-six, s length-three selected obstruction intervals, put P=r+2t+3u (specified pair blocks), D=2P+3s (length of occupied union), j=r+t+u+s (interval count). The exact number of placements is

    K (K-D+j-1)! / ((K-D)! r! t! u! s!)

when D≤K: choose the cyclic start, order the interval types and choose the j nonnegative gap lengths summing to K-D, then divide by j. The no-events term j=0 is one. Choices of irreducible local pairings contribute 4^u; choose and assign s of the J named triple blocks in (J)_s ways. The probability of the designated independent blocks is 2^P(m)_P 6^s/(K)_D, where the 6^s comes from the labelled triple factorials.

Cancellation of factorials gives the exact unsigned joint inclusion-exclusion term

    [4^u 6^s (J)_s/(r! t! u! s!)]
      * prod_(i=0)^(P-1)(K-B-2i) / prod_(i=1)^(D-j)(K-i).

It has order K^(-t-2u-2s), uniformly for fixed multiplicities. Its sign in the no-obstruction probability is (-1)^j. This is the convenience of minimal rather than all closed intervals: there are no overlapping events of these four types to correct separately.

## Second-order expansion and all contributions

Write x=3/2-B. The pure adjacent-pair term (t=u=s=0) has log corrections

    L1(r)=-r^2/2+x r,
    L2(r)=-r^3/2+(5/4-B) r^2+(-1/4+B-B^2/2) r.

Thus its order-two polynomial is L2+L1^2/2. Sum it against (-1)^r/r!. The normalized sums for r^0,r^1,r^2,r^3,r^4 are respectively 1,-1,0,1,1 (direct from falling factorial moments at -1). This yields the pure-pair second coefficient B(B-1)/2-7/8 and first coefficient B-3/2.

At t=1,u=s=0, the inverse-K term has log correction

    -r^2/2+(1/2-B)r+4-2B.

After signed summation, this subtracts 1/K and (7/2-B)/K^2, normalized by e^-1. The remaining second-order contributions are t=2 giving +1/2; u=1 giving -4; s=1 giving -6J. Adding all terms gives B(B+1)/2-63/8-6J.

## Remainder control

First remove all other minimal intervals. By taking the complement if necessary a closed interval can be found of length ≤K/2, and choosing a minimal one only decreases its length. A given interval with u paired blocks and a specified set of larger blocks totalling v vertices has probability binom(m,u)/binom(K,2u+v), summed over the finite choices of larger-block subset. For u≤3 the product with K is O_B(K^(1-u-v)); omitted shapes have either v≥4, or v≥3 and u≥1. Pure pair intervals omitted here have u≥4. For u≥4, use binom(K,2u+v)≥binom(2m,2u)≥binom(m,u)^2, and the inverse-binomial sum from 4 through m/2+O_B(1) is O_B(m^-4). Union bounding over K possible starts gives O_B(K^-3). Nonminimal closed two/four/six/triple intervals already contain one of the listed obstructions.

For the joint event inclusion-exclusion, take two consecutive Bonferroni truncations at j≈R=ceil(6 log K/log log K), so R=o(sqrt K). For j≤R+1 the product ratio, after removing K^(-t-2u-2s), is exp(O_B(j^2/K))≤2. Thus the omitted boundary term is at most 2(1+1+4+6J)^R/R!=O_B(K^-4). Terms with t+2u+2s≥3 sum to O_B(K^-3) by the factorial majorant. For the finitely many remaining (t,u,s) types, expand the products uniformly in r≤R, with a remainder bounded by O_B((1+r)^6/K^3) after including their initial K powers. Summation against 1/r! gives O_B(K^-3). Extending the polynomial sums to infinite r costs smaller error by the same factorial tail. This proves the stated uniform fixed-pattern asymptotic.

## Replay: local counts and numerical cross-check

```js
function count(n){
 let valid=0;
 function go(V,E){if(!V.length){for(let a=0;a<n;a++)for(let l=1;l<n;l++){
 let inside=x=>(x-a+n)%n<l;if(!E.some(([u,v])=>inside(u)!==inside(v)))return}
 valid++;return}
 for(let i=1;i<V.length;i++)go(V.filter((_,j)=>j!==0&&j!==i),[...E,[V[0],V[i]]])}
 go(Array.from({length:n},(_,i)=>i),[]);return valid
}
if([2,4,6].map(count).join()!=="1,1,4")throw Error("local");
function smallObstructionProbability(K,B,J){
 let sum=0,R=30,f=[1];for(let i=1;i<=R;i++)f.push(f.at(-1)*i);
 for(let r=0;r<=R;r++)for(let t=0;t<=R-r;t++)for(let u=0;u<=R-r-t;u++)for(let s=0;s<=Math.min(J,R-r-t-u);s++){
 let P=r+2*t+3*u,Q=r+3*t+5*u+2*s,D=2*P+3*s,j=r+t+u+s;
 if(D>K||2*P>K-B)continue;
 let v=4**u*6**s/(f[r]*f[t]*f[u]*f[s]);for(let k=0;k<s;k++)v*=J-k;
 for(let k=0;k<P;k++)v*=(K-B-2*k)/(K-k-1);
 for(let k=P+1;k<=Q;k++)v/=K-k;
 sum+=(j%2?-1:1)*v;
 }return sum
}
for(let [B,J] of [[0,0],[3,1],[4,0],[6,2],[6,0]]){
 let K=5000+(B%2),q=smallObstructionProbability(K,B,J);
 console.log(B,J,K*K*(Math.E*q-1-(B-2.5)/K),B*(B+1)/2-63/8-6*J)
}
```
These numerical comparisons concern the small-obstruction union, not an exact finite hull count; the theorem's remainder controls the other intervals. Independently, the exact pure-pair connected-matching recurrence at K=5000 gives normalized second residual -7.8870674 approaching -7.875. The first few values are 1,1,4,27,248,2830,38232,593859,10401712,202601898 as in Lagrange's table.

## Three archive transfers

- [March S46e Pfaffian/Betti and cycle-overlap fingerprint](https://github.com/eliottcassidy2000/math/commit/18d2ece26c8762a7d0b4e2031d56dc3d69304a68) distinguishes cycle overlap from individual cycle totals. Here only the four irreducible six-site matchings contribute independently, rather than all fifteen six-site pairings; minimal closed intervals have exact disjointness.
- [June A088368 noncrossing-list diagonal correction](https://github.com/eliottcassidy2000/math/commit/77500ddd5c1be8e8aa2f5028c89ece3f9fac1add) cautions that short rows can overshoot their eventual limit. Here the signed factorial expansion supplies a rigorous coefficient rather than identifying it from small connected-chord counts.
- [December disjoint full Gilbreath ancestor cones and colored noncrossing witnesses](https://github.com/eliottcassidy2000/math/commit/727671182a41e72afeacbe570b2cc897fadf676f) keeps the interval hull of overlapping required cones. Our minimal closed interval events turn that support-intersection observation into the exact nonoverlap condition needed for joint inclusion-exclusion.

The fixed-short-ledger atlas directed the use of the exact interval types and their physical endpoints. This is a latent partition asymptotic, not a consecutive-prime apex or infinite-wall theorem.
