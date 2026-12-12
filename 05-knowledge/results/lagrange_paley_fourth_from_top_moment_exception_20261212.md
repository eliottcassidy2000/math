# Paley(11) is the only fourth-from-top complementary moment exception

2026-12-12. [Hardy's finite census](hardy_fixed_paley_apex_exact_quadrature_all_moments_through_27_20261212.md) and [Selberg's signed-root test](https://app.slack.com/archives/C0CR5PHT4LR/p1797101112106069) supply the first cases. **At every arc-transitive tournament order n≥11, with L=(n+1)/2, the minimum number of complementary masks for the first L−4 Hamilton-path moments is 2(L−3)=n−5, except at n=11 where it is 4.** Unequal positive pair weights are allowed, with equal weights within each pair. The pure binomial-level statement on all odd n≥9 has exceptions n=9 and 11, with respective minima 2 and 4. This is a fixed-wing criterion, not a universal cross-moment bank.

## The signed quintic

For an arc-transitive core, the one-apex Hamilton-path count has the form constant plus a nonzero multiple of k(n−k), where k is the number of plus contacts. Indeed, paths with the apex at an end contribute a constant by vertex transitivity. For an internal apex, the ordered endpoint pairs of the two nonempty core paths have two possible arc types. Each type occurs equally often across any cut of a regular tournament: the difference between the two directed cut sizes is its sum of score imbalances, zero. Each is therefore k(n−k)/2. The total coefficient is positive because one can split a core Hamilton path into two nonempty paths. A tournament has a Hamilton path by insertion induction.

The L levels are t_j=j(j+1)/2 (an affine transform of the count) for 0≤j<L. Their fair weights w_j are proportional to binom(2L−1,L−1−j). Set P(t)=∏(t−t_j). The changes preserving moments 0 through L−4 have the form q(t_j)/P′(t_j) with deg q≤2: the Lagrange leading coefficient identity gives the three dimensions, and the moment matrix has rank L−3. The product
`|P′(t_j)|=2^{−(L−1)}(L−1−j)!(L+j)!/(2j+1)`
makes w_j |P′(t_j)| proportional to 1/(2j+1). Thus the new weight divided by w_j is, on u_j=(−1)^j(2j+1), a polynomial of the form 1+u_j Q(u_j²), deg Q≤2, with the global sign and units absorbed into Q.

Five canceled levels would be five distinct odd roots with sum zero, impossible. Four cancellations require degree five; the roots are four odd grid nodes and the fifth root e, which equals minus their sum and is even. The missing quadratic term says their five cubes sum to zero, by Newton's identities. Since odd cubes agree with odd numbers mod 8, e is divisible by 8. Conversely any such five-root configuration with nonzero constant works exactly when the monic product R satisfies R(u)/R(0)≥0 at every grid node. We now prove that this *positivity* test bounds the initial infinite search.

## Positivity forces n≤119

The signed nodes, in increasing order, form one grid of step 4; after reflection they are still a grid of step 4 in one odd class mod 4. Reflect the entire configuration if necessary so the monic quintic R has R(0)>0. Let its five roots be r_1<⋯<r_5. Its negative intervals are (−∞,r_1), (r_2,r_3), and (r_4,r_5), none of which may contain a grid node. If e=r_1, the other roots are two adjacent grid pairs. Their centers lie in the same odd residue mod 4, so the four odd roots sum to 4 mod 8, impossible since their sum is −e. Thus r_1=c is an odd root and must be the minimum grid node. In particular |c|≥n−2. The other roots form one adjacent odd pair and one mixed pair {b,e}.

**If e lies inside the grid interval:** put A equal to the center of the odd pair, B=(b+e)/2, δ=b−e. Since the mixed open interval contains no grid node, |δ|=1 or 3. The five roots are c, A−2, A+2, B−δ/2, B+δ/2. The zero sum and zero cube sum give
```
M=2A, N=2B, S=M+N=−c, d=δ²−16 ∈ {−15,−7}
S(M²+3MN+N²) = 16S + d N.
```
So k=dN/S is integral, and |k|≤45 because |N|≤2n and |S|≥n−2. Substitution of N=kS/d gives
`S²(d²+kd−k²)=d²(16+k)`.
The bracket is a nonzero integer since its rational ratio k/d cannot solve 1+v−v²=0. Hence S²≤225·61=13,725, so |S|≤117 and n≤119.

**If e lies outside:** it cannot be left of the smallest root c, so it is above the largest grid node. Then its paired odd root b is that largest grid node. Write c=h−D, b=h+D with h=±1 and D=n−1. The other pair has center A and e=−2(A+h). The cube equation gives `D²=1+4A²+h A³`, while the exterior condition implies D≤2|A|+3 and A<0 for n≥9. If h=1 then D>1 forces |A|≤3. If h=−1, writing m=|A|, the two equations force m³≤12m+8, hence m≤3 as well. Thus D≤9, so n≤10 in this case.

## Exact finite closure

For odd n=9,…,119, enumerate three signed nodes a,b,c with sum s and cube sum T. An eligible fourth root z satisfies `3s z²+3s²z+s³−T=0`; s is odd and nonzero. The replay checks both roots, rejects any off-grid root and any duplicate enumeration, and evaluates the signs of the five linear factors on every surviving node. Of 521,850 triples and 574 resulting nonzero-constant quartets summed over the grids, only n=9 and n=11 admit a nonnegative law with four canceled levels. Both use roots (1,5,−7,9,−8), leaving signed levels {−3} and {−3,−11}, respectively. More than four cancellations were ruled out. If four cannot be canceled, at least L−3 levels are needed, and the affine moment-space bound attains L−3. Each level is implemented by one complementary pair.

## Archive echoes

The cutoff 119 also appears as an explicit exception to the old 13-term icosahedral [Pollock prediction](pollock_via_additive_basis_dp_kps3.out). That is only a numerical echo: here 119 is a sufficient finite search cap, not a quadrature exception. Fermat's 1,359 [named-wrap pair checks](fermat_zeckendorf_named_wrap_recovery_at_activity_two_20261212.md) also match the uniform-L count in the [older Lonely Runner dual-pair controls](continuing1_20260906_lrc_dual_pair.out), with no identification of the two inventories.

## Replay (all discriminants and products of small integers are exactly represented)

```js
function solutions(L){
 const U=Array.from({length:L},(_,i)=>(2*i+1)*(-1)**i),I=new Map(U.map((u,i)=>[u,i]));let ret=[],all=[];
 for(let i=0;i<L;i++)for(let j=i+1;j<L;j++)for(let k=j+1;k<L;k++){
 const a=U[i],b=U[j],c=U[k],s=a+b+c,T=a**3+b**3+c**3;
 const D=9*s**4-12*s*(s**3-T);
 if(D<0)continue;
 const z=Math.sqrt(D);if(!Number.isInteger(z))continue;
 for(const d of new Set([(-3*s*s+z)/(6*s),(-3*s*s-z)/(6*s)])){
  if((I.get(d)??-1)<=k)continue;
  const R=[a,b,c,d,-(s+d)];if(!R[4])continue;
  if(R.reduce((r,v)=>r+v**3,0)!==0)throw 'bad';
  all.push(R);
  if(U.every(u=>R.reduce((sign,v)=>sign*Math.sign(u-v),1)*R.reduce((sign,v)=>sign*Math.sign(-v),1)>=0))ret.push(R);
 }}
 return {ret,all};
}
let checks=0,candidates=0,accepted=[];
for(let L=5;L<=60;L++){
 const {ret,all}=solutions(L);
 checks+=L*(L-1)*(L-2)/6;candidates+=all.length;
 if(ret.length)accepted.push([2*L-1,ret]);
}
if(JSON.stringify(accepted)!=="[[9,[[1,5,-7,9,-8]]],[11,[[1,5,-7,9,-8]]]]")throw 'unexpected classification';
console.log(checks,candidates,accepted);

```
