# Single-reservation wedges raise the 243-row ternary floor to 403

An unrestricted ternary covector seam on 243 rows has **at least 403 zero pairs**, improving [Hardy's two-reservation floor of 380](https://github.com/eliottcassidy2000/math/commit/f280f92f7fd758257c91a9375d8908ce8d327397). The 27-flat construction still gives the upper bound 972. At higher ranks affine averaging transfers the zero fraction 403/29,403. The 81-row lower bound remains 39.

## One reserved edge gives a volume statistic

Reserve just one zero edge at each row with any zero edge. Count the wedges that use the reserved edge at their center. Their global number is 2M−v, where M is the zero count and v the number of nonisolated rows. In particular there are at least 2M−243 such wedges. Each lies in at least 13 affine four-flats. Inside any one four-flat the globally reserved wedges contribute at most 2m−v_F, where m and v_F refer to its local 81-row zero graph. This is because at a local vertex of degree d there are either zero or d−1 such wedges. Thus the relevant local statistic is the number of nonisolated vertices, rather than a second-degree moment.

## Strengthen the local volume by looking inside the minimum cover

As in the [projective-cap proof](https://github.com/eliottcassidy2000/math/blob/9e12d8fa37c2015d132fb901bcc0171dfd7a0e5a/research/littlewood_ternary_seam_projective_cap_floor39_20261213.md), append infinity as an isolated vertex and choose a maximum independent set I of size α. Write τ=82−α for the size of its complementary cover C. Let e_C count the edges inside C. Every C-vertex has a neighbor in I, so at least L=max(0,2τ−m+e_C) have exactly one such neighbor. Call them clean. Any independent subset of clean vertices gives pairwise orthogonal tensor differences forming a projective cap, by the same argument as before. If c bounds that cap, the maximum independent set in the clean-induced graph has size at most c. Therefore its number of internal edges is at least the number of within-part pairs in a balanced split of L vertices into c parts, by [Turán's theorem on the complement](https://doi.org/10.1017/S0963548316000110). This is a necessary lower bound on e_C. For c=0 it simply requires L=0. For isotropic dimensions 0 through 5 use c=0,1,2,4,10,30; beyond those dimensions omit the cap test.

Remove all e_C edges within C. The resulting graph is bipartite and has cover number at least τ−e_C (one endpoint per removed edge extends a cover to the old graph). Kőnig's theorem then gives a matching of size at least τ−e_C, hence v_F≥2(τ−e_C). Two additional general bounds are
```
v_F ≥ 3τ−m,
v_F ≥ ceil(2mτ/(2m−τ)).
```
Both follow by choosing vertices that precede all neighbors in a random ordering of the nonisolated graph. Its expected size is Σ1/(d+1), at least (2v_F−m)/3 using the linear pointwise bound, and at least v_F²/(2m+v_F) by Cauchy–Schwarz. The largest independent set on those vertices has size v_F−τ.

For a given 81-row local count m, scan candidate α and e_C, rejecting values that violate the clean-subgraph edge bound. The three volume constraints give an upper envelope for 2m−v_F. With e=m−39, the exact integer check below proves this envelope is at most **15e/4** for 0≤e≤29. For e≥30 use τ≥27 and v_F≥τ to get 2m−v_F≤2e+51≤15e/4. The cap scan reaches equality in the relaxation at e=24; this does not assert a realized local seam.

## Global affine count

There are 363 affine four-flats and each pair is counted in exactly 40. Therefore a necessary inequality for the 243-row board is
```
13(2M−243) ≤ (15/4)(40M−39·363).
```
It fails at M=402: the two sides are 7,293 and 28,845/4=7,211.25. The right-minus-left difference increases with M, so all smaller totals are impossible as well. Each pair in a larger ternary address space lies in a constant number of affine five-flats, giving the stated density floor.

## Integer certificate

```js
const cap=[0,1,2,4,10,30], C2=k=>k*(k-1)/2;
function cliques(n,c){
 if(c===Infinity)return 0;
 if(c===0)return n===0?0:Infinity;
 const a=Math.floor(n/c),b=n%c;
 return (c-b)*C2(a)+b*C2(a+1);
}
function maxTrim(m){
 let bound=-Infinity;
 for(let a=55;a>=1;a--){
   const t=82-a;if(t>m)continue;
   const d=54-a+(a%3===1?1:0), c=cap[Math.floor(d/2)]??Infinity;
   let emax=-1;
   for(let eC=0;eC<=m-t;eC++){
     const L=Math.max(0,2*t-m+eC);
     if(L<=t&&cliques(L,c)<=eC)emax=eC;
   }
   if(emax<0)continue;
   const v=Math.max(3*t-m,Math.ceil(2*m*t/(2*m-t)),2*(t-emax));
   bound=Math.max(bound,2*m-v);
 }
 return bound;
}
for(let e=0;e<=29;e++)if(4*maxTrim(39+e)>15*e)throw Error([e,maxTrim(39+e)]);
if(maxTrim(63)!==90||4*(2*30+51)>15*30)throw Error("envelope");
const need=M=>52*(2*M-243),budget=M=>15*(40*M-39*363);
if(need(402)<=budget(402)||need(403)>budget(403))throw Error("floor");
console.log("81-row trim envelope 15e/4; 243-row floor 403");
```
