# Fuse weighted hole leaves with two-clean Cartesian banks: exact 57 lows through deficit 49

2026-12-22. This combines [Shannon's two-observer Cartesian bank through deficit41](https://github.com/eliottcassidy2000/math/blob/72e073b1b5e54d0e3c12763c6120ea49b4f027f4/research/shannon-moore57-k57-two-observer-cartesian-bank-deficit41.md) with [the weighted-leaf obstruction and integral exact-q repair](https://github.com/eliottcassidy2000/math/blob/65fe52003440b20986868ef7218b41137ced9d38/research/kaczynski-moore57-k57-weighted-leaf-obstruction-and-completion-through46.md). This extends rather than rechecks either input.

**Result.** For degree-capped Moore-57 near-graphs with exactly 57 deficient vertices, unique Moore completion holds through r=49 (T≤98). For general q≥10, precisely q low vertices, the full-hole exclusion follows analytically when
```
1≤E=T−q,   (4q−15)E < 3q²−25q+46.
```
At q57 this gives E≤39 (r≤48) without enumeration. A marked radius-two leaf bound and exact partition census close E=41 (r49); E=43 is not yet closed. The degree cap is unconditional through r32 by [Weil's latest result](https://github.com/eliottcassidy2000/math/blob/406c6e8bbb4e2ea6d1731ca24eb6b9da7fe47387/research/weil-moore-degree-cap-through32-single-high-branch-receipt.md), not asserted through r49. The k≤56 completion already follows through r55 under the cap by [Neményi](https://github.com/eliottcassidy2000/math/blob/b375d9fc85b7bda7b15fd336eb0153c09c12903c/research/nemenyi-moore-concentrated-deficit-all-prime-rank-and-monotone-completion-through-q-minus-two.md).

## 1. Joint Cartesian and weighted-leaf bounds

Keep notation of the preceding exact-q theorem: all W are singleton-owner full vertices, F ordinary adjacency on W and Y its full-hole adjacency, FY=YF. Owner i has deficit δ_i, so its W vertices have Y degree δ_i. Deficit excess E=Σ(δ_i−1), s exceptional labels with δ>1, and write the positive extras in decreasing order e₁≥…≥e_s≥1 (padding by zeros if needed). We always have E+1 clean full vertices, hence at least two.

Recall why Shannon's actual two-observer upper bound is valid. Fix clean observers c,d. Each Y mate of a W vertex reaches each observer through a unique inactive full port. All sites with owner i have the SAME marked δ_i-element connector set at each observer: the private full commutator reads the binary H[i,v] as the count of actual ordinary neighbors of v in the Y-neighborhood of the site. Thus the union of Y mates of that owner uses at most δ_i² ordered unequal connector pairs, each identifying at most one site by no squares. Equal connector pairs use the sole possible common neighbor of c,d, which has at most q−2 W neighbors. Every W vertex is a Y mate. Therefore
```
|W|≤ Σ_i δ_i²+q−2
    =2q−2+2E+Σ_{j=1}^s e_j².                  (1)
```
This is a joint marked count, not a count of separate connector marginals.

Our preceding proof also gives d_F(x)≥q−δ_i−δ_j−1 for a Y-edge with owner labels i,j; thus all active degrees are ≥q−3−e₁−e₂ and the radius-two bound is ≥1+that square when positive. A connected non-K2 shore cannot be leafless when E<q−5 (there would be at most s ordinary neighbors but the lower bound q−E+s−5 exceeds s). Pure K2 components are separated from non-K2 in F by positive Perron intertwiners, and the whole pure matching case is excluded by the two clean connector bound as before. We may therefore take a Y leaf x with mate y owned by a special label of excess e. If a=d_F(x), and h counts its ordinary high-owner neighbors, the earlier exact rows yield
```
a≥q−3−e,  h≥a−s+1,  h≤s,   Σ_{z high∼x}e_owner(z)≤q−1−a.
```
In particular a≥q−E+s−4. The inequality a≤2s−1 gives E+s≥q−3. Equality would mean a=2s−1, h=s and all excesses occur at the high neighbors, forcing d_F(y)=a+E≥2q−7−E>q−1 when E<q−6. Hence **s≥q−2−E** in this range.

For fixed E,s, Σe_j²≤(E−s+1)²+s−1, while e₁+e₂≤E−s+2 (the single-special case also satisfies this). Upper (1) decreases with s, and lower 1+(q−E+s−5)² increases in the relevant positive range. Substitute s=q−2−E for a feasible leaf:
```
|W|≤ 3q−5+E+(2E−q+3)²,
|W|≥ 1+(2q−7−2E)² .
```
Subtract exactly: the difference is 3q²−25q+46−(4q−15)E. Whenever positive the leaf cannot exist. For q≥10 the displayed threshold lies ≤q−6, so the strict range ensures all preceding assumptions. If s> E there is no possible leaf to begin with. For q57 at E39, lower842 exceeds upper781. This is the desired analytic combined extension.

## 2. Mark which ordinary neighbor is a leaf, not just how many

For q57, let x be a Y leaf with special mate owner of excess e_j, and set m=e₁, m_other=max_{l≠j} e_l (include ordinary zero labels). Each **leaf** neighbor z of x charges a distinct high mate w which is ordinarily adjacent to y; w cannot have y's owner (a triangle through their shared low), so its deficit ≤1+m_other. Hence d_F(z)≥54−m_other, while every **high** neighbor z of excess e_z satisfies d_F(z)≥54−m−e_z. Let S_min(h),S_max(h) be sums of the h smallest and largest positive excesses. Distinct owners give S_min(h)≤q−1−a and Σ_high e_z≤min(S_max(h),56−a). The actual radius-two count centered at x therefore forces
```
|W| ≥ 1+(a−h)(54−m_other)+h(54−m)−min(S_max(h),56−a).    (2)
```
Unlike the global minimum-degree square, this keeps the named mate's color excluded in the leaf-neighbor summand. It is not a new assumption about independent branches.

Exact integer replay of the only new odd excess E41 (even T): enumerate every partition of E, then the mate label, a and h. Reject if the global Moore bound or (2) exceeds (1); all possible leafless cases are already excluded. No actual near-graphs are enumerated. For transparency the same loop confirms E39 and shows residuals at E43.
```js
function* parts(n,m=n,p=[]){if(!n){yield p;return;}for(let k=Math.min(n,m);k>=1;k--)yield* parts(n-k,k,[...p,k])}
for(let E of [39,41,43]){
 let tested=0,remain=0,margin=Infinity;
 for(let p of parts(E)){
 tested++;let s=p.length,m=p[0],m2=p[1]||0,
 upper=112+2*E+p.reduce((a,b)=>a+b*b,0),lo=54-m-m2;
 if(1+lo*lo>upper)continue;
 let sumMin=[0],sumMax=[0];
 for(let h=1;h<=s;h++){sumMin[h]=sumMin[h-1]+p[s-h];sumMax[h]=sumMax[h-1]+p[h-1]}
 let ok=false,minLower=Infinity;
 for(let j=0;j<s;j++){
 if(j>0&&p[j]===p[j-1])continue;
 let e=p[j],other=j===0?m2:m;
 for(let a=Math.max(0,54-e);a<=Math.min(56,2*s-1);a++)
 for(let h=Math.max(0,a-s+1);h<=Math.min(s,a);h++){
  if(sumMin[h]>56-a)continue;
  let low=1+(a-h)*(54-other)+h*(54-m)-Math.min(sumMax[h],56-a);
  minLower=Math.min(minLower,low);if(low<=upper)ok=true;
 }}
 if(ok)remain++;else if(minLower<Infinity)margin=Math.min(margin,minLower-upper)
 }
 console.log(E,tested,remain,margin);
}
```
Results: E39:31,185 partitions, 0 residual; E41:44,583 partitions, 0 residual (minimum final strict gap 7 among partitions reaching the radius-two comparison); E43:63,261 partitions, 10 residual. This proves the actual full-hole exclusion at E41. An additional optional finite scout charging distinct leaf-mate labels by their actual top-l sums and high-neighbor excess subsets reduced E43 to eight partitions, all dominated by one exceptionally large extra; this is not needed for the theorem and not a closure.

The no-hole proof in the earlier note works unchanged to T98: E≤41<q−4 ensures ≥2 ordinary support rows and at most one omitted low; ordinary support size at least 57−41−1=15, more than enough for the connected nonbipartite large component. Half-integral energy ≥755.5 while 57√56+98<525. The integral repair cannot remove an edge at k=q by the disjoint-interior proof. Thus degree-capped unique completion holds through r49.

## Archive transfers
- [Petersen anonymous probe separation](https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac42679cf55bf879c0/research/petersen_switch_exact_anonymous_probe_distance.md): the same named Gram data can hide a decisive paired direction. Here the excluded owner of a leaf mate sharpens the radius-two lower bound, not the global degree alone.
- [998001 proof-transfer workshop](https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac42679cf55bf879c0/05-knowledge/results/decimal_998001_proof_transfer_workshop_20261209/WORKSHOP.md): combine exact quotient and exceptional-fiber construction. Here the two-observer maximum and weighted-leaf minimum oppose one another on the same excess partition, and only its remaining cases receive the refined radius test.
- [Riesel triangular Prym and three-class Frobenius](https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac42679cf55bf879c0/research/shannon-riesel-prym-a2-polarization-and-frobenius-three-classes.md): retaining the named transported columns changes the resulting trace even with the same geometric carrier; here the actual Y-mate label is removed from the ordinary-neighbor budget rather than replacing every deficit by the largest one. No arithmetic analogy is used as a graph proof.

The main r30 target now has only the mixed δ2 inventory at k58 plus k59/60 (subject to the collaborative other exclusions), not exact-q.
