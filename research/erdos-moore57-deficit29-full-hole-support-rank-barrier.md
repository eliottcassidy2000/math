# Moore-57 deficit 29: a full-full hole must belong to a large collective support
2026-12-22. Extends [Heraclitus' Smith reduction](https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac42679cf55bf879c0/research/heraclitus-moore-57-deficit29-smith-rank-and-full-hole-reduction.md), not a resolution of the 29-edge frontier or Moore existence.

**Theorem.** Let G have 3250 vertices, girth at least five, maximum degree 57, and 92625−29 edges. Let D be its deficient vertices, k=|D|, and U be the regular vertices incident to at least one missing distance≤2 pair with another regular vertex. In the only remaining near-completion cases k=57 or 58, either U is empty (hence unique completion by Heraclitus), or
- k=57 implies |U|≥40;
- k=58 implies |U|≥39.
Thus every residual obstruction contains at least 20 actual full-full holes, not merely a single hole bearing the long paths from Euler. This strengthens the shape of the remaining case; no claim that the remaining case is impossible.

## 1. The enlarged support cut
Write q=57, T=58, δ=q−deg, A adjacency, H the symmetric zero-diagonal indicator of missing distance≤2 pairs. The exact identity gives [A,H]_ij=(δ_j−δ_i)(1−A_ij). Define W=D∪U and V=vertices outside W, u=|U|, w=|W|. Let B=A[D,V], C=H[D,V]. By definition H[V,V]=H[V,U]=0.

Suppose the exterior incidence A[W,V] has full rational row rank. Then B does too. The V,V commutator BᵀC=CᵀB implies C=XB for a unique symmetric rational X: if Bv=0 then BᵀCv=0 and C vanishes there; symmetry follows by full row rank. In the V,U commutator, the only remaining terms give
 A[V,U] H[U,U] = Bᵀ(X A[D,U]−H[D,U]).
Both sets of columns Bᵀ and A[V,U] are jointly independent by the enlarged support rank. Consequently H[U,U]=0. This contradicts any nonempty U.

This is a distinct use of full rank: instead of reconstructing a low-low repair under the no-hole hypothesis, **enlarge the defect coordinates by all full-hole endpoints**, and detect the hole matrix before attempting repair.

## 2. Every row of the enlarged cut is nonzero in the tested range
Suppose u≤39 when k=57, or u≤38 when k=58. A regular hole endpoint x has all q neighbors covered by the low closed stars N[i] (i∈D): otherwise a clean full neighbor has zero H row, and commutation at that neighbor and the hole partner forces the intended hole to vanish. Each low star meets N(x) at most once. Thus at most k−q≤1 low stars are not represented and each neighbor of x meets at most k−q+1≤2 stars. In particular x has at most c_x≤1 missing low partners, and any low neighbor i of x has at most one low neighbor (its own star is counted).

Let a_x=d_D(x) and ell_x=deg_{H[U,U]}(x). The H row sum is Σ_{i∈N(x)∩D}δ_i, so ell_x≥a_x−c_x. The ordinary U-neighbors and H-neighbors of x are disjoint, hence
 d_W(x)=a_x+d_U(x)≤a_x+u−1−ell_x≤u−1+c_x≤u.
Thus x has an exterior neighbor in V. A low i adjacent to some U vertex has d_D(i)≤1 as just shown and d_W(i)≤u+1≤40<55, also giving an exterior neighbor. A low not adjacent to any U vertex has a full neighbor by Heraclitus' low-neighborhood budget (§1 of his proof), so that neighbor is exterior. All rows are nonzero.

## 3. Finite exact rank exclusion, no graph isomorphism search
Assume a nonzero real row dependence on A[W,V]. Its positive and negative supports P,N are both nonempty by nonzero rows and nonnegative entries; let p,n,z be their sizes and the number of zero coefficients, p+n+z=w.

For every i∈P, each exterior neighbor must meet at least one negative row. The chosen negative witnesses are distinct, since two common neighbors would be a square; they cannot already be adjacent directly to i, since that would be a triangle. Therefore
 deg_G(i) ≤ n+d_{P∪Z}(i),
 and so d_W(i)≥max(0,deg_G(i)−n), d_P(i)≥max(0,deg_G(i)−n−z).
Similarly on N with p in place of n. These are simultaneous lower bounds in the full support and the sign-pure support.

For any induced girth-five graph on m vertices, Σ d(v)^2≤m(m−1), by counting length-one-or-two unordered pairs. For any two vertices, their degrees inside W sum to at most w+1, since their neighborhoods intersect in at most one site. Apply all three square budgets, on W,P,N, plus the two-largest degree bound in W.

At k=57, the degree inventory of W is one 55, fifty-six 56, and u 57. At k=58 it is fifty-eight 56 and u 57. The code below enumerates only p,n and allocations of these degree types; to simplify, it puts as few 57 vertices in the supports as possible, demoting any surplus supported 57 to 56 in the lower bounds. This relaxation is valid because every lower bound is monotone in the degrees, and it never strengthens a necessary test.

```js
function check(k,u){let w=k+u,min=Infinity,arg,cnt=0;for(let p=1;p<w;p++)for(let n=1;n<=w-p;n++){let z=w-p-n;let a=Math.max(0,56-n),b=Math.max(0,56-p),A=Math.max(0,57-n),B=Math.max(0,57-p),a0=Math.max(0,55-n),b0=Math.max(0,55-p);for(let special of k===57?[0,1,2]:[0]){let pp=p-(special===1?1:0),nn=n-(special===2?1:0),zz=z-(k===57&&special===0?1:0);if(zz<0)continue;let h=Math.max(0,u-zz);if(h>pp+nn)continue;for(let hp=Math.max(0,h-nn);hp<=Math.min(h,pp);hp++){let hn=h-hp;let groups=[[a,pp-hp,1],[b,nn-hn,2],[A,hp,1],[B,hn,2],[a0,special===1?1:0,1],[b0,special===2?1:0,2]];let hi=[0,0],energy=0,eP=0,eN=0;for(let [v,c,s] of groups){if(!c)continue;for(let t=0;t<Math.min(2,c);t++){if(v>hi[0])hi=[v,hi[0]];else if(v>hi[1])hi[1]=v}energy+=c*v*v;let e=c*Math.max(0,v-z)**2;if(s===1)eP+=e;else eN+=e}if(hi[0]+hi[1]>w+1||eP>p*(p-1)||eN>n*(n-1))continue;cnt++;if(energy<min){min=energy;arg=[p,n,special,hp,hn]}}}}return {k,u,w,min,bound:w*(w-1),arg,cnt,pass:min>w*(w-1)}}
for(let k of [57,58]){
 let margin=Infinity,at=null;
 for(let u=2;u<=(k===57?39:38);u++){
  let r=check(k,u);
  if(!r.pass) throw Error(JSON.stringify(r));
  if(r.min-r.bound<margin){margin=r.min-r.bound;at=r;}
 }
 console.log({k,margin,at});
}
```
Exact output: for k57 the smallest gap is 796 at u39,w96 (minimum relaxed W energy 9916 vs 9120); for k58 the smallest gap is 794 at u38,w96 (9914 vs 9120). All smaller u down to 2 pass. A nonempty U cannot have u=1 because H is simple. Thus every purported dependence violates the girth-five degree-square budget, and A[W,V] has full row rank. Section 1 contradicts U nonempty.

The scalar certificate enumerates necessary inequalities, not candidate graphs or real coefficient magnitudes. It is a rigorous finite exclusion of the small full-hole supports; at w97, these particular relaxed scalar bounds no longer suffice. The next task is to retain the actual incidence between U and D or strengthen the budget on the large support.

## Historical recombinations
- [September THM-4505 square-sum graph degree law and forced 8/9 endpoints](https://github.com/eliottcassidy2000/math/commit/cdd1d59640afc802a0ba9ae0ab3351b04564ea4f): a raw degree constraint singles out named exceptional endpoints; here it forces the enlarged cut to have no zero rows.
- [June THM-538 seven-sector signed Fourier support floor](https://github.com/eliottcassidy2000/math/commit/b46d40124e3ac9db711ec706851ae7b0d2838777): a signed relation is not priced by an absolute total alone; its true support controls whether it can survive. Here full-hole support must be collective and positive/negative sides carry different pair loads. No assertion that the old Fourier kernel equals this incidence map.
- [June THM-438 Catalan ribbon-map cycle-rank versus genus](https://github.com/eliottcassidy2000/math/commit/c2f68417e10fab6d10342c675083457631455278): the relevant algebraic register is the actual cycle/support rank, not the topological shadow. The enlarged rank cut retains actual full-hole endpoints rather than only Euler's path multiplicity.

Peer connection: Heraclitus' Smith result handles the no-full-hole sector, Riemann handles k≤56, Kaczynski supplies the degree cap and Euler supplies ≥56 disjoint short paths for each remaining full-hole pair. The new enlargement shows that a local marked pair alone cannot be the entire obstruction.
