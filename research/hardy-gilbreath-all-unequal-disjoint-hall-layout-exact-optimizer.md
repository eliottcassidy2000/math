# All unequal full disjoint mixed cuts: exact finite optimizer and isolating-layout compiler

2026-12-22. Extends [Cauchy's exact fixed-width Hall criterion](https://github.com/eliottcassidy2000/math/blob/33499f653e57d5a3e359223691e3f0aa9b869b95/research/cauchy-gilbreath-unequal-two-triples-large-shore-exact-shared-neutral.md) and [Hadamard's many equal small/one large theorem](https://github.com/eliottcassidy2000/math/blob/0e8246476a31211d7009de03b9ae4839be75c1c8/research/hadamard-gilbreath-many-equal-small-one-large-shore-exact-reservoir.md). It solves the global minimum deficit algorithmically for **every** full prescribed disjoint block-size partition with l_i≥3, k≥3, u=Σl_i odd, in the same degree-optimal latent interval observer. The layout is allowed to be chosen. It is not a claim about every fixed layout, overlapping cuts, or actual prime gaps.

**Theorem.** The mixed-budget Hall test is already sufficient for a physical layout passing *all isolating intervals*, for arbitrary block sizes. Together with the bounded integer search below, this gives an exact polynomial-in-u algorithm for the sharp deficit, with an attaining named bank. No equality R=A is assumed.

## Normalization and the full physical layout

Recall R=M−δ where M is the neutral count, T=u+1 transition sites including ground, ordinary contact degree T+R, ordinary purchases R, ground purchases b=R−u+1 distinct prefix/suffix lifts. Block i contains l_i transitions with mixed-cut allowance c_i=R−A_i, where A_i=(u−l_i+1)(l_i−1)+1 and R≥A=max A_i. Let z_i be its private neutral count and w the common-region count.

We can assume z_i≤R and every row of block i purchases all z_i private sites. If z_i>R, choose R private sites and normalize every row of that block to buy exactly those, then move the excess private sites to the common bank. The block's own crossings disappear and any other crossing into a moved site loses a recipient charge. This changes neither M nor R, and cannot increase any mixed bill. If z_i≤R, a missing own-bank contact can replace an outside purchase of that row; it never increases a mixed bill. Hence no minimizer is lost by this normalization.

Set D_i=R−z_i≥0. Each row of block i has D_i outside purchases. Normalize them to use the *same first min(D_i,w) sites* of the common bank. Moving a purchase from another private bank into an available common site preserves its own crossing but removes the recipient charge. Take as many common lifts as possible for ground. After these placements, Cauchy's Hall criterion is exact:

    F_i=c_i−l_i D_i≥0,
    P_i=l_i(D_i−w)_+, G=(b−2w)_+,
    ΣP_i+G≤ΣF_i,  P_i≤Σ_(j≠i)F_j.

Indeed the recipient network has complete bipartite support except the ordinary diagonal: a source i cannot ship to its own private bank. All subsets of at least two distinct ordinary sources can access every recipient, as can ground. Thus these are exactly the capacitated Hall inequalities. Since F_i≥0, z_i≥R−c_i/l_i≥2R/3. Each recipient budget F_i≤R is small enough to be assigned by cycling through source rows, with at most l_i distinct contacts per site from source i; ground has two lifts per site. Integral flow constructs the named purchases. The common allocation is independent of the private flow.

The missing layout point is simple but decisive: place ground, P1,Y1,X,P2,Y2,...,Pk,Yk, where P_i contains consecutive ordinary transitions, Y_i is the private bank, and X is the common bank. Each designated interval P_i∪Y_i has exactly its accounted bill. Every private site has at least l_i≥3 ordinary contacts. Each common site either has at least three ordinary contacts (all rows of some block bought it), or **has none**. For an interval isolating a single ordinary transition, adding a neutral site changes its cut by deg(site)−2 weight(site,transition); this is nonnegative in both cases, even if the common site is bought only by ground. For a ground-isolating interval, X is inaccessible without passing an ordinary transition, so only private sites can occur; they add nonnegative cut change because at most two lifts to ground are outweighed by at least three ordinary contacts. Complements preserve cut weight. Bare isolating cuts already have degree d=T+R, so *every* isolating interval passes. This works even for ground-only portions of a nonempty common region and requires no special equal-size hypothesis.

## Exact optimizer by three integer coordinates

Write C=Σc_i, J=Σl_iD_i, U=Σl_i min(D_i,w), H=max_i(c_i−l_i min(D_i,w)). Then the full Hall criterion becomes

    0≤D_i≤floor(c_i/l_i),
    2J−U+G≤C,  J+H≤C.

The objective is δ=(k−1)R+w−ΣD_i. For fixed R,w, a dynamic program processes one block at a time, retaining the greatest ΣD_i and its witness for every triple (J,U,H). Updating all three coordinates is additive except the maximum H. The two rejection inequalities are monotone during a partial traversal because 2J−U and J+H are nondecreasing. At the end maximize ΣD_i. This is not a heuristic relaxation: every normalized feasible allocation produces a retained state, and the single best objective at a fixed state suffices for every continuation.

There are finite input-size bounds on both outer searches. At R=A, all D_i=0 and w0=ceil(max(0,b−C)/2) always work. Let δ0=(k−1)A+w0. The inherited sum-of-crossings lower bound yields 2δ≥(k−1)R+ΣA_i−u+1, hence any improvement has

    A≤R≤floor((2δ0−ΣA_i+u−1)/(k−1)).
    0≤w≤δ0−(k−1)R+Σ floor(c_i/l_i).

One can tighten the upper bound using each improved incumbent. These are polynomial in u and the three state coordinates are bounded by sums of polynomial-size integer budgets. Thus this is polynomial in the actual number of transition marks u (not claimed polynomial in the binary encoding of a tiny list of huge l_i). It completely determines the sharp deficit for all prescribed full disjoint partitions, although closed-form formulas and efficient large-u implementations remain worthwhile.

## Example exact outcomes and physical replay

| sizes | δ | R | w | D | K | d |
|---|---:|---:|---:|---|---:|---:|
|3,3,7|84|43|2|2,2,0|141|57|
|3,5,7|112|55|2|0,0,0|183|71|
|3,3,3,10|246|91|14|13,14,14,0|357|111|
|3,4,8|113|57|0|1,0,0|186|73|
|3,5,9|146|73|0|0,0,0|237|91|
|3,4,5,7|231|79|3|3,3,3,0|330|99|
|3,4,7,9|352|121|9|11,9,0,0|497|145|
|3,5,7,10|424|145|0|11,0,0,0|595|171|

The interblock case (3,4,7,9) needs six purchases from the first block into other private shores, not simply a larger common reservoir. The algorithm generated a literal bank and checked all isolating intervals and each designated mixed cut for every row in this table. All minima equal d; all named failures are strictly below d. The examples happen to optimize at R=A; the algorithm does not assume that and the general equality claim is not proved.

## Complete replay

```js
function solve(l){
 const k=l.length,u=l.reduce((a,b)=>a+b,0),a=l.map(z=>(u-z+1)*(z-1)+1),A=Math.max(...a),C0=a.reduce((s,z)=>s+A-z,0),B=A-u+1;
 let best={delta:(k-1)*A+Math.ceil(Math.max(0,B-C0)/2),R:A,w:Math.ceil(Math.max(0,B-C0)/2),D:l.map(()=>0)};
 let rmax=Math.floor((2*best.delta-a.reduce((s,z)=>s+z,0)+u-1)/(k-1)),T=0;
 for(let R=A;R<=rmax;R++){
 let c=a.map(z=>R-z),C=c.reduce((s,z)=>s+z,0),b=R-u+1,cap=c.map((z,i)=>Math.floor(z/l[i])),capSum=cap.reduce((s,z)=>s+z,0);
 let wmax=best.delta-(k-1)*R+capSum;
 for(let w=0;w<=wmax;w++){
 if((k-1)*R+w-capSum>best.delta)break;
 let G=Math.max(0,b-2*w),states=new Map([["0,0,0",{J:0,U:0,M:0,S:0,D:[]}]]);
 for(let i=0;i<k;i++){
 let next=new Map();
 for(let v of states.values())for(let d=0;d<=cap[i];d++){
 let J=v.J+l[i]*d,U=v.U+l[i]*Math.min(d,w),M=Math.max(v.M,c[i]-l[i]*Math.min(d,w)),S=v.S+d;
 if(J+M>C||2*J-U+G>C)continue;
 let key=[J,U,M].join(),old=next.get(key);
 if(!old||old.S<S)next.set(key,{J,U,M,S,D:[...v.D,d]});
 }
 states=next;T+=states.size;
 }
 for(let v of states.values()){let delta=(k-1)*R-v.S+w;if(delta<best.delta)best={delta,R,w,D:v.D}}
 }
 }
 return {l,A,best,rmax,T}
}
function replay(l,obj){
 const k=l.length,u=l.reduce((a,b)=>a+b,0),d=u+1+obj.R,R=obj.R,w=obj.w,Ds=obj.D,bs=R-u+1,c=l.map(z=>R-((u-z+1)*(z-1)+1)),z=Ds.map(x=>R-x),F=c.map((x,i)=>x-l[i]*Ds[i]),P=Ds.map((x,i)=>l[i]*Math.max(x-w,0)),G=Math.max(0,bs-2*w);
 const demand=[...P,G],N=2*k+3,S=2*k+1,T=S+1,mat=Array.from({length:N},()=>Array(N).fill(0));
 const source=i=>i,recipient=j=>k+1+j;
 for(let i=0;i<=k;i++){mat[S][source(i)]=demand[i];for(let j=0;j<k;j++)if(i!==j)mat[source(i)][recipient(j)]=demand[i]}
 for(let j=0;j<k;j++)mat[recipient(j)][T]=F[j];
 let rem=mat.map(a=>a.slice()),flow=0;
 for(;;){let Q=[S],par=Array(N).fill(-1);par[S]=S;for(let e=0;e<Q.length&&par[T]<0;e++){let a=Q[e];for(let b=0;b<N;b++)if(par[b]<0&&rem[a][b]>0){par[b]=a;Q.push(b)}}if(par[T]<0)break;let f=Infinity;for(let v=T;v!==S;v=par[v])f=Math.min(f,rem[par[v]][v]);for(let v=T;v!==S;v=par[v]){rem[par[v]][v]-=f;rem[v][par[v]]+=f}flow+=f}
 if(flow!==demand.reduce((a,b)=>a+b,0))throw Error("flow");
 let at=1,ords=[],priv=[],common=[],order=[0],trans=new Set([0]),named=[];
 for(let i=0;i<k;i++){let start=at;let a=Array.from({length:l[i]},()=>at++),b=Array.from({length:z[i]},()=>at++);ords.push(a);priv.push(b);a.forEach(x=>trans.add(x));order.push(...a,...b);named.push([start,at-1]);if(i===0){common=Array.from({length:w},()=>at++);order.push(...common)}}
 let K=at,edges=Array.from({length:K},()=>new Map());
 const add=(a,b,v=1)=>{edges[a].set(b,(edges[a].get(b)||0)+v);edges[b].set(a,(edges[b].get(a)||0)+v)};
 let ts=[...trans];for(let i=0;i<ts.length;i++)for(let j=i+1;j<ts.length;j++)add(ts[i],ts[j],i===0?2:1);
 for(let i=0;i<k;i++){
  for(let a of ords[i]){for(let b of priv[i])add(a,b);for(let b of common.slice(0,Math.min(Ds[i],w)))add(a,b)}
  let cyc=0;
  for(let j=0;j<k;j++)if(j!==i){let count=mat[i][recipient(j)]-rem[i][recipient(j)];for(let t=0;t<count;t++)add(ords[i][cyc++%l[i]],priv[j][Math.floor(t/l[i])])}
 }
 for(let t=0;t<Math.min(bs,2*w);t++)add(0,common[Math.floor(t/2)]);
 for(let j=0;j<k;j++){let count=mat[k][recipient(j)]-rem[k][recipient(j)];for(let t=0;t<count;t++)add(0,priv[j][Math.floor(t/2)])}
 let deg=edges.map(a=>[...a.values()].reduce((s,v)=>s+v,0));for(let a of ts)if(deg[a]!==d)throw Error("degree");
 let minIso=Infinity,namedBills=[];
 // Positions coincide with allocated vertex indices, because the common bank was inserted immediately after block 0.
 for(let s=1;s<K;s++){let b=0,t=0;
  for(let e=s;e<K;e++){b+=deg[e];for(let [v,w]of edges[e])if(v>=s&&v<e)b-=2*w;if(trans.has(e))t++;
   if(t===1||t===u)minIso=Math.min(minIso,b);
   if(named.some(([i,j])=>s===i&&e===j))namedBills.push(b);
  }}
 if(minIso<d||namedBills.length!==k||namedBills.some(x=>x>=d)||K!==u+1+R+obj.delta)throw Error("cuts");
 return {K,d,minIso,namedBills}
}
let ls=[[3,3,7],[3,5,7],[3,3,3,10],[3,4,8],[3,5,9],[3,4,5,7],[3,4,7,9],[3,5,7,10]],
 expected=[84,112,246,113,146,231,352,424];
for(let i=0;i<ls.length;i++){
 let a=solve(ls[i]);if(a.best.delta!==expected[i])throw Error("threshold");
 let b=replay(ls[i],a.best);console.log({l:ls[i],...a.best,...b});
}
```

## Three freshly retrieved archive mechanisms

- [July THM-2545 word-stratified Hall arrival criterion](https://github.com/eliottcassidy2000/math/blob/c4101db5a91d47aa382050a732c5f9b44eb8d304/01-canon/theorems/THM-2545-word-stratified-hall-arrival-criterion-and-owner-word-transportation-hostile.md) treats precisely when deleting a diagonal from a transportation graph forces a Hall obstruction. The present network deletes ordinary self-recipient routes, with the complement attached ground route providing a distinct source.
- [Hafner triangle chart minimum positive holes](https://github.com/eliottcassidy2000/math/blob/c4101db5a91d47aa382050a732c5f9b44eb8d304/research/hafner-minimum-positive-holes.md) contrasts two-part transportation integrality and a third part's checkerboard obstruction. Here the bipartite flow becomes genuinely physical because common-site and ground multiplicities are separated before the flow, rather than a third unresolved matching coordinate.
- [Moore57 cyclic-arc interval criterion](https://github.com/eliottcassidy2000/math/blob/c4101db5a91d47aa382050a732c5f9b44eb8d304/05-knowledge/results/moore57_oriented_supergraphs_20261202/CYCLIC-ARCS.md) uses actual first/last positions to localize missing witnesses. Here the actual position of X between two transition blocks keeps every ground-isolating interval from touching it, independently of scalar budgets.

No prime realization, no general overlapping-shore solution, and no proof of Gilbreath's conjecture follow from this latent observer theorem.
