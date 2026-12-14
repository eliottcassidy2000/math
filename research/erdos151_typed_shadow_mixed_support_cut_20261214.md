# A second cut: which parents lost the shadow contacts?

This combines [the exact reject-by-repeat matching ledger](https://github.com/eliottcassidy2000/math/blob/60c82e312dc59895cb0f3dac92e221eec080c5d7/research/erdos151_partial_shadow_exact_repeat_ledger_20261214.md) with [selective contact credit](https://github.com/eliottcassidy2000/math/blob/8a1f83d6225be3ac79bbbb68b1d2ec98643c3310/research/erdos151_selective_shadow_contact_credit_20261214.md). The strengthened test retains the parent-by-parent capacities and prices the allowed mixed pairs by a bipartite minimum cut. Unlike the shadow-selection cut, this second cut operates *inside* one chosen shadow and one hypothesized simple-parent set.

Two new degree-nine, order-at-least-40 certificates, with unrestricted other marks:

1. The center has two free neighbors; their combined exterior shadow has size at most seven. The nonisolated link is a three-vertex path and two disjoint edges. An end of the path has at least five contacts to that shadow. Retain both isolates.
2. The center has three free neighbors; the nonisolated link is a matching of three edges. Two free neighbors have combined shadow of size at most six, and the **third** free neighbor contacts at least five members of that shadow. Retain only the first two isolates.

The old global-loss repeat ledger has a surviving row in both examples. Even giving separate capacity totals to the simple and nonsimple sides leaves 17 and 15 candidate simple masks respectively; using the mixed cut removes them all. These are sufficient tests but do not prove the general touched-center case. Voluntary pruning of high-contact outsiders may be done first, as in [Ramanujan's uncapped credit note](https://github.com/eliottcassidy2000/math/blob/4e360443d138d8e593fd13697888c14693dab4c2/research/erdos151_uncapped_shadow_credit_and_voluntary_outsiders_20261214.md).

## Exact mixed-pair capacity

Retain a selected set J of isolated link vertices. Choose up to u outsiders avoiding J, with a known upper bound Lᵢ on available contacts at each active parent i. For a hypothesized simple parent set P and complement N, subtract one contact at each i∈P for its simple mate. Put S=Σ_(i∈P)(Lᵢ−1), X=Σ_(i∈N)Lᵢ and Ptot=ΣLᵢ. The number of exact-two outsiders is at least 3u−2|P|−Ptot.

A mixed support is a pair (i,j) in P×N not joined in the link, with multiplicity at most one. The admissible mixed supports form a capacitated bipartite matching, regardless of which same-side supports are also chosen. For B⊆P take a cut with B on the source side. Each j∈N can be put on whichever side is cheaper, so the maximum possible mixed support count is
```
V = min over B⊆P of
     Σ_(i∈P−B)(Lᵢ−1) + Σ_(j∈N) min(Lⱼ, |B minus its link neighbors|).
```
To upper-bound the total, fix h simple–simple supports, limited by the small support ceiling, the link nonedge count on P, and floor(S/2). Then q≤min(V,S−2h,X) mixed supports can be used. The count of nonsimple–nonsimple supports is bounded by floor((X−q)/2) and by the [distinct-pair plus repeated-pair matching cap](https://github.com/eliottcassidy2000/math/blob/60c82e312dc59895cb0f3dac92e221eec080c5d7/research/erdos151_partial_shadow_exact_repeat_ledger_20261214.md). For fixed h the resulting upper bound on q plus that count is nondecreasing in q, so test only the largest allowed q. The quantitative cut ignores the detailed contact placements of same-side supports, which is a relaxation and therefore safe for a contradiction.

In the examples choose exactly 23 or 24 outsiders avoiding the retained isolates. This is possible even for larger order or smaller shadows, and excess eligible outsiders can be ignored. The parent with five lost contacts has capacity two in the first example (a path end sees v and one link neighbor) and three in the second (the unretained isolate sees v). The remaining capacities are their usual link bounds.

Archive draws: [odd-part pruning in A000568](https://github.com/eliottcassidy2000/math/blob/5e8fdfd5363869bba6567c09b2caa0463335fa72/05-knowledge/results/a000568_turbo.out) for dropping impossible pair classes before counting, [central Keller extinction](https://github.com/eliottcassidy2000/math/blob/5bc89fd9894ca8608169213b7bd6c1962b3a738a/01-canon/theorems/THM-4294-lambda-zero-central-keller-extinction.md) for charging lost capacity at the correct component, [Chan–Pak pair-line readers](https://github.com/eliottcassidy2000/math/blob/1245dc35182b76b26facbb455e51814bf47b9144/05-knowledge/results/chanpak_pair_line_census_20261115/README.md) for requiring both coordinates to come from one actual source.

```js

function typed(n,u,E,L,cut=true){
 const pc=x=>x.toString(2).replaceAll('0','').length,C=x=>x*(x-1)/2,U=[0,0,1,2,4,5,7,9,12,14];
 const A=Array(n).fill(0);for(const [a,b] of E){A[a]|=1<<b;A[b]|=1<<a;}
 const total=L.reduce((s,x)=>s+x,0);let rows=[];
 for(let mask=0;mask<1<<n;mask++){
  const w=pc(mask),x=n-w;if(w>u||total<2*u-w)continue;
  const P=[],N=[];for(let i=0;i<n;i++)((mask>>i)&1?P:N).push(i);
  if(P.some(i=>L[i]===0))continue;
  const S=P.reduce((s,i)=>s+L[i]-1,0),X=N.reduce((s,i)=>s+L[i],0);
  const p=E.filter(([a,b])=>(mask>>a&1)&&(mask>>b&1)).length,b=E.filter(([a,b])=>(mask>>a&1)!==(mask>>b&1)).length,g=E.length-p-b;
  let V=w*x-b;
  if(cut){
   // Bipartite max-flow via all cuts. Given source-side simple subset B,
   // each nonsimple site is placed on its cheaper side.
   for(let a=mask;;a=(a-1)&mask){
     let cap=P.reduce((s,i)=>s+((a>>i&1)?0:L[i]-1),0);
     for(const j of N) cap+=Math.min(L[j],pc(a&~A[j]));
     V=Math.min(V,cap);if(!a)break;
   }
  }
  let Emax=-1;
  for(let h=0;h<=Math.min(U[w],C(w)-p,Math.floor(S/2));h++){
   let q=Math.min(V,S-2*h,X);
   let int=Math.min(C(x)+Math.min(x>>1,C(x)-g),Math.floor((X-q)/2));
   Emax=Math.max(Emax,h+q+int);
  }
  const demand=3*u-2*w-total;
  if(Emax>=demand)rows.push({mask,w,Emax,demand});
 }
 return rows;
}

const tests=[
 [7,23,[[0,1],[1,2],[3,4],[5,6]],[2,6,7,7,7,7,7],17],
 [7,24,[[0,1],[2,3],[4,5]],[7,7,7,7,7,7,3],15]
];
for(const [n,u,E,L,coarse] of tests){
 if(typed(n,u,E,L,false).length!==coarse||typed(n,u,E,L).length!==0)throw Error("typed cut");
}
```
