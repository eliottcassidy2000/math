# Crossing wheel spans with a tree quotient have a symbolic inverse

The [laminar wheel decoder](https://github.com/eliottcassidy2000/math/blob/dc253b060846376964a340b1d1b0299eacacc22a/research/gilbreath_laminar_fixed_span_wheel_decoder_20261214.md) uses nested span boundaries. The [fixed-word flow inverse](https://github.com/eliottcassidy2000/math/blob/9ff3b7b35892a565198fc79569a8f419a282eaa1/research/gilbreath_fixed_wheel_word_overlapping_span_symbolic_radius_by_flow_slopes_20261214.md) handles overlapping boundaries after the wheel phases are selected. There is another exact case: **crossing spans with unknown phases whose prefix quotient is a tree**. This also has a magnitude-independent symbolic inverse.

## Eliminate the exact equations first

Write z_i for prefix perturbations, with z_0=0. An exact span lock is z_r−z_l=T. Use the graph of these equalities to test consistency and assign fixed potentials t_i; then z_i=X_{c(i)}+t_i, where c(i) is its component. Choose t_0=0. The wheel constraints give an allowed subset of the W phases of each X_c, by intersecting the conditions from every original prefix it represents. Keep the same missed-residue tuple at every position.

The physical gap perturbation is z_(i+1)−z_i. A driver within one component is now constant and is tested exactly. For drivers between components, orient each corresponding unordered pair once, intersect the rounded-free integer difference bounds in that orientation, and sum the signed objective coefficients on that edge. Multiple drivers on one pair yield a single interval [L_e,U_e] and one coefficient c_e. The objective is a fixed potential constant plus Σ c_e Δ_e, where Δ_e is the oriented component difference. The underlying simple graph is connected because the prefix order was a path. The crossing locks [0,2] and [1,3], for instance, reduce to a single edge with three original drivers.

When the simple graph is a tree, its edge differences are independent given the exact root and the component residues. On edge e with parent phase x and child phase y, intersect [L_e,U_e] with the corresponding W-rail; reject if empty. Pick the upper endpoint when c_e>=0 and the lower endpoint otherwise. The standard tree DP maximizes the sum, taking a maximum over y for each x and adding child contributions. The time for fixed radius and a fixed missed tuple is O(edges times W^2), besides building the allowed phase table and intervals. Backtracking yields the phase assignment and actual edge differences simultaneously, then integrates from the exact root. No claim is made for quotient cycles: on a cycle the differences must close, so independent edge optima can disagree.

## Symbolic first radius without numerical binary search

For each radius k the unrounded edge lower endpoint is the max of a constant and a line of slope −1; the upper endpoint is the min of a constant and a line of slope +1. This follows because each individual driver's box is [max(1−d_i,−k),k]; reversing orientation swaps and negates the endpoints. Parallel driver bounds keep the same form, taking the most restrictive intercept. A missing constant can be treated as infinite.

Test top phases k=Wq+W−1. Divide q into O(edges) integer sectors at these physical endpoint switches. Within one sector, rounding an endpoint onto a prescribed phase-difference rail changes its intercept but **not its slope** in q. Each edge and each of its W relative phases is therefore feasible from at most one activation threshold within a sector; the comparison is between a nonincreasing lower and nondecreasing upper bound. Include the minimum radius for any fixed within-component drivers as one extra global event; positivity violations independent of k are impossible at every radius.

Between thresholds the feasible residue assignments do not change. Every feasible assignment's affine objective has the **same slope**, the sum of the edge slopes selected by the signs of their objective coefficients. One tree DP at the start of the interval determines the best intercept for its whole duration. Solve one affine inequality to locate the first block meeting the target. The number of DP calls is bounded by a polynomial in the edge count and numerical W, not by the magnitude of the gap or radius. Test at most O(log W) residues in the winning block by monotonicity to recover the smallest integer radius. If no block works after the final physical sector and all activations, there is no admissible solution (or the single affine inequality determines a later block directly). Competing missed-residue tuples can be evaluated separately.

This solves an exact arithmetic feasibility and optimization problem for unknown wheel phases on a quotient tree. It neither optimizes simultaneous extra signed quotas on overlapping spans nor asserts prime realization.

Archive routes: [fixed-short fiber ledgers](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fixed-fiber-ledger) fixes which exact offsets survive contraction; [height-volume envelopes](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/height-volume-envelope) chooses a rail optimum only after the two endpoints' phases agree; [missed interactions](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/hidden-mixed-direction) identifies cycle closure as the extra relation deleted by independent edge tests.

## Fixed-radius exact replay

The following verifies phase optimization against positive-gap enumeration on 2,668 eligible small instances, 2,051 with crossing locks. It also counts 533 feasible cases. The replay tests the fixed-radius recurrence; the symbolic procedure follows from the sector and activation argument above.

```js
const mod=(x,w)=>(x%w+w)%w;
function forest(d,s,W,ps,a,k,locks){
 const n=d.length+1,H=[0];for(const v of d)H.push(H.at(-1)+2*v);
 const eq=Array.from({length:n},()=>[]);
 for(const [l,r,T] of locks){eq[l].push([r,T]);eq[r].push([l,-T]);}
 const comp=Array(n).fill(-1),pot=Array(n).fill(0);
 let m=0;
 for(let r=0;r<n;r++)if(comp[r]<0){
   comp[r]=m++;const q=[r];
   for(let z=0;z<q.length;z++){
    const i=q[z];for(const [j,t] of eq[i]){
     if(comp[j]<0){comp[j]=comp[i];pot[j]=pot[i]+t;q.push(j);}
     else if(pot[j]!==pot[i]+t)return -Infinity;
    }
   }
 }
 const ok=Array.from({length:m},()=>Array(W).fill(true)),E=new Map();
 let C=0;
 for(let i=0;i<n;i++)for(let x=0;x<W;x++)if(ps.some(p=>mod(H[i]+2*(pot[i]+x)-a,p)===0))ok[comp[i]][x]=false;
 for(let i=0;i<n-1;i++){
  const A=comp[i],B=comp[i+1],p=pot[i+1]-pot[i],lo=Math.max(-k,1-d[i]),hi=k,c=+(s[i]>0);
  C+=c*p;
  if(A===B){if(p<lo||p>hi)return -Infinity;continue;}
  const u=Math.min(A,B),v=Math.max(A,B),key=u+","+v,o=E.get(key)||{u,v,l:-Infinity,h:Infinity,c:0};
  if(A<B){o.l=Math.max(o.l,lo-p);o.h=Math.min(o.h,hi-p);o.c+=c;}
  else{o.l=Math.max(o.l,p-hi);o.h=Math.min(o.h,p-lo);o.c-=c;}
  if(o.l>o.h)return -Infinity;
  E.set(key,o);
 }
 if(E.size!==m-1)return null;
 const adj=Array.from({length:m},()=>[]);
 for(const o of E.values()){adj[o.u].push([o.v,o]);adj[o.v].push([o.u,o]);}
 function go(u,parent){
  const ans=ok[u].map(z=>z?0:-Infinity);
  for(const [v,o] of adj[u])if(v!==parent){
    const F=go(v,u);
    for(let x=0;x<W;x++)if(ans[x]>-Infinity){
     let q=-Infinity;
     for(let y=0;y<W;y++)if(F[y]>-Infinity){
      const d=mod((u===o.u?y-x:x-y),W),l=o.l+mod(d-o.l,W),h=o.h-mod(o.h-d,W);
      if(l<=h)q=Math.max(q,F[y]+o.c*(o.c<0?l:h));
     }
     ans[x]+=q;
    }
  }
  return ans;
 }
 return C+go(0,-1)[0];
}
function brute(d,s,W,ps,a,k,L){
 let z=[0],h=[0],best=-Infinity;
 for(const x of d)h.push(h.at(-1)+2*x);
 function go(j,t){
   if(ps.some(p=>mod(h[j]+2*z[j]-a,p)===0)||L.some(([l,r,T])=>j===r&&z[r]-z[l]!==T))return;
   if(j===d.length){best=Math.max(best,t);return;}
   for(let x=Math.max(1-d[j],-k);x<=k;x++){z[j+1]=z[j]+x;go(j+1,t+(s[j]>0?x:0));}
 }
 go(0,0);return best;
}
let seed=233201,cases=0,cross=0,finite=0;
const R=m=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>12)%m;
for(let test=0;test<3072;test++){
 const n=3+R(5),d=Array.from({length:n},()=>1+R(5)),s=d.map(()=>R(2)?1:-1),ps=[[3],[5],[3,5]][R(3)],W=ps.reduce((x,y)=>x*y,1),a=R(W),k=R(3);
 const typ=R(3),poss=[[],[[0,2,0],[1,3,0]],[[0,2,1],[1,3,-1]]][typ].slice();
 if(R(2))poss.push([0,3,R(3)-1]);
 if(R(2))poss.push([n-1,n,R(3)-1]);
 const q=forest(d,s,W,ps,a,k,poss);
 if(q!==null){
  if(q!==brute(d,s,W,ps,a,k,poss))throw Error(JSON.stringify({d,s,W,a,k,poss,q}));
  cases++;cross+=+(typ!==0);finite+=+(q!==-Infinity);
 }
}

if(cases!==2668||cross!==2051||finite!==533)throw Error("replay totals");
```
