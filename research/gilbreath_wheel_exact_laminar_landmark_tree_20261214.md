# Nested exact landmarks admit a wheel tree decoder

The [four-interval decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/b1e756f00284332e3f672ea6adfce607aae5b766/cards/marked-ray-escape/gilbreath-wheel-chain-four-interval-state.md) and [symbolic inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/e5d02f95b85a0b811a1383e113fcaa9912981fb4/cards/marked-ray-escape/gilbreath-symbolic-wheel-inverse-disjoint-spans.md) handle disjoint landmark spans. At a **fixed radius**, disjointness can be weakened to laminarity: spans can be nested to arbitrary depth. An exact child span leaves its parent's arithmetic phase and four interval bounds unchanged. It returns just an optimum indexed by its entry phase.

## Fixed-radius recurrence

Let the prescribed spans consist of nested or pairwise disjoint intervals of driver slots, include the full span, and preserve the exact original sum on each. Deduplicate equal spans. Use the containment tree. Fix one tuple of missed wheel residues, the original prefix offsets, perturbation radius k, and one plus/minus label per driver. The objective is the sum of the plus perturbations over the whole tape.

For a node, fix its incoming perturbation phase p mod W. The node returns the maximal objective obtainable in it, subject to zero exact total perturbation on exit; allow −infinity for impossibility. Process its slots in order, treating maximal proper children as indivisible steps. Within the node maintain four interval bounds for the sums on its *free* slots in the two sign groups and a scalar score from completed children.

* At a free slot append the allowed W-step interval for each trial driver residue. Update the proper pair of bounds, and check the wheel at the new physical prefix offset using p plus the sum of the lower endpoints.
* At a child step, look up its optimum at p plus that same current residue. Add the result to the child score. **Do not** change a bound or a phase: the child has zero exact total.
* If two histories give identical bounds, keep the larger completed-child score. More generally a state with the same two lowers, both larger uppers, and no smaller child score dominates. At the end intersect the plus rail with the reflected minus rail and add the maximum member to the accumulated score.

Why the child lookup does not hide a higher-digit constraint: the child's admissibility uses only absolute **residue**, so any exact entry displacement with its looked-up residue gives the same local problem. And the child has exact zero total, so all later free slots still have the same folded-sum intervals. For the same reason any feasible distribution of the free totals along the selected residue word retains all child-entry phases. Backtrack the two rail totals and the stored child witnesses to obtain a single integer perturbation. Reject a forbidden entry phase at each node, including the root, and use the actual baseline offset of the child's first vertex rather than pretending every span starts at zero.

## Size and scope

If a node has r free slots, for given k the two lower sums each have O(1+rW) offsets from their unrounded sum. With those lower sums fixed, each width has at most r+1 possibilities: each driver width differs by at most a single W unit as its residue changes. Thus there are at most O((1+rW)^2(r+1)^2) states, storing only one child score per quadruple. A child-only node has one such state per entry phase. Iterating W entry phases and at most W residue choices per free transition gives a polynomial in numerical W and the number of slots and spans, independent of numeric radius in arithmetic-operation count. The fixed missed residue tuple can be enumerated outside the tree.

This does not handle genuinely crossing span equations: treating one as an atomic child would erase its interior intersection with the other. It also does not yet give a magnitude-independent **symbolic inverse** for nested spans: unlike a disjoint outer sum of two-slope envelopes, a child's value function is added inside a maximization over the parent's free-slot phases. Finally this is a wheel-admissibility algorithm, not a prime-tuple realization theorem.

Atlas draws: [fixed-short ledgers](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fixed-fiber-ledger) retain the entry residue while contracting exact spans; [height-volume envelopes](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/height-volume-envelope) maximize on each such fiber before combining it; [adaptive pivot charging](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/adaptive-pivot-charging) suggests dropping accumulated scores that cannot improve a continuation.

## Replay

The following exact search checks 3,072 small cases with prime and composite wheels against direct positive-gap enumeration. Of these, 1,873 have more than two landmark spans and 681 are feasible at the tested radius. This replay retains only the best score at identical quadruples; dominance beyond equality is optional.

```js
const mod=(x,m)=>(x%m+m)%m;
function laminar(d,sign,W,pr,a,k,spans){
 const n=d.length,H=[0];for(let i=0;i<n;i++)H.push(H.at(-1)+2*d[i]);
 const valid=(i,ph)=>pr.every(p=>mod(H[i]+2*ph-a,p)!==0);
 const nodes=spans.map(([l,r])=>({l,r,kids:[],M:[]}));
 for(const x of nodes){
  let parent;
  for(const y of nodes)if(y!==x&&y.l<=x.l&&x.r<=y.r&&(!parent||y.r-y.l<parent.r-parent.l))parent=y;
  if(parent)parent.kids.push(x);
 }
 const root=nodes.find(x=>x.l===0&&x.r===n);
 function run(x){
  for(const y of x.kids)run(y);
  const byStart=new Map(x.kids.map(y=>[y.l,y]));
  for(let phase=0;phase<W;phase++){
   if(!valid(x.l,phase)){x.M[phase]=-Infinity;continue;}
   let S=new Map([["0,0,0,0",[0,0,0,0,0]]]);
   for(let i=x.l;i<x.r;){
    const child=byStart.get(i);
    if(child){
     for(const [key,v] of S){
      const val=child.M[mod(phase+v[0]+v[2],W)];
      if(val===-Infinity)S.delete(key);else v[4]+=val;
     }
     i=child.r;continue;
    }
    const T=new Map(),lo=Math.max(-k,1-d[i]);
    for(const v of S.values())for(let r=0;r<W;r++){
     const L=lo+mod(r-lo,W),U=k-mod(k-r,W);if(L>U)continue;
     const z=v.slice(),j=sign[i]>0?0:2;z[j]+=L;z[j+1]+=U;
     if(!valid(i+1,mod(phase+z[0]+z[2],W)))continue;
     const key=z.slice(0,4).join(",");
     if(!T.has(key)||T.get(key)[4]<z[4])T.set(key,z);
    }
    S=T;i++;
   }
   let best=-Infinity;
   for(const [L,U,R,V,score] of S.values())if(mod(L+R,W)===0){
    const a=Math.max(L,-V),b=Math.min(U,-R);
    if(a<=b)best=Math.max(best,b+score);
   }
   x.M[phase]=best;
  }
 }
 run(root);return root.M[0];
}
function brute(d,s,W,pr,a,k,spans){
 let D=[0],H=[0],best=-Infinity;
 for(const x of d)H.push(H.at(-1)+2*x);
 function valid(i){return pr.every(p=>mod(H[i]+2*D[i]-a,p)!==0)&&spans.every(([l,r])=>r!==i||D[l]===D[r]);}
 if(!valid(0))return best;
 function go(i,T){
  if(i===d.length){best=Math.max(best,T);return;}
  for(let z=Math.max(-k,1-d[i]);z<=k;z++){
   D[i+1]=D[i]+z;if(valid(i+1))go(i+1,T+(s[i]>0?z:0));
  }
 }
 go(0,0);return best;
}
let seed=9574,nested=0,feasible=0;
const R=m=>(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>10)%m);
for(let t=0;t<3072;t++){
 const n=3+R(5),d=Array.from({length:n},()=>1+R(5)),s=d.map(()=>R(2)?1:-1);
 const P=[[3],[5],[3,5]][R(3)],W=P.reduce((a,b)=>a*b,1),a=R(W),k=R(3),X=[[0,n]];
 function marks(l,r){
  if(r-l<2)return;
  const a=l+R(r-l),b=a+1+R(r-a);
  if(a===l&&b===r)return;
  X.push([a,b]);if(R(3))marks(a,b);if(R(3))marks(l,a);if(R(3))marks(b,r);
 }
 marks(0,n);nested+=+(X.length>2);
 const v=laminar(d,s,W,P,a,k,X),b=brute(d,s,W,P,a,k,X);
 if(v!==b)throw Error(JSON.stringify({d,s,W,P,a,k,X,v,b}));
 feasible+=+(v!==-Infinity);
}

if(nested!==1873||feasible!==681)throw Error("replay totals");
```
