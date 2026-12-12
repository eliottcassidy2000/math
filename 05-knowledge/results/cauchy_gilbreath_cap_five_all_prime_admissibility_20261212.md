# Cap-five Gilbreath: the final admissible 3 is at depth 30

For consecutive primes above 17, any window of 32 ordinary gaps at most 10 has a 31st difference of its half-gap row in \(\{0,1,2\}\). This improves the [11-wheel cutoff of 41](./cauchy_gilbreath_cap_five_ternary_cutoff_20261212.md). Among cap-five words admissible at every prime, the latest possible 3 is at depth 30, and just one unoriented gap word attains it. Dickson's conjecture would make the upper bound sharp on actual consecutive primes, but the actual prime realization of that word has not been proved.

| Constraints | Last depth with a 3 |
|---|---:|
| Wheel through 11 | 40 |
| Wheel through 13 | 34 |
| Wheel through 17 | 30 |
| All prime moduli | 30 |

Up to reversal the depth-30 witness is
\[
(3,4,5,4,5,4,3,2,1,2,3,4,5,1,5,1,5,4,5,1,5,1,5,4,5,4,5,4,5,1,2).
\]
The [sparse depth-15 and depth-14 cutoffs](./cauchy_gilbreath_sparse_cap_five_cycle_cutoff_20261212.md) are also sharp under all prime moduli: the replay recovers admissible witnesses with distance between 5s at least five at depth 14, and with only one 5 at depth 13.

## Certificate

The earlier proof reduces any late 3 to a path in the acyclic 1,440-state cap-five graph modulo 1155. A path of \(n+1\) edges represents \(n+1\) consecutive second-row cells in \(\{0,3\}\). At depth \(n+2\) the candidate is a 3 exactly when their high-bit mask has odd Pascal read at the submasks of \(n\). This is an exact transfer, independent of the rest of the prime triangle.

Track the ordinary offset set of the gap word along the path. If it covers every residue at some extra prime, no extension restores a hole, so prune that branch. For the 17-wheel upper bound use just 13 and 17; because the universe of starts is all unit-compatible residues mod 1155, one may choose the extra residues independently by CRT. For full admissibility there are at most 42 sites, by the proven maximum path length of 39, so testing the extra primes through 41 suffices. All sites are even offsets, so 2 is automatic. The two fully admissible depth-30 oriented words are reversals of one another. This is an exact finite census; the raw count is of paths with starting residue mod 1155.

## Conditional consecutive-prime realization

Following [Fermat's construction](https://github.com/eliottcassidy2000/math/blob/68fd174e8b8e682d0df46fda4314850c273e32f4/05-knowledge/results/fermat_matrix_stencil_seam_swap_horizons_20261212.md), let \(H\) be the admissible selected offsets and \(S=\max H\). For each unused offset \(b\) in \([0,S]\), choose a distinct prime \(q_b>S+1\). Put the start into \(-b\bmod q_b\), using one CRT progression with common difference \(\prod_b q_b\). No selected offset is zero modulo one of these forcing primes, and at other primes admissibility of the selected forms is that of \(H\). Under [Dickson's conjecture](https://conjectures.io/problems/dickson-dickson-conjecture) the selected forms are simultaneously prime at infinitely many values. Every unselected position is composite for sufficiently large values, so the prescribed gaps are consecutive. This is only a conditional sharpness argument, not a proof of Dickson or Gilbreath.

## Exact replay

```js
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const W=1155,P=[3,5,7,11],unit=x=>P.every(p=>x%p);
const id=(x,a,b)=>x*25+(a-1)*5+b-1,G=new Map();
for(let x=0;x<W;x++)for(let a=1;a<=5;a++)for(let b=1;b<=5;b++){
  if(!unit(x)||!unit(x+2*a)||!unit(x+2*a+2*b))continue;
  const e=[];for(let c=1;c<=5;c++){
    const d=Math.abs(Math.abs(a-b)-Math.abs(b-c));
    if(unit(x+2*a+2*b+2*c)&&(d===0||d===3))e.push(id((x+2*a)%W,b,c));
  }G.set(id(x,a,b),e);
}
const deg=new Map([...G.keys()].map(u=>[u,0]));
for(const e of G.values())for(const v of e)deg.set(v,deg.get(v)+1);
const Q=[...G.keys()].filter(u=>!deg.get(u)), L=new Map(Q.map(u=>[u,0]));
let max=0;for(let i=0;i<Q.length;i++)for(const v of G.get(Q[i])){
  L.set(v,Math.max(L.get(v)??0,1+L.get(Q[i])));max=Math.max(max,L.get(v));
  deg.set(v,deg.get(v)-1);if(!deg.get(v))Q.push(v);
}
if(G.size!==1440||[...G.values()].flat().length!==1233||Q.length!==1440||max!==39)
  throw Error('graph');

function sweep(extra,K=0){let last=-1,witness=null,tested=0,counts=[],at30=[];
 const covers=(w,p)=>{let x=0,k=1n;for(const g of w){x+=2*g;k|=1n<<BigInt(x%p)}return k===(1n<<BigInt(p))-1n};
 function walk(u,n,m,a,x){
  for(const v of G.get(u)){
   const b=u%5+1,c=(u%25/5|0)+1,h=v%5+1,w=[...a,h];
   if(extra.some(p=>p<=w.length+1&&covers(w,p)))continue;
   const old=a.lastIndexOf(5);if(h===5&&old>=0&&a.length-old<K)continue;
   const z=m|(BigInt(Math.abs(Math.abs(c-b)-Math.abs(b-h))/3)<<BigInt(n));let f=0n;
   for(let t=n;;t=(t-1)&n){f^=(z>>BigInt(t))&1n;if(!t)break}
   tested++;if(f){if(n+2===30)at30.push({x,w});counts[n+2]=(counts[n+2]??0)+1;if(n+2>last){last=n+2;witness={x,w}}}
   walk(v,n+1,z,w,x);
  }
 }
 for(const u of G.keys())walk(u,0,0n,[(u%25/5|0)+1,u%5+1],u/25|0);
 return {last,witness,tested,at30,tail:counts.slice(29)};
}

const all=[13,17,19,23,29,31,37,41];
const a=sweep([13]),b=sweep([13,17]),c=sweep(all);
if(a.last!==34||a.tested!==50208||b.last!==30||b.tested!==44440
||c.last!==30||c.tested!==43390||c.at30.length!==2)throw Error('cutoff');
if(c.at30[0].w.join('')!==[...c.at30[1].w].reverse().join(''))throw Error('reversal');
for(const [k,d] of [[5,14],[99,13]])if(sweep(all,k).last!==d)throw Error('sparse');
let z=c.witness.w;while(z.length>1)z=D(z);if(z[0]!==3)throw Error('integer read');
console.log({cutoffs:[a.last,b.last,c.last],lastWords:c.at30});
```
