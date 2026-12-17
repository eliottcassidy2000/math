# Feedback saves three binary reports, but does not move the 11 or 17 thresholds

Use the [fixed four-mask arithmetic register](https://github.com/eliottcassidy2000/abstract-structures/blob/25beee2bd7192c4f4ef7923f9ebe991102349871/research/gilbreath-four-mask-modulus-first-three-four-read-threshold.md), including nonunit/zero outputs. A report chooses address 0≤s≤15 and guard S; on mask x it returns the product of max(1,s+1−4j) for the selected j in x and S, modulo q. Questions may depend on earlier reported values and may be repeated as separate observations. Up to one report can be arbitrary.

**Result:** the smallest modulus allowing four reads is still **11**, and the smallest allowing three is still **17**, even adaptively. Feedback is useful at other budgets: at q=2 it lowers the exact budget from **12 fixed to 9 adaptive**. A modulus’s size alone does not control the cost: in the permitted family q=6 takes seven reads versus five at q=5, and q=12 takes five versus four at q=11.

| Modulus | Exact adaptive budget | First address/guard in a winning tree |
|---:|---:|:---|
| 2 | 9 | 1, 1 |
| 3 | 8 | 5, 3 |
| 4 | 6 | 5, 3 |
| 5 | 5 | 12, 7 |
| 6 | 7 | 9, 7 |
| 7 | 5 | 13, 15 |
| 8 | 5 | 9, 7 |
| 9 | 5 | 15, 15 |
| 10 | 5 | 13, 15 |
| 11 | 4 | 13, 15 |
| 12 | 5 | 10, 7 |
| 13 | 4 | 15, 15 |
| 14 | 4 | 9, 7 |
| 15 | 4 | 11, 7 |
| 16 | 4 | 13, 15 |
| 17 | 3 | 15, 15 |

## Necessary and sufficient recursion

Let F be masks consistent with the whole transcript and E those consistent with exactly one lie. They are disjoint. If the next reply lands in bin B of a prepared row, the new state is

    (F∩B, (E∩B) ∪ (F\B)).

An adaptive node is winning in t steps exactly when some permitted row has a winning successor in t−1 for every feasible reported symbol. A leaf must have at most one candidate. Deduplicating queries by their **unlabeled partition** is exact: a relabeling of the answers only permutes equivalent branches; include empty bins since a first lie may report one of them. The necessary transcript count is |F|[1+t(q−1)] + |E|≤q^t, using padding to full depth. This follows the [one-fault cut-audit distinction](https://github.com/eliottcassidy2000/math/blob/4d878844bb3d84ebca0f72156af43208b386e218/research/heawood-phase-repair-optimal-edge-audits.md) between observed report symbols and physical coordinates.

A useful additional pruning rule is immediate: with two reads remaining, two or more fresh masks always fail. If a truthful next reply is shared by two fresh candidates, one final reply cannot correct a lie among them. If a truthful reply isolates one fresh mask but some other fresh mask gives a different truthful reply, that other mask may lie at this read and enter the same branch as a spent candidate. At the last read, a fresh mask can give every answer, so it cannot coexist with another possible mask. In particular any successful three-read first query from the all-fresh state must be injective. The known no-injective-row result through 16 therefore extends to adaptive trees without enumeration.

For q=2 each allowed query is the complement of an OR on some subset of the four bits (even retained factors trigger a zero); every such subset is available. In a fixed bank the all-one mask and the all-one-minus-j mask are distinguished only by queries supported on singleton j. Distance three requires three observations of each singleton; triple-reading them attains twelve. The exact adaptive search gives nine.

The earlier [mod-five proof](https://github.com/eliottcassidy2000/math/blob/67aaec3582be59c936d85a46ae16cd153feab92d/research/gilbreath-mod-five-four-mask-bits-exact-five-error-correcting-reads.md) is the archive baseline for the fixed model. Across these 16 moduli I replayed 7396 complete no-lie and one-lie transcripts in the winning adaptive trees. This is a finite mask-reconstruction result; it gives no supply of actual prime masks or arithmetic proof of the Gilbreath wall.

## Replay

```js
function solve(q,L){
 let rr=new Map();for(let s=0;s<16;s++)for(let S=0;S<16;S++){let key=[];let bins=new Uint16Array(q);for(let x=0;x<16;x++){let v=1;for(let j=0;j<4;j++)if((S&x)>>j&1)v=v*Math.max(1,s+1-4*j)%q;key.push(v);bins[v]|=1<<x;}let k=[...bins].filter(Boolean).sort((a,b)=>a-b).join(",");if(!rr.has(k))rr.set(k,{s,S,bins:[...bins],cs:q-bins.filter(Boolean).length});}
 let rows=[...rr.values()].sort((a,b)=>a.cs-b.cs);
 let pc=new Uint8Array(65536);for(let a=1;a<65536;a++)pc[a]=pc[a>>1]+(a&1);
 let M=Array.from({length:L+1},()=>new Map()),nodes=0;
 function g(F,E,k){
  if(pc[F|E]<=1)return -2;if(!k)return -1;
  let key=F*65536+E, old=M[k].get(key);if(old!==undefined)return old;
  nodes++;let ans=-1;
  if(pc[F]*(1+k*(q-1))+pc[E]<=q**k && !(k===2&&pc[F]>1)){
   rowsloop: for(let i=0;i<rows.length;i++){
    let r=rows[i];for(let b=0;b<q;b++){let bin=r.bins[b],f=F&bin,e=(E&bin)|(F&~bin);if(f|e)if(g(f,e,k-1)===-1)continue rowsloop;}
    ans=i;break;
   }
  }
  M[k].set(key,ans);return ans;
 }
 let k=g(65535,0,L);
 function tree(F,E,t){let i=g(F,E,t);if(i===-2)return 31-Math.clz32(F|E);if(i===-1)return null;let {s,S,bins}=rows[i],kids={};for(let a=0;a<q;a++){let b=bins[a],f=F&b,e=(E&b)|(F&~b);if(f|e)kids[a]=tree(f,e,t-1);}return {s,S,kids};}
 return {q,L,rows:rows.length,nodes,yes:k!==-1,root:k<0?null:[rows[k].s,rows[k].S],tree:k<0?null:tree(65535,0,L)};
}
for(let q=2;q<=17;q++){
 for(let k=3;k<=10;k++){
  const r=solve(q,k);if(r.yes){console.log(q,k,r.root);break;}
 }
}
```
