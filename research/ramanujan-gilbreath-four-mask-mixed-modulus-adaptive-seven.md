# Changing the modulus after a reply lowers the four-read ceiling from 11 to 7

The [fixed-modulus frontier](https://github.com/eliottcassidy2000/math/blob/1eff0a0d22182da4cdb9e920498fb29d2e19aea8/research/ramanujan-gilbreath-four-mask-adaptive-modulus-frontier.md) and [independent feedback-only analysis](https://github.com/eliottcassidy2000/math/blob/c63044eeab485024f7e3fafd4d722407e0dd613c/research/gilbreath-four-mask-feedback-only-moduli.md) hold one modulus throughout. Keep the same address-and-guard rows and one arbitrary wrong symbol, but now allow a choice of modulus at each read. Minimize the **largest** modulus used by any branch.

- Four adaptive reads need largest modulus **7**, and just **4 and 7** suffice. The only two-modulus menus with maximum 7 that work are {4,7}, {5,7}, {6,7}. Even allowing every modulus 2 through 6 in one protocol does not work.
- Four fixed reads still need largest modulus **11**, even when their moduli may differ. A mixed fixed bank at that ceiling is (q,s,S) = (5,11,6), (5,13,9), (8,14,15), (11,13,15). All six pair projections are injective.
- Three reads still require largest modulus 17: as before the very first question must be injective, or the two remaining queries have to handle two fresh candidates on some first-answer branch.

The mixed adaptive protocol works because the query at a branch can change its partition structure as well as its address. At cap seven a winning {4,7} protocol starts with (q,s,S)=(7,9,7). Independently replaying all masks and all feasible no-lie/one-lie histories accepts all 280 complete transcripts. Its depth is at most four in every branch. Fixed queries with individually varied moduli do not get the same advantage.

## Checks

For adaptive feedback, the disjoint fresh/spent update stays the same. A query with a different modulus can have the same nonempty bins as another; the lower modulus is then at least as good, since all extra empty-answer branches have the same successor. The replay keeps the empty-bin flag explicitly, so it only identifies equivalent answer branches; it checks outcomes using the actual chosen modulus. For safety the actual mixed search uses only the ordinary disjoint-state recursion and the two-round impossibility with two fresh masks; it **does not** use the fixed-q sphere pruning.

For a fixed four-bank, make one vertex per allowed unlabeled partition and connect two vertices iff every cross-bin intersection has size at most one. This is the literal two-report recovery graph from the [original fixed bank](https://github.com/eliottcassidy2000/abstract-structures/blob/25beee2bd7192c4f4ef7923f9ebe991102349871/research/gilbreath-four-mask-modulus-first-three-four-read-threshold.md), now pooling all permitted moduli. At ceiling 10 its 125 vertices have no K4; at ceiling 11 the displayed witness supplies one.

## Exact adaptive replay (with mixed-alphabet-safe pruning)

```js
function solve(q,L,P){
 let rr=new Map();for(let p of P)for(let s=0;s<16;s++)for(let S=0;S<16;S++){let key=[];let bins=new Uint16Array(p);for(let x=0;x<16;x++){let v=1;for(let j=0;j<4;j++)if((S&x)>>j&1)v=v*Math.max(1,s+1-4*j)%p;key.push(v);bins[v]|=1<<x;}let k=[...bins].filter(Boolean).sort((a,b)=>a-b).join(",") + (bins.includes(0) ? ":empty" : ":full");if(!rr.has(k))rr.set(k,{q:p,s,S,bins:[...bins],cs:q-bins.filter(Boolean).length+p});}
 let rows=[...rr.values()].sort((a,b)=>a.cs-b.cs);
 let pc=new Uint8Array(65536);for(let a=1;a<65536;a++)pc[a]=pc[a>>1]+(a&1);
 let M=Array.from({length:L+1},()=>new Map()),nodes=0;
 function g(F,E,k){
  if(pc[F|E]<=1)return -2;if(!k)return -1;
  let key=F*65536+E, old=M[k].get(key);if(old!==undefined)return old;
  nodes++;let ans=-1;
  if(!(k===2&&pc[F]>1)){
   rowsloop: for(let i=0;i<rows.length;i++){
    let r=rows[i];for(let b=0;b<r.bins.length;b++){let bin=r.bins[b],f=F&bin,e=(E&bin)|(F&~bin);if(f|e)if(g(f,e,k-1)===-1)continue rowsloop;}
    ans=i;break;
   }
  }
  M[k].set(key,ans);return ans;
 }
 let k=g(65535,0,L);
 function tree(F,E,t){let i=g(F,E,t);if(i===-2)return 31-Math.clz32(F|E);if(i===-1)return null;let {q:p,s,S,bins}=rows[i],kids={};for(let a=0;a<bins.length;a++){let b=bins[a],f=F&b,e=(E&b)|(F&~b);if(f|e)kids[a]=tree(f,e,t-1);}return {q:p,s,S,kids};}
 return {q,L,rows:rows.length,nodes,yes:k!==-1,root:k<0?null:[rows[k].s,rows[k].S],tree:k<0?null:tree(65535,0,L)};
}
for(let q=2;q<=7;q++)
 console.log(q,solve(q,4,Array.from({length:q-1},(_,i)=>i+2)).yes);
for(let q=2;q<7;q++) console.log([q,7],solve(7,4,[q,7]).yes);
```

The interpretation remains a finite audit of abstract masked ratios, not an estimate for the prime gaps supplying the original tape.
