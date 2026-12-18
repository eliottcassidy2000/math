# Depth-31 repair square: exact noncore obstruction counts through four switches

Begin with the [named repair square](https://github.com/eliottcassidy2000/math/blob/cc98a21c3f25cb1354b5874ad90333f327c2ee9c/research/heraclitus-gilbreath-hub-depth31-two-switch-repair-square.md) and its [167 individually legal binary additions](https://github.com/eliottcassidy2000/abstract-structures/blob/5ffb175ae9736296e9da552c76d00101705ead5e/abstract-concepts/gilbreath-depth31-repair-square-single-switch-stabilizer.md). Only use different physical choice blocks, not two competing “binary” switches at the same block.

There are exactly **60 pairs, 114 triples, and 118 quadruples** that are inclusion-minimal obstructions to retaining a common phase at every noncore guard. Here “minimal” means every proper subset preserves that common-phase requirement across the whole guard bank. The counts track the common-phase condition; each chosen switch preserves the core labels by itself, but the counts do not additionally require preservation of those labels at all corners of every counted obstruction.

### A four-way failure that does preserve every core label

At returns and blocks (5,2), (6,2), (8,2), and (11,3), switch from alternative 0 to 1. The original repair square omits exactly the four residues 159, 324, 391 and 440 mod 727. These switches add respectively 440, 159, 324 and 391, each acting on just one of the original vacancies. No proper subbox loses a common phase at any noncore guard. With all four active, each original core corner covers the full field mod 727. The original three core labels still hold at all 64 corners of the enlarged binary box. Thus checking every triple does not certify the 6-dimensional box, even when the four repair labels themselves are untouched.

### Counting argument

For each noncore guard, keep the list R of residues missing from the anchor union. An added alternative only enlarges the union, because its old value is still an allowed setting. The new residues are precisely the union of its single-switch additions: all choice blocks of each word have fixed endpoint coordinates and fixed advance. Thus each switch gives a subset of R. A set of switches fails that guard iff its subsets cover R. One switch adds at most nine physical offsets, so obstructions of size at most four involve only guards with at most 36 missing residues and primes up to the old union size plus 36. This includes all primes above the single-word automatic cutoff which could matter for these boxes. Below it restrict to the individually depth-31 permissive bank, omitting the three core primes.

Pairs and triples are tested by union of their residue masks. After excluding their global supersets, find quadruples by branching on a currently uncovered residue and trying every switch that covers it. Every minimal cover contains a branch for that residue and cannot finish at fewer than four choices. Sort the labels to count each set just once, even if there are several branches or guards witnessing it. The quadruple counts by guard are 727:48, 887:4, 1039:4, 1201:18, 1259:36, 1279:8. They are disjoint at this order. This is the marked residue-cover formulation, not enumeration of prime runs or a claim that all larger obstructions have been classified.

### Replay

Regenerate `blocks` from the [five-block compiler](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md). Use `prep` from the [capacity and window-loss replay](https://github.com/eliottcassidy2000/math/blob/946af243699e7a71906a5e8a76455c873535ff16/research/gilbreath-hub-window-loss-transversals-and-eighteen-return.md). In the code alternative and array indices are zero-based unless output as named return/block labels.

```js
function bank31(blocks,U,core,dd){
 const P=[]; const rows=[];
 for(let p=2;p<=U.length+4*dd;p++)if(P.every(q=>p%q)){
  P.push(p);if(p<17||core.includes(p))continue;
  const bad=new Uint8Array(p);for(const o of U)bad[o%p]=1;const rs=[];
  bad.forEach((v,i)=>{if(!v)rs.push(i);});
  if(rs.length>4*dd||(p<=5581&&prep(p).max<31))continue;
  if(!rs.length)throw Error("base invalid");
  rows.push([p,rs]);
 }
 return rows;
}
function records(X){
 const {blocks,O,U,U0,WW,core,rad,S,target}=X;
 const B=blocks.filter(b=>b.length>1),base=new Set(U);
 const moves=[];
 for(let j=0;j<31;j++)for(let k=0;k<5;k++)if(k!==4||j!==6&&j!==7){
  const old=Math.floor(WW[j]/S[k])%rad[k];
  for(let v=0;v<rad[k];v++)if(v!==old){
   const add=B[k][v].map(x=>x+60060*j).filter(o=>!base.has(o));
   const del=B[k][old].filter(x=>!B[k][v].includes(x)).map(x=>x+60060*j);
   moves.push({j,k,old,v,add,del});
  }
 }
 const dd=Math.max(...moves.map(m=>m.add.length));
 const bank=bank31(blocks,U,core,dd);
 function labels(V){
  let sig=[];
  for(let c=0;c<4;c++){
   const off=WW.slice();off[6]+=2*(c>>1);off[7]+=c&1;
   for(const m of V)off[m.j]+=(m.v-m.old)*S[m.k];
   const row=off.flatMap((w,j)=>O[w].map(o=>o+60060*j));
   sig.push(core.map(p=>new Set(row.map(o=>o%p)).size===p));
  }
  return JSON.stringify(sig)===JSON.stringify(target);
 }
 const T=moves.filter(m=>labels([m])).map((m)=>({...m,hit:bank.map(([p,R])=>{
   let z=0n;for(const o of m.add){const i=R.indexOf(o%p);if(i>=0)z|=1n<<BigInt(i);}return z;
 })}));
 const F=bank.map(([,R])=>(1n<<BigInt(R.length))-1n),good=T.filter(x=>x.hit.every((z,i)=>z!==F[i]));
 const pairs=new Map, triples=new Map;
 const cmp=(a,b)=>a.j!==b.j||a.k!==b.k;
 for(let j=0;j<bank.length;j++){
  const V=good.map((m,i)=>[i,m]).filter(a=>a[1].hit[j]);
  for(let i=0;i<V.length;i++)for(let k=i+1;k<V.length;k++)if(cmp(V[i][1],V[k][1])&&(V[i][1].hit[j]|V[k][1].hit[j])===F[j]){
   const key=V[i][0]+":"+V[k][0];const a=pairs.get(key)??[];a.push(bank[j][0]);pairs.set(key,a);
  }
 }
 for(let j=0;j<bank.length;j++){
  const V=good.map((m,i)=>[i,m]).filter(a=>a[1].hit[j]);
  for(let i=0;i<V.length;i++)for(let k=i+1;k<V.length;k++)if(cmp(V[i][1],V[k][1])&&!pairs.has(V[i][0]+":"+V[k][0]))
   for(let l=k+1;l<V.length;l++){
    if(!cmp(V[i][1],V[l][1])||!cmp(V[k][1],V[l][1])||pairs.has(V[i][0]+":"+V[l][0])||pairs.has(V[k][0]+":"+V[l][0]))continue;
    if((V[i][1].hit[j]|V[k][1].hit[j]|V[l][1].hit[j])!==F[j])continue;
    const k0=V[i][0]+":"+V[k][0]+":"+V[l][0],a=triples.get(k0)??[];a.push(bank[j][0]);triples.set(k0,a);
   }
 }
const fours=new Map;
for(let j=0;j<bank.length;j++){
 const V=good.map((m,i)=>[i,m]).filter(a=>a[1].hit[j]);
 if(!V.length||V.reduce((z,v)=>z|v[1].hit[j],0n)!==F[j])continue;
 const L=bank[j][1].map((_,i)=>V.filter(a=>a[1].hit[j]&(1n<<BigInt(i))));
 function go(v,hit){
  if(hit===F[j]){
   if(v.length!==4)return;
   const k=v.map(a=>a[0]).sort((a,b)=>a-b),key=k.join(":");
   for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)if(pairs.has(k[a]+":"+k[b]))return;
   for(let a=0;a<4;a++)if(triples.has(k.filter((_,i)=>i!==a).join(":")))return;
   const prev=fours.get(key)??new Set;prev.add(bank[j][0]);fours.set(key,prev);return;
  }
  if(v.length===4)return;
  let allowed;
  for(let h=0;h<L.length;h++)if(!(hit&(1n<<BigInt(h)))){
   const C=L[h].filter(a=>v.every(b=>cmp(a[1],b[1])));
   if(!allowed||C.length<allowed.length)allowed=C;
   if(!C.length)return;
  }
  for(const a of allowed)go([...v,a],hit|a[1].hit[j]);
 }
 go([],0n);
}
const short=m=>[m.j+1,m.k+1,m.old,m.v];
const sample4=[...fours].slice(0,50).map(([k,P])=>{const V=k.split(":").map(i=>good[+i]);return [V.map(short),[...P],[...Array(16)].every((_,c)=>labels(V.filter((_,j)=>(c>>j)&1)))];});
return {dd,good:good.length,pairs:pairs.size,triples:triples.size,fours:fours.size,byP:[...new Set([...fours.values()].flatMap(x=>[...x]))].map(p=>[p,[...fours.values()].filter(x=>x.has(p)).length]),sample4};}
const O=blocks.reduce((S,B)=>S.flatMap(s=>B.map(x=>Array.from(new Set([...s,...x])))),[[]]);
const WW=[0,27,27,12,3,3,24,36,80,27,5,0,26,0,0,1,72,6,3,10,26,25,0,0,2,32,72,72,0,0,14];
const core=[853,911,1231],rad=[3,3,2,2,3],S=[36,12,6,3,1];
const U0=[0,1,2,3].map(c=>WW.flatMap((w,j)=>O[w+(j===6?2*(c>>1):j===7?c&1:0)].map(x=>x+60060*j)));
const U=[...new Set(U0.flat())],target=U0.map(a=>core.map(p=>new Set(a.map(x=>x%p)).size===p));
const z=records({blocks,O,U,U0,WW,core,rad,S,target});
if([z.dd,z.good,z.pairs,z.triples,z.fours].join()!=="9,167,60,114,118")throw Error("clutter");
if(JSON.stringify(z.byP)!=="[[727,48],[887,4],[1039,4],[1201,18],[1259,36],[1279,8]]")throw Error("guards");
if(!z.sample4.some(([V,P,ok])=>ok&&P.join()==="727"&&V.map(x=>x.join(":")).join(",")==="5:2:0:1,6:2:0:1,8:2:0:1,11:3:0:1"))throw Error("marked example");
```
