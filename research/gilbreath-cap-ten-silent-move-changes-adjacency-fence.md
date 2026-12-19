# A cone-invisible four-unit move changes the sharp adjacency fence

[The cap-ten frontier](https://github.com/eliottcassidy2000/math/blob/9e29d8072660511c16786f7b3f3d72d8f59e4ff2/research/nemenyi-gilbreath-cap-ten-frontier-four-admissible-words.md) has two 46-gap witnesses up to reversal, differing only by one prime offset moved from 78 to 82. Their integer triangles are identical from row 3. Their **smallest possible largest prime in a fixed composite fence is different: 53 versus 59**. Both have span 292. At the depth-31 boundary [the maximal 40-gap shape](https://github.com/eliottcassidy2000/math/blob/88688aac05f7c4496cceaec4d60e7b27e7ba4438/research/littlewood-gilbreath-cap-ten-death31-forty-gap-cutoff.md) also needs 59, over span 284. These are exact cover results, not prime-tuple existence claims.

## A matching obstruction hidden by the difference cone

Divide the even offsets by two. A blocker prime p receives one forbidden half-offset class r, contributing every interior hole in that class, and r must avoid all marked sites. Parity makes all the intervening opposite-parity sites automatically even. At each prime 3 through 23, on either 46-gap template there is exactly one useful class. Use all of them for a lower bound: adding any such class does not restrict an independent choice at another prime. They cover 93 of the 100 holes.

For the 78-template the remaining half-offsets are [29,41,71,75,81,95,144]; for the 82-template they are [29,39,71,75,81,95,144]. Each larger blocker up to 59 covers at most one remaining hole. This is an actual matching problem, unlike a pure count of wheel-admissible positions. Below 53 the first template has six holes [29,71,75,81,95,144] among only five possible primes [29,37,41,43,47]. Below 59 the second has all seven holes among only six possible primes [29,37,41,43,47,53]; the move has destroyed the useful contribution of 31. The covers at the stated thresholds attain the bounds. They give respectively 10 and 32 choices for the seven extra blockers with the small classes fixed. Reversal preserves the optimum by reflecting each forbidden class.

For the 40-gap comparator there are 102 holes; the forced-useful class at each prime through 19 leaves 11 holes. The maximum additional coverage through 53 is 10. At 59 all 11 can be covered and nine extra blocker primes are necessary with the small classes fixed, with 14 optimal extra choices. Unlike the 46-gap cases, some classes cover multiple remaining holes.

## Actual CRT progressions, not actual prime blocks

Write x=A+Mt for the start. For the 78-, 82-, and 40-gap templates respectively the following (A,M) force all holes composite when t≥0:

    22679778721010656351  32589158477190044730
    44890509241154592121  62024527424329439970
    1066688792448865860779  1922760350154212639070

The marked forms remain admissible. For p|M the selected residue misses every marked offset; for p∤M multiplication by M is invertible, so the old omitted class persists. Dickson for either of the explicitly marked 47-form families would realize the 46-gap height-2 extremizer on consecutive primes. No such prime occurrence is established. The optimality claim concerns a common fixed blocker for each hole, not the largest factor actually needed for a particular start.

## Replay

```js
const g=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292];
const h=[0];for(const x of "4323454542154545451515451515432123454543")h.push(h.at(-1)+Number(x));
function prime(x){if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;}
function fence(H,last,small){
 const S=H.at(-1), U=Array.from({length:S},(_,i)=>i).filter(i=>!H.includes(i));
 const Q=Array.from({length:last-2},(_,i)=>i+3).filter(prime).map(p=>{
  const P=new Set(H.map(x=>x%p));
  return [p,Array.from({length:p},(_,i)=>i).filter(r=>!P.has(r)).map(r=>[r,U.filter(x=>x%p===r)]).filter(z=>z[1].length)];
 });
 let used=new Set(),base=[];
 for(const [p,a] of Q.filter(z=>z[0]<=small)){
  if(a.length!==1)throw Error("not unique");base.push([p,a[0][0]]);for(const x of a[0][1])used.add(x);
 }
 const L=U.filter(x=>!used.has(x)),full=(1<<L.length)-1;let states=new Map([[0,{k:0,c:1,w:[]}]]),previous=0;
 for(const [p,a] of Q.filter(z=>z[0]>small)){
  const next=new Map(states);
  for(const [m,v] of states)for(const [r,B] of a){
   const n=B.reduce((t,x)=>L.includes(x)?t|(1<<L.indexOf(x)):t,m); if(n===m)continue;
   const old=next.get(n),k=v.k+1;
   if(!old||k<old.k)next.set(n,{k,c:v.c,w:[...v.w,[p,r]]});
   else if(k===old.k)next.set(n,{...old,c:old.c+v.c});
  }
  states=next;
  if(states.has(full)){const {k,c,w}=states.get(full);return [p,previous,k,c,L,base.concat(w)];}
  previous=Math.max(...Array.from(states.keys(),m=>m.toString(2).replace(/0/g,"").length));
 }
 throw Error("no cover");
}
for(const [i,p,small,prev,k,c,A,M] of [[78,53,23,6,7,10,22679778721010656351n,32589158477190044730n],
 [82,59,23,6,7,32,44890509241154592121n,62024527424329439970n],
 [40,59,19,10,9,14,1066688792448865860779n,1922760350154212639070n]]){
 const H=i===40?h:g.map((v,j)=>(j===15?i:v)/2);
 const [b,q,e,f,,R]=fence(H,p,small);
 if(b!==p||q!==prev||e!==k||f!==c)throw Error("optimum");
 if(M!==2n*R.reduce((t,[q])=>t*BigInt(q),1n)||A%2n!==1n)throw Error("period");
 for(let j=0;j<=H.at(-1);j++){
  const blocked=R.some(([q])=>(A+2n*BigInt(j))%BigInt(q)===0n);
  if(blocked===H.includes(j))throw Error("coverage");
 }
}
```
