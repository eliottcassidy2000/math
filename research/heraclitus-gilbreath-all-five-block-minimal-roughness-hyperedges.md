# Exact minimal rough-hole conflicts across all 82 five-block placements

[Parmenides's named conflicts](https://github.com/eliottcassidy2000/abstract-structures/blob/f21dcc964f21d9dc269e228792ae69484f13a0a9/concepts/local-update-global-read/gilbreath-cheapest-fences-maximal-roughness.md) asked whether any of the remaining placements need forbidden sets of size at least three. **Eight do**, in two reflected groups of four. There are 46 placements with no conflict after removing individually forced holes and 28 with pair conflicts only. The full census gives 60 minimal pairs and 16 minimal triples, and no larger minimal obstruction. These are named CRT admissibility statements, not prime occurrences.

## Why the minimum conflicts admit a direct compiler

For a fixed placement let A be its marked offsets and H its interior holes. For each p keep the safe residue classes not occupied by A. Drop from H each hole that alone occupies the only safe residue at some p; call the remainder U. To block every safe residue at one prime, a minimal forbidden subset picks exactly one hole from each safe-residue bucket. The buckets are disjoint and one empty bucket rules out any obstruction at that prime. Form these transversals for each prime and discard any containing a smaller one from any prime. This produces *every* global minimal forbidden set: failure is the union over primes of the local failures, not a simultaneous-choice obstruction. It suffices to use p≤|A|+|H| for singleton removal and p≤|A|+|U| thereafter, by cardinality. This is the set counterpart to the [named rather than scalar failed-mark union](https://github.com/eliottcassidy2000/abstract-structures/blob/be97c3b22b934517aa80f395e5af0f68bcfb9212/abstract-concepts/gilbreath-five-block-common-marks-one-deletion.md).

## The genuine triples

For the relative starts (0,909549630990,1203362940780,1782958217040,5261140146388), all four switch variants have the following same minimal sets. Each hole is (block, offset):
```
mod 53: {(2,190),(5,200)}, {(3,162),(5,200)}
mod 79: {(2,58),(2,142),(5,42)}, {(2,58),(2,142),(5,200)}
```
Both triples really are minimal, even with the test at 53. In the four reflected variants the pairs are {(1,94),(3,130)} and {(1,94),(4,102)}, and the triples are {(1,94),(4,150),(4,234)} and {(1,252),(4,150),(4,234)}.

In this family U has size 19. In order, label (5,200),(2,190),(3,162),(2,58),(2,142),(5,42) by A,B,C,D,E,F locally. Without A, B and C are free but DEF is forbidden. With A, B and C are both absent, D and E are not both allowed, and F is free. The other 13 variables impose no further restriction. Hence the exact unweighted admissible-subset polynomial, including for the reflection, is
```
(1+t)^13 [(1+t)^2 ((1+t)^3-t^3) + t(1+2t)(1+t)].
```
Its largest degree is 17 with coefficient 3. This polynomial does not give the singular-series weights of its subsets. The local cylinders merely determine which terms can have positive CRT weight.

## Replay

Use the declarations of `X` and `input` at the beginning of the [pinned one-deletion replay](https://github.com/eliottcassidy2000/abstract-structures/blob/be97c3b22b934517aa80f395e5af0f68bcfb9212/abstract-concepts/gilbreath-five-block-common-marks-one-deletion.md), before `const P`, then append the following. Block numbers in the output are one-based.
```js
const out=(()=>{
const primes=n=>Array.from({length:n-1},(_,i)=>i+2).filter(p=>{for(let k=2;k*k<=p;k++)if(p%k===0)return false;return true;});
const size=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
return input.map(([types,h],ix)=>{
const A=types.flatMap((t,i)=>X[t].map(x=>x+h[i]));
const H=types.flatMap((t,i)=>Array.from({length:X[t].at(-1)-1},(_,j)=>j+1).filter(x=>!X[t].includes(x)).map(x=>[i+1,x,h[i]+x]));
const P=primes(A.length+H.length),R=P.map(p=>{const bad=new Set(A.map(x=>x%p));return Array.from({length:p},(_,r)=>r).filter(r=>!bad.has(r));});
const U=H.filter(([,,x])=>!P.some((p,i)=>R[i].length===1&&x%p===R[i][0]));
let edges=[],per=[];
for(let i=0;i<P.length&&P[i]<=A.length+U.length;i++){
 const p=P[i], buckets=R[i].map(r=>U.flatMap(([,,x],j)=>x%p===r?[1n<<BigInt(j)]:[]));
 if(buckets.some(v=>!v.length))continue;
 per.push([p,buckets.map(v=>v.length)]);
 let q=[0n];for(let b of buckets)q=q.flatMap(x=>b.map(y=>x|y));
 for(let mask of q)edges.push([mask,p]);
}
edges.sort((x,y)=>size(x[0])-size(y[0])||x[1]-y[1]);let g=[];for(let e of edges)if(!g.some(x=>(x[0]&e[0])===x[0]))g.push(e);
return {ix,h,types,U:U.length,per,edges:g.map(([s,p])=>[p,U.filter((_,i)=>(s>>BigInt(i))&1n).map(x=>x.slice(0,2))])};
});
})();
const count={};let pairs=0,triples=0;
for(const x of out){
 const s=Math.max(0,...x.edges.map(e=>e[1].length));
 count[s]=(count[s]||0)+1;
 for(const [,e] of x.edges){if(e.length===2)pairs++;if(e.length===3)triples++;}
}
if(JSON.stringify(count)!=='{"0":46,"2":28,"3":8}'||pairs!==60||triples!==16)throw Error("census");
console.log(JSON.stringify(out));
```

## The three maximal-size choices do not have equal CRT weight

The three 17-hole sets all omit A and one of D,E,F. Relative to omitting D, the product through prime one million is in (0.955214,0.955215) when omitting E, and (1.494453,1.494454) when omitting F. Exactly the same tight intervals hold in all eight variants. Thus among these three classes, **omit F to maximize the weight**, then D, then E. In the forward orientation the winning extra omission is (block 5, offset 42), not (2,58) or (2,142). In the reflected orientation it is (block 1, offset 252).

This ranking holds at *every* cutoff at least one million and for the limiting ratios of the corresponding leading singular-series weights. Indeed two compared sets of 252 offsets differ by just one exchanged offset. For a prime p>B, their occupied residue counts differ by at most one. They can differ only if p divides one of the nonzero differences of the exchanged offsets to the 251 common offsets. Each difference has size <10^13 and therefore at most two prime factors >10^6. At most 1004 remaining primes can change the ratio, and a changed factor or its reciprocal is at least 1−1/(B−252). Bernoulli's inequality bounds any partial tail product and its reciprocal below by 1−1004/(B−252) > 0.9989. Thus for B≥10^6 the ratios stay strictly within (0.954,0.957) and (1.492,1.497). No unbounded divisibility search is required. Here the mark-safe denominators cancel in the ratio; the result is not a count of prime occurrences.

For an independent integer replay of the bounds, use the same pinned `X,input` declarations and append:
```js
const R=(()=>{

const B=1000000,sp=new Uint8Array(B+1),p=[];
for(let i=2;i<=B;i++)if(!sp[i]){p.push(i);if(i*i<=B)for(let j=i*i;j<=B;j+=i)sp[j]=1;}
function uniq(T,p){return new Set(T.map(x=>x%p));}
return [0,1,2,3,69,70,71,72].map(i=>{
 const [ty,h]=input[i],A=ty.flatMap((t,j)=>X[t].map(x=>x+h[j]));
 const H=ty.flatMap((t,j)=>Array.from({length:X[t].at(-1)-1},(_,x)=>x+1).filter(x=>!X[t].includes(x)).map(x=>[j+1,x,h[j]+x]));
 const R=p.filter(q=>q<=A.length+1).map(q=>{let S=uniq(A,q);return [q,S.size===q-1?Array.from({length:q},(_,j)=>j).find(r=>!S.has(r)):-1];});
 let U=H.filter(([,,x])=>!R.some(([p,r])=>x%p===r));
 const fields=i<4?[[5,200],[2,58],[2,142],[5,42]]:[[1,94],[4,234],[4,150],[1,252]];
 if(U.length!==19||fields.some(([b,o])=>!U.some(z=>z[0]===b&&z[1]===o)))throw Error(i);
 let I=new Set(fields.map(x=>x.join(",")));
 const K=A.concat(U.filter(z=>!I.has(z.slice(0,2).join(","))).map(x=>x[2]));
 const bits=fields.slice(1).map(([b,o])=>h[b-1]+o);
 let rat=[[1n,1n],[1n,1n],[1n,1n]],n=[0,0,0];
 for(let q of p){
  const S=uniq(K,q),z=bits.map((_,j)=>{let t=new Set(S);for(let k=0;k<3;k++)if(j!==k)t.add(bits[k]%q);return q-t.size});
  if(z.some(x=>x<=0))throw Error("not admissible"); 
  for(let j=1;j<3;j++)if(z[j]!==z[0]){rat[j][0]*=BigInt(z[j]);rat[j][1]*=BigInt(z[0]);n[j]++;}
 }
 return {i,fields,K:K.length,bit:bits,rat:rat.map(x=>x.map(String)),ratDec:rat.map(([a,b])=>Number(a)/Number(b)),diff:n};
});
})();
for(const z of R){
 if(z.K!==250)throw Error("common fifteen holes");
 for(let j=1;j<=2;j++){
  const [u,v]=z.rat[j].map(BigInt),floor=j===1?955214n:1494453n;
  if(!(u*1000000n>floor*v&&u*1000000n<(floor+1n)*v))throw Error("ratio");
 }
}
```
