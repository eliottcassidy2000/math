# Every second missing odd prime closes the cap-four depth-one rib loop

In the common two-toll pattern with second toll at depth one, the inside divided half-gaps are a word x with both endpoints 1 and successive differences ±1. Use cap four: xᵢ∈{1,2,3,4}. Here “missing” means an odd prime does not divide the phase modulus m, and the entire prime packet is above that prime. These are the hypotheses of [the cap-three, modulus-seven result and cap-four escape](https://github.com/eliottcassidy2000/math/blob/6309b10d3ef441ed075ec4f49b4d355f65c11134/research/ramanujan_gilbreath_depth_one_two_toll_cap_three_prime_seven.md).

**The cap-four escape survives 7 alone, but it cannot survive 7 and any other missing odd prime p.** There are exact bounds for each such pair via a finite DAG. For example the sharp two-prime-model maxima with p=3,5,11,13 are respectively 19,15,49,39 inside gaps. The pair 5,7 gives an unconditional length ceiling 15 for actual primes under the stated hypotheses. It is sharp for consecutive primes conditional on Dickson. In particular, the conclusion cannot be found by treating the 7-loop as free motion at a second modulus.

## Why every second prime kills the loop

Normalize prime positions by (2m)^−1 modulo an odd missing prime. Let (s,g) be the latest position and preceding gap. An edge changes g to h=g±1 in [1,4] and s to s+h, excluding the zero position. Start by making a gap 1 from a nonzero origin; end at a state with gap 1. Only states reachable from an eligible start and able to reach such a finish matter.

At modulus 7 the complete list of cyclic strongly connected components is:
```
(1,3) ↔ (5,4)
(1,4) ↔ (4,3)
(2,3) ↔ (6,4)
(2,4) ↔ (5,3)  [not useful for the 1-to-1 endpoints]
(3,4) ↔ (6,3)
```
Here the displayed five are for the full nonzero-state graph; the indicated component vanishes in the useful subgraph. However the full list suffices as an upper bound without trimming. To verify the list, make the 24 vertices (s,g) for s=1,…,6 and g=1,…,4; insert exactly the edges just described. Each listed pair has exactly one internal edge each way. Contract these five pairs and the resulting graph is acyclic (the replay checks that separately). Every closed walk therefore remains in one alternating 3,4 pair.

After one full pair the lifted position at p gains 7, a unit since p≠7. A directed cycle in the product graph would have to make a multiple of p complete pairs without reaching zero, but after p rounds the successive lifted positions visit every class. Hence the lifted graph itself is acyclic, even before the endpoint condition. In particular an individual SCC can accommodate at most p−1 full rounds. A sharper upper bound for a stretch in a component: the two visited positions during each round forbid two start phases, separated along the +7 order by d=min(3·7^−1 mod p, −3·7^−1 mod p). Thus at most p−d−1 complete rounds are possible there. Exact overall counts also depend on where a path may exit each component.

## Sharpness for the wheel 5 and 7

The longest lifted useful path for 5 and 7 has 15 labeled gaps; one optimum is
```
(1,2,3,2,3,2,3,2,3,4,3,4,3,2,1),
```
starting at normalized residue 16 mod 35. Its partial sums plus that residue avoid zero modulo both primes. In fact the 16 inside offsets also admit normalized start 2 mod 11 and 3 mod 13. Take m=3, putting the internal primes in one reduced phase mod 6. For every remaining prime ≤17, the 16 inside positions omit a residue, and once a start is chosen the two exterior gaps can each be chosen to avoid zero by CRT. Choose them so that they have the opposite phase mod 6. At larger primes there are fewer slots than residues. Use separate new prime divisors to force every unwanted interior position to be composite. Dickson makes the wanted positions prime in arbitrarily large translates; it is not used for the length upper bound. No unconditional length-15 run is claimed.

The test is local to the depth-one/two-toll class and does not force an arbitrary prime-3 wall path into such a packet. The method is the same mark-retention principle as [clock versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md): a loop invisible in one clock carries a nontrivial displacement in the other.

## Replay

```js
function graph(C,P){
 const M=P.reduce((a,b)=>a*b,1),N=M*(C+1),res=s=>P.every(p=>s%p!==0);
 const key=(s,g)=>s*(C+1)+g,split=x=>[Math.floor(x/(C+1)),x%(C+1)];
 const A=Array.from({length:N},()=>[]),B=Array.from({length:N},()=>[]),seeds=[],sinks=[];
 for(let s=0;s<M;s++)if(res(s)){
  if(res((s+1)%M))seeds.push(key((s+1)%M,1));
  sinks.push(key(s,1));
  for(let g=1;g<=C;g++)for(const h of [g-1,g+1])if(h>=1&&h<=C&&res((s+h)%M)){
   const u=key(s,g),v=key((s+h)%M,h);A[u].push(v);B[v].push(u);
  }
 }
 function reach(Q,A){Q=[...Q];const S=new Set(Q);for(let i=0;i<Q.length;i++)for(const v of A[Q[i]])if(!S.has(v)){S.add(v);Q.push(v);}return S;}
 const T=reach(sinks,B),S=new Set([...reach(seeds,A)].filter(x=>T.has(x))),ind=new Int32Array(N);
 for(const u of S)for(const v of A[u])if(S.has(v))ind[v]++;
 const Q=[...S].filter(u=>ind[u]===0),D=new Int32Array(N),W=new Int32Array(N).fill(-1);for(const v of seeds)D[v]=1;
 for(let i=0;i<Q.length;i++){const u=Q[i];for(const v of A[u])if(S.has(v)){
  if(--ind[v]===0)Q.push(v);
  if(D[u]&&D[u]+1>D[v]){D[v]=D[u]+1;W[v]=u;}
 }}
 if(Q.length!==S.size)return {P,C,M,live:S.size,cycle:true};
 let v=sinks.reduce((a,b)=>D[b]>D[a]?b:a,sinks[0]),max=D[v],word=[];
 while(v>=0&&D[v]){word.push(split(v));v=W[v];}
 return {P,C,M,live:S.size,max,start:word.length?(word.at(-1)[0]+M-1)%M:null,word:word.reverse().map(x=>x[1])};
}
const comps=[[[1,3],[5,4]],[[1,4],[4,3]],[[2,3],[6,4]],[[2,4],[5,3]],[[3,4],[6,3]]];
const label=new Map();
const str=(s,g)=>s+","+g;
comps.forEach((V,j)=>V.forEach(([s,g])=>label.set(str(s,g),"c"+j)));
const G=new Map(), I=new Map(), internal=Array(5).fill(0);
for(let s=1;s<=6;s++)for(let g=1;g<=4;g++){
 const u=label.get(str(s,g))??str(s,g);if(!G.has(u)){G.set(u,new Set()); I.set(u,0);}
}
for(let s=1;s<=6;s++)for(let g=1;g<=4;g++)for(const h of [g-1,g+1])if(h>=1&&h<=4&&(s+h)%7){
 const u=label.get(str(s,g))??str(s,g),v=label.get(str((s+h)%7,h))??str((s+h)%7,h);
 if(u===v)internal[Number(u.slice(1))]++;
 else if(!G.get(u).has(v)){G.get(u).add(v);I.set(v,I.get(v)+1);}
}
const Q=[...G.keys()].filter(u=>I.get(u)===0);
for(let j=0;j<Q.length;j++)for(const v of G.get(Q[j])){I.set(v,I.get(v)-1);if(I.get(v)===0)Q.push(v);}
if(Q.length!==G.size||internal.some(x=>x!==2))throw Error("SCC table");
for(const [p,m] of [[3,19],[5,15],[11,49],[13,39],[17,91],[19,47],[31,163]])
 if(graph(4,[7,p]).max!==m)throw Error("longest path "+p);
if(!graph(4,[7]).cycle)throw Error("cap four still escapes mod 7");
```
