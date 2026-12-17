# The ragged Gilbreath Pascal register is exactly a series–parallel graph

The [ragged-gap rank rule](https://github.com/eliottcassidy2000/math/blob/fd7b43f2582940a32c0a3f4a4a9aeeab7848b498/research/hardy-gilbreath-near-dyadic-ragged-gap-pascal-rank.md) recovers the rank of any marked subset of inputs in the reciprocal window. It actually identifies every binary relation with an ordinary graph cycle. This is a graph rule for **input** ambiguities, unlike the older [physical-deficit graph sum](gilbreath-prime2-physical-deficit-graphic-sum.md) on the output side. It also supplies an exact analogue to the [conductor Ferrers cycle bank](https://github.com/eliottcassidy2000/math/blob/34db960fc41ec66e7158f1d1f6e42bc805ab6da1/research/dirichlet-primitive-ports-all-erasure-budgets-by-ferrers-shadows.md): there the grid supplies the graph, here the bits of the Pascal cutoff build it.

## Proof: edges are replaced in parallel or in series

Use columns c_j=(1+x)^j mod x^s for j=0,...,L−1, with L dyadic, 0≤s≤L. For L=1 start with a loop if s=0 and a single bridge if s=1. Let H=L/2.

- If s≤H, upper and lower mates have identical columns because (1+x)^H=1+x^H. Start from (H,s) and replace each edge by two parallel copies. The mate sum is exactly the coefficient on the underlying edge for the cycle condition.
- If s>H, the lower H coefficients in a relation force the two mate coefficients equal: the H Pascal columns in the lower block form a basis. The remaining coefficients say those common coefficients satisfy the relation for (H,s−H). Start from its graph and replace every edge by two edges in series, inserting a fresh internal vertex even for a loop. The relation at the inserted vertex forces mate equality, then the old vertices impose the old cycle condition.

By induction the two binary kernels agree, not just their dimensions. Marked gaps use the indicated edges; a second occurrence of an address modulo L is an extra parallel edge. Select the unknown inputs, retain those edges only, and solve an incidence equation over F₂. A single row operation map from the Pascal column span to the graph column span exists because the kernels agree. Any consistent partial observation has precisely 2^β completions, with β the cycle rank of the selected edges. The ambiguity space has a fundamental-cycle basis and a set of missing inputs is uniquely recoverable iff the edge set is a forest. This is an actual series–parallel multigraph representation, not an identification of the integral Pascal operator with the incidence matrix.

## Exact reliability and smallest invisible sets

For independent missing-site probability p on one period, let U_(L,s)(p) be the probability of unique reconstruction. The parallel step requires at most one missing input per pair. Conditional on that event, each underlying edge is selected independently with probability 2p/(1+p). The series step leaves only doubly missing pairs relevant. Thus
```
U_(1,0)(p)=1−p,   U_(1,1)(p)=1,
U_(L,s)(p)=(1−p²)^H U_(H,s)(2p/(1+p))   if s≤H,
U_(L,s)(p)=U_(H,s−H)(p²)                if s>H.
```
Equivalently the forest enumerator I(z) is I_(H,s)(2z) in the parallel case and (1+2z)^H I_(H,s−H)(z²/(1+2z)) in the series case. This counts masks by cardinality and does not assume independence between overlapping cycles.

For 0<s<L the minimum invisible set size on one period is L/Q, where Q is the largest power of two ≤L−s. Proof: the first parallel step produces a two-cycle and no loops; every series step before it doubles the shortest cycle. If s=L all subsets are recoverable. For s=L−Q with Q a power of two, the entire kernel consists of arbitrary Q-bit patterns repeated L/Q times: series steps repeat coefficients until the remaining rank is zero. Hence failure probability in that case is exactly 1−(1−p^(L/Q))^Q. For s=6 and L=8 the graph consists of two independent four-cycles; one is the old {0,2,4,6} obstruction, whereas {0,1,4,5} is acyclic. Each four-cycle may also be viewed as a four-site Sierpiński dependency. In the real overlapping-window application use the restriction s≤w≤D and the exact remainder link in the source.

This gives finite decoder topology and a random-erasure control. Prime-site inputs are not assumed independent, and this does not bound Gilbreath's leading wall.

## Replay

The following compares graph rank to direct Pascal rank on 61,280 edge sets (exhaustive through eight columns, then deterministic sampled masks through 64).
```js
function graph(L,s){
 if(L===1)return {v:s?2:1,e:[s?[0,1]:[0,0]]};
 const H=L/2,{v,e}=graph(H,s>H?s-H:s);
 if(s<=H)return {v,e:[...e,...e]};
 return {v:v+H,e:[...e.map(([a,b],i)=>[a,v+i]),...e.map(([a,b],i)=>[v+i,b])]};
}
function replay(){
 let checked=0,seed=13;
 for(const L of [1,2,4,8,16,32,64])for(let s=0;s<=L;s++){
  const {v,e}=graph(L,s);
  const col=e.map((_,j)=>{let a=0n;for(let i=0;i<s;i++)if((i&j)===i)a|=1n<<BigInt(i);return a;});
  for(let t=0;t<(L<=8?2**L:512);t++){
   seed=(Math.imul(seed,1664525)+1013904223)>>>0;let mask=BigInt(L<=8?t:seed);if(L===64){seed=(Math.imul(seed,1664525)+1013904223)>>>0;mask|=BigInt(seed)<<32n;}
   const m=new Map(),p=Array.from({length:v},(_,i)=>i);
   const root=x=>{while(x!==p[x])x=p[x];return x;};
   let rg=0;
   for(let j=0;j<L;j++)if((mask>>BigInt(j))&1n){
    let x=col[j];while(x){const h=x.toString(2).length;if(!m.has(h)){m.set(h,x);break;}x^=m.get(h);}
    const [a,b]=e[j],i=root(a),k=root(b);if(i!==k){p[i]=k;rg++;}
   }
   if(rg!==m.size)throw Error([L,s,t,rg,m.size]);checked++;
  }
 }
 return checked;
}
console.log(replay());
```
