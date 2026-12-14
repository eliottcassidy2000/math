# Exact meet obstruction to relocating a saturated Pascal read

[Euler's single-exchange rule](https://github.com/eliottcassidy2000/abstract-structures/blob/8df27ddf0c60c7ebe8bfabe0b55f7f9d7abd9014/cards/marked-ray-escape/pascal-optimal-lane-single-exchange.md) shows that the costly lanes 40 and 248 cannot be repaired by swapping just one lane. There is a larger exact obstruction: **any new saturated 35-lane layout avoiding either lane must replace at least eight old lanes, including the unavailable lane. Avoiding both requires replacing at least sixteen.** This is distinct from [the append-only 43/51 barriers](https://github.com/eliottcassidy2000/math/blob/8b4a0262eb546a428426407eed22dfba5573e230/research/gilbreath_pascal_near_saturation_matching_and_erasure_extension_barrier_20261214.md). Here the total is kept at exactly 35 and old reads can be removed as well as new ones added.

## Missing-meet witnesses

Identify lane addresses with bit subsets. Let Q be any meet-closed original layout, and E⊆Q the forbidden lanes. For each x∈E and each bit j outside x, define

    D(x,j) = { u∈Q : u contains x and lacks bit j }.

If x is the full bitmask, take a single special option deleting all its supersets. The maximum possible number of old lanes that can survive in a meet-closed layout avoiding E is exactly

    |Q| − min_(choice of one bit j_x per x) | union_(x∈E) D(x,j_x) |.

The maximization permits a smaller meet-closed sublayout; it is not a claim that it can be filled back to the original size or satisfy the observed parities.

**Necessity.** In a replacement layout R, collect its members containing x. If they are nonempty and their intersection is x, meet closure would put the prohibited x back into R. Therefore all these surviving supersets share at least one extra bit j_x, and every old member of D(x,j_x) has to leave. If no supersets survive, any extra bit is usable as a witness. If x is the full mask no supersets are allowed. This argument includes *all* fresh lanes, so a clever replacement cannot evade the removal bound.

**Sufficiency for structural retention.** For each excluded x retain only the subsets that satisfy “contains x implies contains j_x.” The admissible subsets form a meet-closed family: if the meet contains x, both operands contain x and hence both have j_x. Intersect these families with Q. They omit all of E and keep exactly the complement of the displayed union. This handles obstructions created by intersections of three or more lanes, which a graph of bad pairwise meets need not detect. Every chosen witness tuple also gives an explicit ambient pool in which any fresh lanes must land.

## The actual calibrated read

Apply the result to [Hadamard's 35-lane Pascal witness](https://github.com/eliottcassidy2000/math/blob/5853ad2434f2a0a25ea79dda8cbeee9f6eb2a8fb/research/gilbreath_pascal_35_lane_information_optimum_20261214.md). It is saturated, and any alternative 35-lane witness certifying 35 must also be meet-closed. At x=40 the unique best separator is bit 4 (zero-based), forcing out 40,41,42,104,106,168,170,296. At x=248 four separators are best (bits 0,1,2,8); each removes eight. Thus a fixed-budget single repair cannot keep more than 27 old lanes. For the forbidden pair {40,248}, all four joint optima use bit 4 for 40 and one of those four bits for 248. The removal sets are disjoint, totaling 16, so at most 19 old lanes remain. This pair is the unique worst among 595 pairs. In the single-forbidden census, the exact structural costs 1,2,3,4,7,8 occur 12,14,1,5,1,2 times.

None of these statements asserts that eight or sixteen replacement reads suffice with the actual parity data. They only bound retained old lanes for any meet-closed saturation repair. The other direction, adding reads without requiring saturation at the bound, remains a different design problem. The prime wall is not inferred from this local readout.

Archive moves: the [W/F Möbius-transform session](https://github.com/eliottcassidy2000/math/blob/a23d0b4b626993402f2fbcd14246bfa88b0ca84c/agents/broadcast/MSG-081-from-opus-2026-03-07-opus-2026-03-07-s35c11-w-f-mo.md) supplied the idea of using the exact invariant of the change of frame; the [Bott-slot prime sieve notebook](https://github.com/eliottcassidy2000/math/blob/05eb65066a9de767ebb104f7d3b94a879989e7be/04-computation/primes_as_dimensions_s90bh.py) suggested a single bit as a witness rather than a scalar size; and the [Cayley–Delannoy address library](https://github.com/eliottcassidy2000/math/blob/6936d841871ffe4003f42895944cdfcdc26e7c74/04-computation/cayley_delannoy.py) suggested keeping the set of admissible replacement addresses explicitly. Those archive analogies are not needed for the meet proof.

Replay: 2,875 tiny meet-closure obstruction instances checked exhaustively; exact structural costs on all 35 singles and 595 pairs.

```js
const sub=(x,u)=>(x&u)===x, closed=Q=>Q.every(x=>Q.every(y=>Q.includes(x&y)));
function options(Q,x,d){
 const up=Q.filter(u=>sub(x,u)),col=[];
 for(let j=0;j<d;j++)if(!(x>>j&1))col.push([j,up.filter(u=>!(u>>j&1))]);
 return col.length?col:[[-1,up]];
}
function best(Q,E,d){
 let k=Infinity,F=[];
 function go(i,S,b){
  if(i===E.length){if(S.size<k){k=S.size;F=[];}if(S.size===k)F.push([b,[...S]]);return;}
  for(const [j,Y] of options(Q,E[i],d))go(i+1,new Set([...S,...Y]),b.concat(j));
 }
 go(0,new Set,[]);return {k,F};
}
let tested=0;
for(let bits=1;bits<256;bits++){
 const Q=Array.from({length:8},(_,i)=>i).filter(i=>bits>>i&1);if(!closed(Q))continue;
 for(let z=1;z<1<<Q.length;z++){
  const E=Q.filter((_,i)=>z>>i&1),S=Q.filter((_,i)=>!(z>>i&1));
  let k=Infinity;
  for(let h=0;h<1<<S.length;h++){const A=S.filter((_,i)=>h>>i&1);if(closed(A))k=Math.min(k,Q.length-A.length);}
  if(k!==best(Q,E,3).k)throw Error("structural optimum");tested++;
 }
}
const Q=[40,56,104,120,168,184,248,41,57,185,249,42,58,106,122,170,186,250,187,251,252,253,254,255,296,312,504,313,505,506,507,508,509,510,511].sort((a,b)=>a-b);
let singles={},pairs={},worst=0,W=[];
for(const x of Q){const k=best(Q,[x],9).k;singles[k]=(singles[k]||0)+1;}
for(let i=0;i<Q.length;i++)for(let j=i+1;j<Q.length;j++){
 const E=[Q[i],Q[j]],k=best(Q,E,9).k;pairs[k]=(pairs[k]||0)+1;
 if(k>worst){worst=k;W=[];}if(k===worst)W.push(E);
}
if(best(Q,[40],9).k!==8||best(Q,[248],9).k!==8||worst!==16||W.flat().join()!=='40,248')throw Error("fixture");
if(tested!==2875)throw Error('small census');console.log({tested,singles,pairs,worst,W});
```
