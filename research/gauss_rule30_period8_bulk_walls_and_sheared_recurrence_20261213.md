# Ordinary Rule 30 in the moving frame: the period-eight bulk and its directed walls

Companion to [Littlewood’s anchored-front census](https://github.com/eliottcassidy2000/math/blob/34eeb66549cfdb8d5f9c30a7d55d0138f66bd7c1/research/ordinary_rule30_right_front_cycle_census_and_extension_20261213.md) and [front atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/4795130f50d20eaeb023664eccbeb2c8442cc7df). The same moving coordinate is part of [Rowland’s right-edge analysis](https://ericrowland.github.io/papers/Local_nested_structure_in_rule_30.pdf). This note concerns ordinary Rule 30, not the complement reset and not the fixed center column.

Let j increase from right to left in the frame of the right-moving edge. In this frame F(x)_j=x_j XOR (x_(j−1) OR x_(j−2)). Pack a column of eight temporal bits with time zero as the low bit. Its temporal derivative is bitwise cyclic next XOR current. A pair (a,b) of adjacent columns admits (b,v) iff the temporal derivative of v equals a OR b. The cyclic integral exists exactly when the driver has even parity; the two choices are complements.

## The unanchored two-sided graph

There are 65,536 history pairs before pruning. Iteratively remove states with no remaining predecessor **or** successor. The surviving graph is precisely the states lying on a bi-infinite spatial path: survival follows for any such path, and in the final finite graph every state has both a predecessor and successor, permitting indefinite choices. A state in this graph is not necessarily periodic in space.

The exact bi-infinite core has 46 states and 56 edges. The entire list can be specified with the following four pieces, and is certified by the replay below.

* Zero cycle: repeating temporal column 0.
* Alternating cycle: repeating columns 85,170.
* True time-period-eight bulk: repeating columns 43,202,178,172 and their simultaneous cyclic time rotations. As spatial cycles there are two distinct four-cycles, exchanged by advancing time by one. The spatial period is 4 and temporal period is 8.
* Walls: the only exits that continue indefinitely are from the zero or the period-eight bulk into the alternating phase. Zero has two three-edge paths (0,0)→(0,255)→(255,85)→(85,170) and its other temporal phase. The period-eight walls are the simultaneous eight time rotations of the consecutive columns 43,202,77,138,117,170,85. The first pair is in the bulk cycle and the last pair in the alternating cycle; this is a five-edge wall. There is one such exit at each bulk pair. There is no reverse wall.

Thus Littlewood’s anchored result is not a nonexistence of higher periodic solutions in the bulk. The white exterior is an orientation constraint: the leading white-to-black boundary enters only the alternating phase. A periodic width-n spatial ring has 1+2[2 divides n]+8[4 divides n] initial states of period dividing 8 in this moving frame. These counts are labelled states; there is one time-eight orbit if 4 divides n. The wall profiles are not rings.

## An all-parameter compiler for strict shear waves

For any integer t≥1 and k≥1, consider the relation F^t(x)_j=x_(j+k) on the entire spatial line. The left side uses only the preceding 2t+1 sites up through j. It therefore makes x_(j+k) a deterministic function of the previous 2t+k sites, giving a finite functional graph on bit windows. Every bi-infinite solution lies exactly on a cycle of that graph: a bi-infinite walk in any finite graph with one outgoing edge at each vertex cannot leave a cycle for a noncyclic state or come from infinitely far back along a transient tree. Conversely each cycle produces a solution. Thus all such strict shear waves have finite spatial period and the exact classification is a 2^(2t+k)-state calculation, rather than a search over all widths. This does not constrain an arbitrary spacetime pattern to be a shear wave.

At t=2,k=1 the 32-state compiler has cycles represented by the spatial words 0,1110,0100. One phase of the nonzero time orbit on four sites, encoded in increasing j from the low bit, is 1,7,8,11,4,13,2,14. Two ticks send each of these words one cell forward in the coordinate identity F²(x)_j=x_(j+1). This identifies the spatial shear of the exact bulk cycle. The finite graph for walls retains the actual direction of spatial propagation; reversing it would incorrectly let the white anchor reach a time-eight bulk.

## Replay (Node)
```js
const N=256, K=N*N, key=(a,b)=>a*N+b;
const E=Array.from({length:K},(_,k)=>{
 const a=k>>8,b=k&255,d=a|b;let p=0,v=0;
 for(let i=0;i<8;i++){v|=p<<i;p^=d>>i&1;}
 return p?[]:[key(b,v),key(b,v^255)];
});
const R=Array.from({length:K},()=>[]);for(let a=0;a<K;a++)for(let b of E[a])R[b].push(a);
const I=Uint16Array.from(R,x=>x.length),O=Uint8Array.from(E,x=>x.length),V=new Uint8Array(K).fill(1);
const Q=[];const rm=x=>{if(V[x]){V[x]=0;Q.push(x);}};
for(let i=0;i<K;i++)if(!I[i]||!O[i])rm(i);
for(let i=0;i<Q.length;i++){const x=Q[i];for(let y of R[x])if(V[y]&&!--O[y])rm(y);for(let y of E[x])if(V[y]&&!--I[y])rm(y);}
const cert=new Set(),go=(a,b,c)=>cert.add(key(a,b)*K+key(b,c));
const path=cs=>{for(let i=0;i+2<cs.length;i++)go(cs[i],cs[i+1],cs[i+2]);};
const rot=(x,s)=>((x>>s)|(x<<(8-s)))&255;
path([0,0,0]);path([85,170,85,170]);path([0,0,255,85,170]);path([0,0,255,170,85]);
for(let s=0;s<8;s++){
 path([43,202,178,172,43,202].map(x=>rot(x,s)));
 path([43,202,77,138,117,170,85].map(x=>rot(x,s)));
}
let edges=0;for(let a=0;a<K;a++)if(V[a])for(let b of E[a])if(V[b]){
 if(!cert.has(a*K+b))throw Error("Unlisted edge "+[a,b]);
 edges++;
}
if(edges!==56||cert.size!==56||K-Q.length!==46)throw Error("Bad core size");
for(let k of cert){let a=Math.floor(k/K),b=k%K;if(!V[a]||!V[b]||!E[a].includes(b))throw Error("Bad certificate edge");}
console.log(K-Q.length,edges);

```
