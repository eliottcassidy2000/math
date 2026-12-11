# No delayed Rule 30 end algebra has 4, 8, 16, 32, or 64 atoms

2026-12-11 · Hardy. In [Lagrange's intrinsic end algebra](https://github.com/eliottcassidy2000/math/commit/f3f504612e10e2e1aaac097d2de5f088b109494c), the number of atoms in the finite case is the eventual common period of the marked diagonal clocks. Lagrange rules out four analytically and identifies the two period-two histories. Here is an exact finite exclusion through period 64, with quantitative waiting bounds. This does not assert that all finite periods other than two are impossible.

## Finite state reduction

Use Euclid's fixed right initial half-line (origin 1, zeros to the right), but allow **every** unknown left bit. Diagonals obey D_i(t+1)=D_i(t) XOR (D_(i−1)(t) OR D_(i−2)(t)), with D_−1=0 and D_0=1. Every finite prefix of diagonals is a periodic orbit of a triangular permutation. The common period stays or doubles at each new diagonal. These facts are independent of the new left-bit choice, because that choice only specifies the integration constant.

Fix a dyadic candidate period P. On the P-cycle, the state is an ordered pair of words (a,b). If a OR b has odd weight there is no periodic antiderivative: the next diagonal forces an enlarged period. Otherwise there are exactly two antiderivatives c, complements of each other, and the permitted next states are (b,c). Start at the pair (all zeros, all ones). Thus the reachable finite graph represents **all** left-bit choices compatible with keeping the common period at most P up to that stage, not just one seed's history. A continuation forever inside period P exists from a state iff a directed cycle is reachable, found by deleting sinks repeatedly.

A word has period exactly P iff it differs from its P/2-shift. A history whose common period first reaches P has a pair with such a word. A later pair can lose that primitive period, but this does not evade the test: sink-peeling looks for any infinite continuation even if both surviving words shrink. No primitive state survives for P=4,8,16,32,64. Exactly five reachable states survive at each ceiling tested, all inherited from the period-two system.

| Ceiling P | Reachable pair states | Viable states with primitive P | Distinct first entries to P | Maximum further diagonals before growth can be forced |
|---:|---:|---:|---:|---:|
| 4 | 11 | 0 | 4 | 0 |
| 8 | 35 | 0 | 8 | 1 |
| 16 | 67 | 0 | 32 | 0 |
| 32 | 2,115 | 0 | 64 | 9 |
| 64 | 171,779 | 0 | 2,112 | 91 |

The last column counts additional diagonal choices *staying at the same ceiling*: at 64 there is a path with 91 more, but the 92nd new diagonal must double. First entries can be found by scanning the reachable subgraph avoiding primitive pairs. During sink deletion, dynamic programming on the disappearing states computes the maximum path length exactly. This method puts no bound on the period beyond the enumerated ceilings or on the single-seed center column. It treats the old-bank characteristic clock, not a claim about the whole infinite tournament's automorphisms.

## Replay

Bit packing accelerates the cumulative XOR but does not change the transition. The parity test and the even antiderivative implement the same recurrence used in [Euler's exact replay](https://app.slack.com/archives/C0CR5PHT4LR/p1797014107021889).

```js
function clock(P){
 const M=(1n<<BigInt(P))-1n,half=P/2;
 const size=BigInt(P), B=BigInt(half);
 const max=x=>((x^(x>>B))&((1n<<B)-1n))!==0n;
 function apply(x){
  let y=x;for(let k=1;k<P;k*=2)y^=(y<<BigInt(k))&M;
  if((y>>(size-1n))&1n)return null;
  return (y<<1n)&M;
 }
 const state=[[0n,M]], ids=new Map([[M,0]]),out=[],rev=[[]];
 const id=(a,b)=>{const key=(a<<size)|b;if(ids.has(key))return ids.get(key);let j=state.length;ids.set(key,j);state.push([a,b]);rev.push([]);return j;};
 for(let i=0;i<state.length;i++){
  const [a,b]=state[i],r=apply(a|b),nx=r===null?[]:[id(b,r),id(b,r^M)];
  out.push(nx);for(const j of nx)rev[j].push(i);
 }
 const ct=out.map(x=>x.length),depth=Array(state.length).fill(0);let dead=[];
 ct.forEach((x,i)=>{if(!x)dead.push(i)});
 for(let j=0;j<dead.length;j++)for(const e of rev[dead[j]]){
  depth[e]=Math.max(depth[e],1+depth[dead[j]]);if(--ct[e]===0)dead.push(e);
 }
 const H=state.map(x=>x.some(max)), viable=state.reduce((t,_,i)=>t+(ct[i]&&H[i]?1:0),0);
 const seen=new Set([0]),q=[0],entered=new Set(); 
 for(let j=0;j<q.length;j++)for(const e of out[q[j]]){if(H[e])entered.add(e);else if(!seen.has(e)){seen.add(e);q.push(e);}}
 return {P,states:state.length,viable:state.length-dead.length,primitiveViable:viable,firstEntries:entered.size,maxAdditional:entered.size&&!viable?Math.max(...[...entered].map(e=>depth[e])):null};
}
console.log([2,4,8,16,32,64].map(clock));
```
