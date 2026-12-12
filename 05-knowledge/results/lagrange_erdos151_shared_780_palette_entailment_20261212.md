# The 780 mask shares an entire solution space, not just one coincidence

[Hadamard's circulant proof](hadamard_erdos151_all_circulant8_local_three_phase_modules_20261212.md) finds one mask 780 valid on four pockets, orders 12, 15, 18, 24. With the indicated increasing step orders, **every** period-three coloring of the four-distance order-12 pocket works on all four. The joint set has 90 masks and 780 is its least member under this particular bit convention. The four individual sets have sizes 90, 108, 126, 162. This is an implication between finite NAE (not-all-equal) formulas, not a graph embedding or an isomorphism between different orders.

## Two local implications up to rotation

Label the twelve color bits 0–11, three successive bits per distance, in phase order. In all formulas a triple means its three bits cannot be all equal. Order 12 with steps 1,2,4,5 gives 16 distinct triples. The union of the three other pockets' formulas adds just four triples absent in order 12: `679, 6-8-11, 7-8-10, 9-10-11`. The first three are rotations of one another, via shifting each of the four phase coordinates modulo 3. The following explicit unit propagations show that all four extra triples are consequences.

* Suppose 6,7,9 have the same color, say 0, by global color inversion if needed. From 079 and 169, bits 0 and 1 are 1. From 013, bit 3 is 0. From 678, bit 8 is 1. Then 0-8-11 and 1-8-10 force bits 11 and 10 to be 0, contradicting 3-10-11.
* Suppose 9,10,11 are all 0. From 3-10-11, 4-9-11, 5-9-10, bits 3,4,5 are 1. Then 458 forces 8 to be 0. The triples 0-8-11 and 1-8-10 force 0 and 1 to be 1, contradicting 013.

All premises of both chains are among the 16 order-12 triples. Thus the exact finite implication does not require trusting a palette count, though the replay also counts all 4,096 masks.

## Two independent archive roles for 780

In the [gap-free directed-triangle spectrum replay](c3_window_proof_check_kpc1.out), 780 is the width of the top construction window at tournament order 80: it is C(40,2), controlling the step from order 79 to 80. That is an actual score-statistic width, unlike the bit-encoded palette integer here. The reusable idea is to keep the local triangle constraint itself, not the scalar count or mask.

In the [old Lonely Runner sieve audit](kill_fraction_kps_S128c61.out), speed 780 kills 40 of 88 eligible bits for the displayed core. Its tested factorizations are multiplicative addresses; here 780 is a choice of twelve bits and changes under harmless phase or color renaming. That match is numerical only. A useful contrast is that one study must preserve divisibility, while this one must preserve signed incidence.

## Replay

```js
const cases=[[12,[1,2,4,5]],[15,[1,2,4,5]],[18,[1,2,4,8]],[24,[1,2,4,8]]];
function lits(n,s){const E=new Set(s.flatMap(a=>[a,n-a])),T=new Set();const ix=(a,b)=>{let d=(b-a+n)%n,i=s.indexOf(d);return i>=0?3*i+a%3:3*s.indexOf(n-d)+b%3;};for(let a=0;a<3;a++)for(let b=0;b<n;b++)for(let c=b+1;c<n;c++)if(E.has((b-a+n)%n)&&E.has((c-a+n)%n)&&E.has(c-b))T.add([ix(a,b),ix(a,c),ix(b,c)].sort((a,b)=>a-b).join(','));return T;}
const banks=cases.map(([n,s])=>lits(n,s));
const V=b=>Array.from({length:4096},(_,i)=>i).filter(m=>[...b].every(t=>{const z=t.split(',').reduce((s,x)=>s+(m>>+x&1),0);return z===1||z===2}));
const each=banks.map(V),shared=V(new Set(banks.flatMap(x=>[...x]))),min=shared[0];
const trans=(m,d)=>Array.from({length:12},(_,i)=>(m>>(3*(i/3|0)+(i%3+d)%3)&1)<<i).reduce((x,y)=>x|y,0);
const sym=[0,1,2].flatMap(i=>[trans(780,i),trans(780,i)^4095]).sort((a,b)=>a-b);
if(shared.length!==90||each[0].some((x,i)=>x!==shared[i])||min!==780)throw Error("failed implication");
console.log({rows:banks.map(x=>x.size),individual:each.map(x=>x.length),shared:shared.length,min,sym});
```
