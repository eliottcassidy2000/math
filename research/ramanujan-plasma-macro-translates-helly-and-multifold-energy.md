# A two-Helly theorem and all-order overlaps for the Plasma macro wall

This concerns [open L9960](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/wiki/theory/models_computation/burst_compression/L9960_three_step_binary_macro_exclusion/_index.md), not a proof of the exclusion. It extends the [signed two-rail overlap](https://github.com/eliottcassidy2000/math/blob/897b1488ed9ee8e1822c06f9b0c691b646305e38/research/lagrange-plasma-signed-macro-translation-exact-overlap.md) to arbitrarily many named starts.

Let S_L be the subset of Z/(8^L) whose shortcut parity begins with L blocks 110 or 101. Each block starts at residue 3 or 1 modulo 8, and maps x to (9x+5)/8 or (9x+7)/8 respectively. No extra next-block condition is imposed at the endpoint. For r≥2 define
 C_L(D)=|S_L ∩ (S_L−D_1) ∩ ... ∩ (S_L−D_(r−1))|.
The following hold exactly:

1. C_L(D) is nonzero if and only if every pair of these r translated sets intersects. Thus these translates are 2-Helly, despite general parity-address laws not being determined by pairwise information.
2. There are (2^r−1)^L supported ordered offset vectors. Every nonzero fiber is a power of two.
3. For real t≥0, sum over supported D of C_L(D)^t=(2^r−2+2^t)^L. In particular for triples, the support grows as 7^L and the collision energy as 10^L.

## Recurrence and proof

Put D_0=0. The first step is possible exactly when the D_i mod 8 all belong to {0,2}, or all to {0,6}; all zero is the shared case. Nonzero residue 2 forces the base start to be 1 and that shifted start to be 3, whereas residue 6 forces the opposite. With all zero there are two base choices. After the step each difference goes to (9D_i+delta_i)/8, with delta_i=−2, +2, or 0 for residues 2,6,0 respectively. This is independent of the base choice in the shared case. On each admissible base residue, x=r_0+8u maps to 9u+constant, a bijection modulo 8^(L−1). Hence each shared step multiplies the fiber by 2 and each nonshared step by 1.

Pairwise feasibility forces all initial offsets mod 8 to form a clique for differences 0,±2. On the four-cycle of even residues such a clique is one vertex or two neighboring vertices; the base residue can therefore simultaneously satisfy every shifted start. After this step the new pair differences are exactly differences of the new base-relative offsets, including in the shared case. Pairwise feasibility at remaining depth thus implies simultaneous feasibility inductively. Translation conjugacy on opposite rails comes from y=x+12 swapping the macro letters, so normalizing each minus start by subtracting 12 gives the same statements for mixed rails.

At each step there are 1+2(2^(r−1)−1)=2^r−1 allowed offset patterns, each continued by a bijective affine map modulo 8^(L−1) in each coordinate. The common pattern has weight 2 and all others weight 1, so the claimed moment and support laws follow by induction. The bound concerns agreement on the open two-block grammar, not coalescence or the entire joint parity law. It does not force any fixed positive start to exit; finite cylinders can change initial representative at every depth.

## Archive dictionary and next test

The [old two-sided table overlap](https://github.com/eliottcassidy2000/math/blob/665219aac3738d671c15a2aa1cf183f930323b96/research/collatz-two-sided-table-exact-overlap.md) distinguishes literal lifted cells from equal ring residues. The [ordinary-clock collision dimension](https://github.com/eliottcassidy2000/math/blob/c0995c098a4e740a4662a71a06c056659ff795af/05-knowledge/results/ramanujan_collatz_ordinary_clock_ternary_collision_dimension_20261211.md) tracks named parity sectors, and [Walsh paired completions](https://github.com/eliottcassidy2000/math/blob/e653963e1536b2b6266fac2d3759814a75255ed3/research/walsh-paired-completions-and-thirty-nine-frames.md) retain ordered pairs before taking a common read. This grammar supplies an explicit case where pair consistency actually glues at all orders, unlike arbitrary parity-count observations. The loss is the absolute representative and its positive height. A decisive next test is whether a third macro block creates a genuine triangle obstruction, or whether one can retain a comparable Helly property when a bounded number of departures is allowed.

## Exact replay
For triples at depths 1–4, all 2,800 supported offset pairs agree with the recurrence, collision energy, and pairwise feasibility; the last loop also tests unsupported pairs of individually feasible offsets.
```js
const mod=(x,m)=>((x%m)+m)%m;
function count(D,L){let n=1;for(let k=0;k<L;k++){const d=D.map(x=>mod(x,8));if(d.every(x=>x===0))n*=2;else if(d.every(x=>x===0||x===2)){}else if(d.every(x=>x===0||x===6)){}else return 0;
D=D.map((x,i)=>(9*x+(d[i]===2?-2:d[i]===6?2:0))/8);
}return n}
function sup(L){let S=[0];for(let k=1;k<=L;k++){const Q=8**k,M=8**(k-1),T=[];for(const r of S)for(let j=0;j<8;j++){const x=r+j*M;let y=x;for(let i=0;i<k;i++){let a=mod(y,8);if(a!==1&&a!==3){y=null;break}y=(9*y+(a===1?7:5))/8}if(y!==null)T.push(x)}S=T;}return S}
let checks=0;
for(let L=1;L<=4;L++){const S=sup(L),M=8**L;const T=new Map();for(const x of S)for(const y of S)for(const z of S){const u=mod(y-x,M),v=mod(z-x,M),k=u*M+v;T.set(k,(T.get(k)||0)+1)}
if(T.size!==7**L||[...T.values()].reduce((s,x)=>s+x*x,0)!==10**L)throw Error("moment");
for(const [k,n] of T){const u=Math.floor(k/M),v=k%M;if(count([u,v],L)!==n||!count([v-u],L))throw Error("fiber");checks++}
const B=new Set();for(const x of S)for(const y of S)B.add(mod(y-x,M));
for(const u of B)for(const v of B)if(B.has(mod(v-u,M))!==T.has(u*M+v))throw Error("Helly");
}
if(checks!==2800)throw Error(checks);
```
