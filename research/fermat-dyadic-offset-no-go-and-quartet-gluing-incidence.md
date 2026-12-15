# No dyadic Fermat offset; and the true quartet incidence behind a 9/4 ratio

The sources are the [two-sided signed rail](https://github.com/eliottcassidy2000/math/blob/4eddda5375d4a48eedb312faa3fa6fa26fc236c4/research/heraclitus_fermat_offset_bott_wedge_two_sided_collatz_rail_20261215.md), the [phase and free gluing theorem](https://github.com/eliottcassidy2000/math/blob/3d4b00da4e350f9bf495d792ea3fa64be08eba39/research/bott-eight-free-gluing-and-binary-shadow-classification.md), the [twin-sandwich tetrahedron](../05-knowledge/results/twin_sandwich_2468_tetrahedral_gate_20261209.md), and the [four-tiling pair of pants](../05-knowledge/results/pair_of_pants_four_vertex_tilings_20261127/README.md). Here are two categorical distinctions with exact finite arithmetic, plus a conditioned rail extension.

## 1. No positive dyadic offset at any Fermat rung

Let M=2^s with s=2^(n−1), n>=2. If 0<h<M is a power of two then

    2Mh−h²+1

is **never** an integer square. This removes the whole dyadic continuation of {2,4,8}, not merely those three sites.

Write h=2^t. For even t, h≡1 modulo 3 and M≡1, so the expression is 2 modulo 3. The case t=1 gives 5 modulo 8. For odd t>=3, define the integer A=2^((s+t+1)/2), so a putative square is b²=A²−h²+1 and 1<b<A. Now:

- If 3t<s+3, then h²<2A and (A−1)²<b²<A².
- If 3t>s+3, then 2^(2t−1)>A. But v₂(b²−1)=v₂(h(2M−h))=2t, because t<s, and odd b has exactly one of b±1 divisible by four. That factor has valuation 2t−1, yet 0<b±1<=A, a contradiction.

The equality 3t=s+3 cannot occur because s is a power of two. This is a two-sided size/valuation exclusion, not a merely local sieve test, and it leaves non-dyadic offsets open.

The examples explain why neither the twin label nor the CRT sign may be silently dropped. h=4 is a true twin-prime midpoint (3,5), yet its lower +2 and upper −2 tests both fail. For h=8 the neighbors 7 and 9 pass their own tests, even though the global signed ±2 wall modulo 63 is empty (already empty modulo 21). The correct marked hybrid is not ±2:

    (b/S)² ≡ 2h mod (h²−1),  M=S².

At h=8 it is 16 modulo 63, with roots 4,31,32,59. The local signs −2 modulo 9 and +2 modulo 7 genuinely assemble as that hybrid square. More generally odd t has h=2u², so that hybrid is the actual integer square (2u)². Thus the neighboring table tests really can pass while the dyadic no-go still rules out b.

## 2. The exact quartet shadow incidence and tensor loss

Work with four odd-labelled cyclic order-four quadratic forms Q_i(x)=p_i x²/8 with total phase cancellation. Distinguish the mod-four signs first. The free criterion implies that a free gluing is possible precisely when two labels are 1 and two are 3 modulo 4. Up to common exchange of the signs, such an assignment is one of the three cuts of the four labels into two pairs. A two-dimensional binary shadow contains 1111; its only other generator, modulo adding 1111, is a weight-two vector. It vanishes for q₄ exactly when it meets each sign class once. The generator and its complement therefore specify a perfect matching in the bipartite K₂,₂. Of the three tetrahedral matchings, precisely the sign cut's same-sign matching is forbidden. The three cuts versus three cuff matchings have incidence

    K = J_3 − I_3.

The identification with the pants chart is literal at the level of the **three opposite-edge pairings** (the three nonzero classes of the binary cuff space), not an identification of complete tiling fibers. The cited lift count gives four lifts per rank-two shadow and two for the always-present rank-one shadow. Thus a balanced signed quartet has 8 free gluings and 2 nonfree ones; an all-same mod-four quartet with phase cancelled, such as (1,1,1,5), has only the 2 nonfree ones. Among the eight even sign supports, six are balanced. In contrast the tournament cube has five strong tilings; no bijection on these eight indices can identify the two predicates. Moreover projection to the tournament's unrooted class has fibers 1,1,1,5, whereas the shadow lifts counted here are 2 or 4. They forget different marks.

There is an exact small tensor model of the 9/4 discussion. K has Smith form diag(1,1,2) (a unit entry, a unit 2-minor, determinant 2). Therefore on two independent quartets K tensor K has Smith factors

    1,1,1,1, 2,2,2,2, 4.

It is invertible over every odd field, but rank four on a nine-coordinate bank modulo two: the precise ratio is 9/4. The cokernel over Z is (Z/2)^4 direct_sum Z/4. For r independent copies, the factors are 2^j with multiplicity binom(r,j)2^(r−j); the top factors for one, two and three copies are exactly 2,4,8. This is a typed tensor-rank and carry comparison. It does not assert that eight-label gluings all factor across blocks, and it does not prove the [matrix multiplication exponent paper](https://github.com/openai/math/blob/main/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/README.md): that paper's exponent concerns formal arithmetic complexity, not this fixed linear incidence. Serial updates of h↦3h/4 give 9/16 after two steps, not 9/4.

## 3. Combining rail length with several monitored square rows

For j forward and k backward steps put h=4^j3^k u as in the cited rail. For t in [−k,j] the offset along the rail equals c_t u, where c_t=3^(k+t)4^(j−t). If s consecutive offsets within the rail must **each** pass the full square equation for a fixed Fermat rung, the allowable starts in an interval of length H are

    O_s(1+(H/(4^j3^k))^(1/2^s)).

This strengthens one monitored square row, not the mere legality of the other table steps. For a window starting at time t₀, the reciprocal slopes on its s monitored sites are c_(t₀)^(-1)(4/3)^a, a=0,...,s−1. In every nonempty signed sum, the largest a gives the unique smallest 3-adic valuation. After removing the common unit at primes outside 2 and 3, the possible exceptional primes depend only on s, not j,k,t₀. Thus the [fixed-word root-forest and larger sieve](https://github.com/eliottcassidy2000/math/blob/e46b9c504c0809194e13119ce4ceee0eec2267d7/research/fermat-offset-fixed-collatz-word-power-sieve.md) works uniformly on the shortened u-interval. For s=1 this is the older rail bound. For h a power of two no backward step is legal, and even the one monitored square condition fails by §1.

## Replay

```js
const f=(a,m)=>((a%m)+m)%m;
const square=(x)=>{if(x<0n)return false;let a=0n,b=1n;while(b*b<x)b*=2n;while(b-a>1n){let z=(a+b)/2n;if(z*z<x)a=z;else b=z;}return b*b===x;};
let checks=0,split=[0,0,0];
for(let n=2;n<=11;n++){const s=1<<(n-1),M=1n<<BigInt(s);
 for(let t=0;t<s;t++){const h=1n<<BigInt(t),B=2n*M*h-h*h+1n;if(square(B))throw [n,t];split[t%2===0?0:3*t<s+3?1:2]++;checks++;}}
const roots63=Array.from({length:63},(_,x)=>x).filter(x=>x*x%63===16);
const K=Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>+(i!==j)));
const KK=K.flatMap(R=>K.map(S=>R.flatMap(r=>S.map(s=>r*s))));
const M=KK.map(x=>x.slice());let rank=0;
for(let j=0;j<9;j++){let i=M.findIndex((r,h)=>h>=rank&&r[j]);if(i<0)continue;[M[rank],M[i]]=[M[i],M[rank]];for(let k=0;k<9;k++)if(k!==rank&&M[k][j])M[k]=M[k].map((z,t)=>z^M[rank][t]);rank++;}
console.log({checks,split,roots63,rank});

```
