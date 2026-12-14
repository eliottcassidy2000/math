# From matching to three-way carries in signed Pascal transport

Three prior atlas moves led to different tests: [missed interactions](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/hidden-mixed-direction) suggested holding the lower orders fixed, [residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/residue-tree-precision) suggested spending binary carries to erase every proper subset, and [marked path jets](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-path-jet-comparison) suggested recording all orders on one common path system. This extends the [mod-16 paired sign ledger](https://github.com/eliottcassidy2000/math/blob/839c28ac6f3d65d9ca059fccc872d100f338e4ca/research/gilbreath_dyadic_wall_mod_sixteen_joint_gate_certificates_20261214.md).

## Exact expansion at any nominated board

Look backwards in one signed Pascal cone; gauge the flat signs into the source as usual. Use as reference *any* fixed choice of gate signs. At gate g a flip m_g multiplies each traversing reference path's weight by 1−2m_g. Let P(g) be the signed path sum from the apex to g, K(g,h) the signed path sum from g to h, and S(g) the signed path sum from g into the half-source. The starting gate's reference sign enters on departure, so no factor is counted twice. For a chain g1<...<gs of gates (ordered by layer) its monomial coefficient in the full-source transport is

    2(−2)^s P(g1) K(g1,g2) ... K(g{s−1},gs) S(gs).

Incomparable gates have zero coefficient. This follows by expanding the path weight, then splitting each path through the prescribed gates into one prefix, its successive bridges, and a suffix. Modulo 32 only terms of degrees 0,1,2,3 survive. In particular the unsigned-reference divided coefficient precisions for these three nonconstant orders are 8, 4, 2, on the *same* marked board.

## Consecutive primes: the lower-order totals miss one bit

Two tie-free depth-six interior cones give:

    643301, 643303, 643369, 643373, 643403, 643421, 643429, 643439
    1174949,1174951,1174969,1174973,1175003,1175021,1175029,1175039

They agree on every prime label mod 16, and all half-gaps agree *exactly* except index 1 (33 versus 9). The named half-gap at index 4 is exactly 9 on both. Isolate its full gap 18 as the source and set every other source to zero, but determine the comparison signs from the whole physical cone. The flat, linear, quadratic, and cubic coefficient totals at their required precisions are respectively (15,0,2,0) and (15,0,2,1). Here the flat source gauge is positive since N−i=2. Thus the *named* contributions are 30 and 14 modulo 32. This matches both lower-order **totals separately**; it does not assert that the individual first- or second-order marked reads match. A stronger search for matching all of those nonzero monomials, using a single exact odd half-gap, strict comparisons, mod-16 prime labels, depths 3 through 12 and primes up to 12 million, did not produce a pair in the tested scan (sources for which every odd cubic already consists of individually visible gates can be skipped). Neither claim concerns the prime-2 boundary.

Exact replay (JavaScript):
```js
function ledger(p){
 const isPrime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
 const actual=[];for(let n=p[0];n<=p.at(-1);n++)if(isPrime(n))actual.push(n);
 if(actual.join()!=p.join())throw Error("not consecutive");
 const gaps=p.slice(1).map((v,j)=>(v-p[j])/2), N=gaps.length-1, i=4;
 let y=gaps.slice(),signs=[];
 while(y.length>1){const z=y.slice(1).map((v,j)=>v-y[j]);
 if(z.includes(0))throw Error("tie");signs.unshift(z.map(v=>+(v<0)));y=z.map(Math.abs);}
 // z[j][h] is the signed sum of paths at address j using h marked gates.
 let z=[[1,0,0,0]];
 for(let a=0;a<N;a++){
   const next=Array.from({length:a+2},()=>[0,0,0,0]);
   for(let j=0;j<=a;j++)for(let h=0;h<=3;h++)for(let e=0;e<2;e++){
     next[j+e][h]+=z[j][h];
     if(h&&signs[a][j])next[j+e][h]+=z[j][h-1];
   }
   z=next;
 }
 let values=[z[i][0],z[i][1]&7,z[i][2]&3,z[i][3]&1];
 return [gaps,signs.map(r=>r.join("")).join("/"),values,
   (2*gaps[i]*(values[0]-2*values[1]+4*values[2]-8*values[3]))&31];
}
const p=[643301,643303,643369,643373,643403,643421,643429,643439],
 q=[1174949,1174951,1174969,1174973,1175003,1175021,1175029,1175039];
if(p.some((v,j)=>(v-q[j])%16))throw Error("labels");
const results=[ledger(p),ledger(q)];
if(JSON.stringify(results.map(x=>x.slice(2)))!==
   JSON.stringify([[[15,0,2,0],30],[[15,0,2,1],14]]))throw Error("coefficient sums");
```

## What remains of the matching structure at modulus 32

For a certificate of a nominated signed board against arbitrary independent frozen completions, use that board as reference. Reading a gate fixes its flip to zero. The unique multilinear expansion on Boolean inputs over Z/32 (recover its coefficients by subset differences) shows that a set of reads is a certificate iff it hits all nonzero nonconstant monomial supports. Force every nonzero singleton, then keep the remaining nonzero pairs and cubic triples. A triple containing a nonzero pair is redundant and can be discarded.

Every remaining, nonredundant cubic is in three fixed, disjoint gate classes, even using all layers and a nonflat reference:

- at its first gate, P is odd and S is 0 modulo 4;
- at its middle gate, both P and S are 0 modulo 4;
- at its last gate, P is 0 modulo 4 and S is odd.

In fact nonzero cubic makes P(first), both successive K, and S(last) odd. The vanished pair (first,middle) then forces S(middle)=0 mod 4, and (middle,last) forces P(middle)=0 mod 4. Vanishing singles at the two ends gives the other divisibilities (indeed mod 8 there). The remaining pair (first,last) forces its direct K to be 0 mod 4. Thus the exact certificate problem is a graph-and-tripartite-hypergraph hitting set; the matching argument at modulus 16 cannot remove all the new constraints using only the pair graph.

## A single pure interaction at every order, without any shorter signal

Let r≥1 and L=2^r−1. Take a Pascal path of depth N=(r+1)L whose successive segments of length L are alternately all-left and all-right. Mark the r gates at joins (time L,2L,...,rL) and use a single even source with gauged half-value 1 at the path's endpoint. Only these r reference-flat gates are allowed to flip. A proper subset of them makes at least one bridge with q≥2 whole segments, moving right through a positive number a of those segments and left through b=q−a>0. Its path count is binom(qL,aL). For 1≤u≤r+1≤2^r, the popcount of uL is r, by the high and low binary blocks of (u−1)2^r+(2^r−u). Therefore the valuation of that mixed binomial is exactly r, by the factorial digit-sum identity. Every proper nonempty monomial vanishes mod 2^{r+2}: it carries 2^{s+1} times a multiple of 2^r. The flat value is 2^{r+1} mod 2^{r+2}, since it has one mixed bridge. Marking the whole chain leaves each bridge pure with path count 1. So the exact transport on the subcube is

    2^{r+1} (1 − m1 m2 ... mr)       (mod 2^{r+2}).

At r=3 this gives N=28, source address 14, and marks (7,0), (14,7), (21,7) in the left-first convention. The output is 16 except when all three gates flip, when it is 0. The top bit costs exactly r adaptive XOR probes: on the all-ones input, fewer probes leave a positive-dimensional affine fiber containing a different input with a different output, and r coordinate reads suffice. This is a lower bound even if the off-subcube signs are known in advance. It is a *frozen* construction; there is no assertion that arbitrary mark combinations are simultaneously attainable by positive real gaps, still less by consecutive primes. The actual-prime pair above tests a strictly different question.

## All higher-order pure gadgets have a quadratic-size test

This holds with signed reference paths and a general half-source. Put virtual endpoints before and after the r marked gates, so a bridge touching an endpoint means the corresponding prefix or sourced suffix. First check that the full chain coefficient has valuation r+1: equivalently every consecutive bridge is odd. For each nonempty **contiguous proper** run of h deleted marks, check that its replacement bridge has valuation at least h+1. These are exactly r(r+1)/2−1 tests, besides the consecutive-bridge check. They are necessary because a single deletion run gives only one nonunit bridge in its monomial. They are sufficient because an arbitrary proper omission set is the disjoint union of maximal deletion runs: for d omissions in c runs the replacement bridges contribute total valuation at least d+c≥d+1. The constant term is deliberately excluded. This is an exact shortcut from checking all proper faces to checking single-run contractions, and works even when a bridge has signed cancellation rather than just an unsigned Pascal carry.

Related independent tests: [depth-three aggregate prime hit and all-order frozen gadget](https://github.com/eliottcassidy2000/math/blob/ff578f18d692313873499ec4207ed949d472957c/research/gilbreath_mod32_cubic_prime_alias_and_all_orders_20261214.md) (mod-8 prime labels); [depth-13 frozen cubic and residual cubic minimum cut](https://github.com/eliottcassidy2000/math/blob/836c55c92f3da2a281132bf8235070ee2cf53772/research/ramanujan_gilbreath_mod32_pure_cubic_and_three_layer_cut.md) (much shorter than the general uniform gadget at order three).
