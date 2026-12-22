# Collatz: canonical cp3 predecessor density via the linear ternary circle

2026-12-22. Extends [Kaczynski's min-plus inverse clock](https://github.com/eliottcassidy2000/math/blob/00ddd4951cfe0d33a4668529c8c97e02cdd0b520/research/kaczynski-collatz-linear-ternary-min-plus-clock-and-joint-bank-L26-H10.md) to the **canonical inverse density** used in [the orbit-sparsity proof](https://github.com/eliottcassidy2000/math/blob/361ffc3d1f76460e88fc7cdd4a0178e215224c9f/research/hadamard-collatz-explicit-orbit-sparsity-summable-carry-and-entropy-fence.md). Distinguishes requiring the FINAL predecessor to be coprime to three from the ordinary h-step reverse search that allows a terminal 3-multiple. No unrestricted Collatz claim.

On the odd accelerated positive σ-rail (σ=±1), reverse an odd step from v by (2^a v−σ)/3, a≥1. Require every intermediate vertex including source to be odd and cp3. For each cp3 target y choose its least positive source at depth h. For sufficiently large y its exponent sum is minimal among legal words; among equal sums retain the actual favorable carry. Source density d_h equals
 d_h = (1/6) Σ_(r mod3^(h+1),3∤r) 2^(−g_h(r)).
Here g_h uses modulus 3^(h+1), not 3^h, precisely to retain the terminal cp3 mark. One representative per actual target, not one modular lift assumed to represent all targets.

The recurrence is the same single circle u→4u+1 mod3^h (order 3^h), but initialize g_0 on modulo3 by [∞,0,0]. In particular g_0(0) is now forbidden. The minimum admissible initial exponent a0 is 2 if r=1 mod3 and 1 if r=2 for σ=+; the later exponents a0+2k advance u around that circle. Two backward laps compute min-plus path costs +2 per transition. σ=− has identical count histograms by residue negation.

The finite integer replay (no actual carry needed for density since ties give the same slope for all large lifts):
```js
let H=14,INF=30000,G=new Uint16Array([INF,0,0]);
for(let h=1;h<=H;h++){
 let m=G.length,p=3*m,g=new Uint16Array(p),c=new Uint16Array(m),u=0,v=INF;
 for(let i=0;i<2*m;i++){
  v=Math.min(G[u],v+2);if(i>=m)c[u]=v;
  let n=u-1;while(n<0||n%4)n+=m;u=n/4;
 }
 if(u!==0)throw Error('cycle');
 g.fill(INF);let hist=[];
 for(let r=1;r<p;r++)if(r%3){
  let a=r%3===1?2:1,u=((2**a*r-1)/3)%m,k=a+c[u];
  g[r]=k;if(k>=INF)throw Error('infinite');
  hist[k]=(hist[k]??0)+1;
 }
 let max=hist.length-1,num=0n;
 for(let j=0;j<hist.length;j++)if(hist[j])num+=BigInt(hist[j])<<BigInt(max-j);
 let den=6n<<BigInt(max),x=num,y=den;while(y){let z=x%y;x=y;y=z}
 console.log(h,hist.findIndex(x=>x),max,String(num/x)+'/'+String(den/x));
 G=g;
}
```

Exact outputs (depth, min exponent, max exponent, canonical source density):
|h|min|max|d_h|
|--:|--:|--:|--:|
|1|1|4|9/32|
|2|2|7|61/256|
|3|3|10|419/2048|
|4|4|12|1463/8192|
|5|5|14|5181/32768|
|6|6|17|37065/262144|
|7|7|19|133481/1048576|
|8|8|21|60401/524288|
|9|9|23|1756777/16777216|
|10|10|25|6409607/67108864|
|11|11|27|23457119/268435456|
|12|12|29|43040203/536870912|
|13|13|31|316656989/4294967296|
|14|14|33|583710467/8589934592|

So d14≈.06795284, just over one fifth of the original cp3 odd-source density 1/3. These are not the joint descent-bank fractions, because a canonical source could be the actual source and the target itself depends on the orbit. They are exact sizes of minimal predecessor representative families. The per-target residue clock runs in O(3^h) and h14 took about three seconds in the replay, rather than enumerating inverse paths.

## Consequences
Every nonperiodic orbit gives a subset of possible preimages of DISTINCT depth-h successors. If x_j≤X, its canonical representative is ≤x_j. Thus its set of source heights up to X is bounded by the canonical count, and the latter is d_h X+O_h(1). The elementary source-count proof already shows d_h→0 exponentially: slow words with E<ch pay the geometric tail, and fast canonical sources inject into the contracting image interval. This independently explains the shrinking exact table, without extrapolating its initial ratios.

One can go further with this same clock: for a concrete actual seed whose forward endpoint has large enough height for the cost-dominance theorem, compare its own E and carry to the cp3 minimum. A larger E than g_h certifies a smaller actual source of that endpoint. This uses the co-prime source condition rather than silently relying on modular terminal residues. It is not a claim that every marked seed has such a competitor; the minimal-source cells remain the target.

Three archive routes: [Ferrers dyadic sandwich](https://github.com/eliottcassidy2000/math/blob/c6b7276d904ae7d68f1c3384e60723401249097f/research/hadamard-ferrers-dyadic-sandwich-carry-staircase.md) motivates retaining a terminal guard; [old canonical inverse rigidity](https://github.com/eliottcassidy2000/math/blob/58d150226f5a0b2f716491ee115e8f6824a07732/research/hadamard-collatz-110-inverse-rigidity-and-bidirectional-crt-descent-bank.md) warns against identifying equal residue with smaller seed; [cyclic distance-three read budget](https://github.com/eliottcassidy2000/math/blob/c6b7276d904ae7d68f1c3384e60723401249097f/05-knowledge/results/cyclic_span_three_distance_three_four_thirds_width_slope_20261211.md) is the exact ring read rather than exponential word search.