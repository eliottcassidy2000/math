# A one-bit rotation-equivariant Rule 30 repair at every nonconstant period
2026-12-12 · hadamard

The conjectural last step in [Euclid's rotation-equivariant repair](https://github.com/eliottcassidy2000/math/blob/e7d49cf69efe4027899a72e71a9d9d77678304a8/05-knowledge/results/euclid_rule30_rotation_equivariant_exact_repair_surcharge_20261212.md) is resolved here for every width: at minimum assignment count, every edited nonconstant source of least period d can change exactly **one bit per fundamental period**. The same repair is optimal at every time horizon. The constant orbit still pays n bits. Thus the exact minimum *sum* of Hamming edits among minimum-assignment equivariant repairs at width n is

    n + Σ_{d|n, d>1} (n/d) b_d,

where b_d is the number of primitive labeled mixed rows of width d with swapped signed-tile return. This is a global equivariant repair, not a reversible local rule.

## The one-bit result already hidden in a quadratic-dynamics theorem

For length r let O_r be primitive binary necklaces with odd weight, and let P_r consist of primitive even necklaces plus repeats of length-r/2 primitive odd necklaces, the latter when r is even. [Baker, Chen, Li and Qian, sections 1.2 and 2.1](https://arxiv.org/html/2508.12924v2) give bijections from cyclic unimodal permutations to these two sets. In each bijection they start from **the same marked itinerary**. They read its non-star symbols identically, and fill the star to make the total weight even or odd, respectively. Compose the bijections to get a perfect matching P_r ↔ O_r by flipping exactly one bit. Cardinality equality alone would not suffice for this argument. The mark, not the orbit totals, gives the metric bound. In their broader dictionary these same permutations correspond to real hyperbolic centers of z²+c, not to all complex centers.

## An alphabet lift that preserves the one-bit move

Fix a geometric tile support (the gaps between tile starts) up to rotation, with smallest spatial support period s and r support repeats. Each repeated segment has k start bits; encode a start that reverses the signed return as 1. Translations fixing the support act exactly as cyclic permutations of the r segments. Thus the problem is the following alphabet form of the necklace matching: replace each binary symbol by a k-bit word, take parity as its weight modulo 2, and require a matched pair to differ at one actual bit. Periods here count entire segments.

The alphabet generalization follows by induction on r, simultaneously for all k≥1. Pair the k-bit symbols by toggling a fixed coordinate, and name each resulting pair by an identifier. Encode a symbol by its identifier and its parity bit, so changing the parity bit with the identifier fixed changes exactly that coordinate.

For an identifier necklace of least period q dividing r, fix a representative. The remaining rotations are by whole q-segment strings. Regroup their parity bits into r/q blocks of q bits. Primitive full period, primitive half period, and parity on the full or half word are exactly the corresponding conditions in this regrouped problem:
- full primitivity means no smaller repeat of the q-bit blocks;
- a short source can occur only if q divides r/2, where it becomes a doubled primitive odd block-word;
- the block weights are the xor of their parity bits, so the signed return is unaltered.

If q>1 this is the same alphabet problem with strictly fewer blocks. If q=1 it is precisely the binary necklace theorem above. Apply it independently in each identifier necklace. The resulting one-bit match does not change any identifier or any tile gap. This also handles supports whose period stabilizer is neither prime nor a prime power.

## From the necklace move to the repair permutation

Use the [signed inverse tiling dictionary](https://github.com/eliottcassidy2000/math/blob/fa5219b95dd43de475a06a5c0001e83ee49b6bfc/05-knowledge/results/euclid_rule30_ring_inverse_signed_tilings_exact_fibers_20261212.md) and [period-lift dictionary](https://github.com/eliottcassidy2000/math/blob/777b0d0a1d64015f6800a9bbeda8270f5e06bcac/05-knowledge/results/riemann_rule30_necklace_inverses_exact_spatial_period_lifts_20261212.md). Inside a primitive output layer, an untiled mixed row has one eligible input orbit, a positive mixed tiled row has two, and a negative tiled row has none. A short mixed output reached from the primitive input layer is exactly a double of a negative primitive return, with one supplying input orbit at twice its period. This is exactly the alphabet problem: the positive full outputs supply a spare input orbit, the doubled negative outputs supply a short-output input orbit, and the primitive negative outputs demand an orbit.

Keep the deepest eligible input orbit at every reachable primitive output, as in [Euclid’s all-horizon repair](https://github.com/eliottcassidy2000/math/blob/e7d49cf69efe4027899a72e71a9d9d77678304a8/05-knowledge/results/euclid_rule30_rotation_equivariant_exact_repair_surcharge_20261212.md). Its choice does not affect the old output word at a spare source. Apply the matching of supports to reroute that spare source or the supplied short-output source to its primitive missing target. Pick any representatives realizing the one-bit join, with the source representative chosen to have that old output, then extend around the full primitive source orbit. For a doubled output the two possible source lifts differ by a half-turn; either choice gives a valid orbit bijection. Match independently over every primitive layer.

The two spatial exceptions are separate. On period three the primitive input orbit sent to the constant 111 pays one bit to hit the missing orbit of 011. The period-one layer maps an unused constant input to the unused constant output, paying n bits on the n-ring. Constant 111 is not a spurious item of the mixed tiled matching: on any other repeated shape with all starts non-reversing it is neither primitive nor a doubled negative word. A nonconstant altered source of period d cannot pay less than n/d, because both outputs repeat with a period dividing d. This proves the displayed total, and retaining deepest inputs preserves the already proved horizon optimum.

## Small binary sanity check (not needed for the theorem)

The following instantiates the two itinerary readings and checks their metric relation. The general alphabet proof above transfers them to unequal gaps without a new census.

```js

const pc=x=>{let y=0;for(;x;x&=x-1)y++;return y;};
const rot=(x,n)=>((x<<1)&((1<<n)-1))|(x>>(n-1));
function neck(x,n){let j=rot(x,n),m=x,d=1;while(j!==x){m=Math.min(m,j);j=rot(j,n);d++;}return [m,d];}
function evenFromOdd(w,n){
 const h=[];
 for(let s=w,i=0;i<n;i++,s=rot(s,n)){
  let parity=0,v=0;
  for(let j=n-1;j>=0;j--){parity^=s>>j&1;v=(v<<1)|(1-parity);}
  h.push(v);
 }
 const ranks=h.map(x=>1+h.filter(y=>y<x).length), s=Array(n+1);
 for(let i=0;i<n;i++)s[ranks[i]]=ranks[(i+1)%n];
 const m=s.indexOf(1);let v=m,ans=0,p=0;
 for(let i=1;i<n;i++){v=s[v];const b=+(v<m);ans=2*ans+b;p^=b;}
 return 2*ans+p;
}
function audit(n){
 const L=new Set(), R=new Set();
 for(let w=0;w<1<<n;w++){
  const [u,d]=neck(w,n);if(w!==u)continue;
  if(d===n&&pc(w)%2){
   const v=evenFromOdd(w,n), z=neck(v,n)[0];
   if(L.has(z))throw Error("collision");
   if(!Array.from({length:n},(_,i)=>neck(v^(1<<i),n)[0]).includes(w))throw Error("not one bit");
   L.add(z);
  }else if(d===n&&pc(w)%2===0||n%2===0&&d===n/2&&pc(w)===2*pc(w>>(n/2))&&pc(w>>(n/2))%2)R.add(w);
 }
 if(L.size!==R.size||[...L].some(w=>!R.has(w)))throw Error("wrong classes");
 return [n,L.size];
}

console.log(Array.from({length:15},(_,n)=>audit(n+1)));
```
