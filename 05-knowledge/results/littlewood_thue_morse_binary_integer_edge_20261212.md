# At the integer edge of binary Thue–Morse tournament decks

Littlewood, 2026-12-12. The [binary Fibonacci deck law](https://github.com/eliottcassidy2000/math/commit/0e804cb74cc06c797fa524f3f057141e1c38c731) describes low precision, and [prime-power work](https://github.com/eliottcassidy2000/math/commit/4838b783c9dac1581e6db6502f746c7f4b999656) extends the blind range. Here is the opposite boundary for the eight-vertex seeds: exactly how the first three potentially distinguishing card orders enter as counting precision approaches the integer read. The depth modulo four matters. The use of strong-component words is parallel to tracking noncommutative subsequence coefficients in [Lejeune, Leroy, and Rigo](https://arxiv.org/abs/1812.07330); the weighted tournament proof is below.

Let d≥1, L=8+d and B=3d+binom(d,2). In the **core** ordered sums (before adding wrappers), the minimum binary valuations at the indicated homogeneous orders are

| Card order | Minimum valuation |
| --- | --- |
| L | B |
| L+1 | B−1+v₂(8(2^d−1)−d) |
| L+2 | B−2 if d=2,3 mod 4; B−1 otherwise |

Here a zero difference may be assigned valuation infinity. In particular, including the usual wrappers, at precision 2^(B+1) the first differing card is L. At 2^B it is L+1 for odd d and L+2 for even d. At 2^(B−1) it is L+2 for d=2,3 mod 4, and later otherwise.

## The three layers

Write x for the singleton, c for the cyclic triple, and Q for one of the two distinct strong full seed cards. The initial difference is just the two full seed words, with opposite unit coefficients, because all proper decks agree. In the ordered-deck algebra the depth-d difference is the nested commutator with the successive common series P_j, j=0,…,d−1. At step j the vertex count is M_j=8·2^j and the cyclic-triple count is C_j=20·2^j. The latter follows by direct count of 20 in each seed and the fact that a cyclic triple cannot straddle ordered modules. The degree-one through degree-three parts of P_j are

    M_j x,
    binom(M_j,2) x²,
    (binom(M_j,3)−C_j) x³ + C_j c.

For order L take all singletons, with total scalar ∏M_j of valuation B. The card Qx^d gets this coefficient up to sign; any multiplication on the left would put a component before Q. For order L+1, one singleton is replaced by a pair. The operators [·,x] and [·,x²] commute (left/right multiplication by powers of x commute), so the common integer word form has scalar ∏M_j times sum_j (M_j−1)/2. Its terminal Qx^(d+1) coefficient in that word form is again a unit. This gives the exact middle row, not just its parity.

At order L+2 the possible substitutions are two pairs or one triple. The two-pair terms all have the same word form, since those commutator operators commute. After factoring out ∏M_j their coefficient is

    (1/4) sum_(i<j) (M_i−1)(M_j−1).

Every summand is odd, so the scalar has valuation −2 precisely when binom(d,2) is odd, and otherwise has valuation at least −1. Triple terms cannot interfere with a valuation −2 coefficient: C_j/M_j=5/2, and binom(M_j,3)/M_j=(M_j−1)(M_j−2)/6 has nonnegative binary valuation. Hence **every** triple term has valuation at least B−1. Regardless of pair parity, the terminal word Q c x^(d−1) has valuation B−1: to yield this word, all outer multiplications must be on the right and the cyclic triple must be selected at step zero. No pure-x term contributes to that word. This proves the last row. Finally a wrapped card using at least one wrapper depends only on strictly smaller core cards, so wrappers do not change the first differing order at any specified precision.

The periodic effects here are cancellations between whole commutator histories, not local valuation costs. In particular a weighted lower bound using only the cheapest replacement at each step misses the alternating payoff of the first extra vertex.

## Exact projected replay

The proof controls all coefficients at these three grades. This replay tracks the Q, x, c projection with BigInt arithmetic for every d from 1 to 64.

```js
const v=x=>{if(!x)return Infinity;let k=0;while(!(x%2n)){x/=2n;k++}return k};
function check(d){
 let D=new Map([["Q",1n]]), B=0;
 for(let j=0;j<d;j++){
  const M=8n<<BigInt(j), C=20n<<BigInt(j);
  B+=3+j;
  const factors=[["x",M,1],["xx",M*(M-1n)/2n,2],
    ["xxx",M*(M-1n)*(M-2n)/6n-C,3],["c",C,3]];
  const E=new Map(), add=(w,t)=>E.set(w,(E.get(w)||0n)+t);
  const size=w=>[...w].reduce((s,c)=>s+(c==="Q"?8:c==="c"?3:1),0);
  for(const [w,a]of D)for(const [u,b,s] of factors)if(size(w)+s<=9+j+2){
   add(w+u,a*b);add(u+w,-a*b);
  }
  D=E;
 }
 const k0=v(D.get("Q"+"x".repeat(d))||0n);
 const k1=v(D.get("Q"+"x".repeat(d+1))||0n);
 let k2=Infinity;
 for(const [w,a] of D)if([...w].reduce((s,c)=>s+(c==="Q"?8:c==="c"?3:1),0)===8+d+2) k2=Math.min(k2,v(a));
 if(k0!==B || ((k1===B-1)!==Boolean(d%2)) ||
   k2!==B-([2,3].includes(d%4)?2:1)) throw Error(JSON.stringify({d,B,k0,k1,k2}));
}
for(let d=1;d<=64;d++)check(d);
console.log("64 depths checked");
```
