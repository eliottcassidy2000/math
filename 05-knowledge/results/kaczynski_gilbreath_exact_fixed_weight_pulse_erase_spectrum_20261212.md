# Exact erase-time spectrum of a fixed number of marks in a dyadic Gilbreath run

2026-12-12. Generalizes the [one- and two-mark low-gap lifetime calculation](https://github.com/eliottcassidy2000/math/commit/13f811375d644714000f0f864d420bf58d01cfc6) to arbitrary marks on a finite parity-zero run. The input is the mark difference between two equal-parity ternary rows on such a run, or any abstract binary pulse in a finite XOR strip. It is not a claim about how actual prime gaps produce the marks.

Let W=2^m, let u be a nonzero W-bit seed, and put τ=min{t>=1: D^t u=0}, where D is adjacent XOR and the empty row is zero. For exactly K marked bits the possible erase times have the following complete characterization:

* τ=1 occurs iff K=W.
* For 2<=t<=W, let A be the least power of two >=t, R=W/A, and μ=A/2^popcount(t−1). Then τ=t is possible at weight K iff R divides K, and

      μ <= K/R <= A−μ,    K/R ≡ μ (mod 2).

In particular an odd number of marks forces erase time W for **every** placement. For even 0<K<W, the fastest time is W/2^v2(K) and the slowest is W−1. The only attainable power-of-two time for such fixed K is the fastest one. The actual mask, not its Hamming weight alone, chooses among the allowed intermediate times.

## Pascal duality and the highest marked monomial

The left reads c_j=(D^j u)_0 form the Pascal row transform of u. Its square is the identity, since the binomial composition gives binomial(j,i)·2^(j−i) at (j,i). Thus u_i = sum_{j subset-of i} c_j, with the subset condition on binary bits. The full t-th row is zero iff all its own left reads are zero (the transform on that shorter row is likewise triangular and invertible), equivalently iff c_t,...,c_(W−1) are zero. Consequently τ=1+max{j:c_j=1}. In particular the last surviving row consists entirely of 1s, because its next XOR row is zero.

Define E(W,t) to be the set of W-bit evaluations with highest Pascal index exactly t−1. At a dyadic split W=2H:
- If t<=H, these words repeat their first half, which lies in E(H,t).
- If t>H, put s=t−H. The words are (a,a+v), with a arbitrary and v∈E(H,s). This follows from whether the top variable occurs in a monomial.

For fixed v of weight w the attainable W-bit weights are exactly w,w+2,...,W−w (on each equal pair choose zero or two; unequal pairs contribute one). Every member of E(H,s) has parity even except at s=H, when parity is odd, since the last Pascal coefficient is the XOR of the entire half. The possible intervals are nested, so only the minimum w matters. It follows inductively that the minimum at width W and time t is W/2^popcount(t−1): repeat doubles it, while crossing the half removes the leading 1 of t−1 without changing the minimum. Applying the repeat reduction to width A gives the complete spectrum above.

For the fastest-time formula one may also use the whole code of words with erase time <=t: it has precisely all multiples of W/2^floor(log2 t) as weights. To see it, reduce by repeats to the smallest dyadic width A>=t. If t=A the code is full; otherwise t>A/2, the lower word v always has even weight and v=0 allows every even weight via (a,a). This gives the claimed minimum. For the slowest time, exact-time W−1 has interval [2,W−2] of even weights.

## Sparse exact read at an arbitrary run length

If only K initial mark positions are given, there is no need to generate the whole triangle, even if W is not dyadic. The candidate c_j is the value on the binary digits of j of the Boolean polynomial whose monomials are exactly the K marked indices: a monomial i contributes iff i is a submask of j. Find the lexicographically largest j<=W−1 where that polynomial is nonzero. Decompose [0,W−1] into at most O(log W) descending prefix cylinders; on each, discard monomials using a forced-zero bit, clear forced-one bits, and cancel equal remaining monomials mod 2. A nonempty reduced list is equivalent to a nonzero Boolean function there. In the first nonzero cylinder, fix its free bits greedily from high to low in the same way. The calculation takes O(K log K log W) deterministic operations with sorting and returns τ and its whole final row length. This is the multi-mark counterpart of a carry-free rectangle, with cancellation retained rather than counting possible paths.

Exact replay for the dyadic spectrum:
```js
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
for(const W of [1,2,4,8,16]){
 const seen=Array.from({length:W+1},()=>new Set);
 for(let x=1;x<2**W;x++){
  let a=Array.from({length:W},(_,i)=>x>>i&1);
  for(let j=1;j<W;j*=2)for(let i=0;i<W;i++)if(i&j)a[i]^=a[i^j];
  seen[1+a.lastIndexOf(1)].add(pop(x));
 }
 for(let t=1;t<=W;t++)for(let K=1;K<=W;K++){
  let A=1;while(A<t)A*=2;
  const R=W/A,mu=A/2**pop(t-1),k=K/R;
  const possible=t===1?K===W:Number.isInteger(k)&&k>=mu&&k<=A-mu&&(k-mu)%2===0;
  if(seen[t].has(K)!==possible)throw Error([W,t,K]);
 }
}
```
