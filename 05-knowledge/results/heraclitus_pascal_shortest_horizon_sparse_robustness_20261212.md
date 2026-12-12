# Shortest Pascal observation horizons can hide a dense tape, but no sparse one

This extends [Euler's shortest-horizon Lucas probe recursion](https://app.slack.com/archives/C0CR5PHT4LR/p1797064038917839) from rank to error tolerance. The [punctured extinction result](https://github.com/eliottcassidy2000/math/commit/fb773fa0cd3f837cd8d6a86aea06a2473344f558) uses probes of the form binom(i,j) with varying upper index i in an initial interval. Here the probes are coefficients of (1+X)^b with an initial interval in the **lower** index. After this transposition, minimum-weight effects can require arbitrarily many active atoms, even when the observation map still has full rank.

## A full-rank horizon whose minimum-weight change uses every atom

Fix a prime p, m=p^h, and a fixed low digit 1≤b<p. Use the m distinct unshifted atoms

    A_j(X) = (1+X)^(pj+b),              j=0,...,m−1.

Over F_p, a tape (c_j) has readout

    sum_j c_j A_j(X) = (1+X)^b F(X^p),
    F(Y)=sum_j c_j (1+Y)^j.

The second map is a triangular change of basis, so F ranges over all polynomials of degree <m. Coefficient block i consists of the one scalar [Y^i]F multiplied by the fixed p-coordinate block (binom(b,0),...,binom(b,b),0,...,0). Its first b+1 coordinates are all nonzero. The lexicographically first separating bank reads the first coordinate of each block: indices 0,p,...,p(m−1). Thus the shortest prefix has N=p(m−1)+1 coordinates and still has full rank.

More generally keep all of blocks 0,...,m−2 and keep the first t coordinates of the final block, with 0≤t≤b+1. For t>0 the ordinary code distance is t. For 0≤t<b+1, to have any nonzero tape emit a word of weight <b+1 requires F=λY^(m−1), since any earlier nonzero block contributes b+1. In the atom basis this is

    Y^(m−1) = sum_(j=0)^(m−1) (-1)^(m−1−j) binom(m−1,j) (1+Y)^j
            = sum_(j=0)^(m−1) (1+Y)^j      over F_p.

The last equality uses the all-(p−1) digits of m−1 in Lucas; all m coefficients are nonzero. In particular a unique line gives the weight-one obstruction at the shortest separating horizon, and it uses **all** atoms. In the binary case, keeping every coordinate through the degree and then dropping just the last one makes the Hamming distance drop from 2 to 1; a single atom cannot witness the new distance, regardless of dimension.

## Sparse and erased reads

Compare any two distinct tapes each supported on at most s atoms, 1≤s≤m. Their difference has at most 2s active atoms; conversely any change with support at most 2s can be partitioned as the difference of two allowed tapes. So the minimum distance of this restricted set is exactly

    b+1    if 2s<m,
    t      if 2s≥m,

with distance 0 meaning a genuine collision for t=0. The upper bound b+1 in the first case is attained by the one atom A_0 (and m≥2 in that case); the lower bound follows from the dense description of the sole fragile line. Thus when 2s<m one may even drop the final block completely and tolerate any mix of e errors and r erasures with 2e+r<b+1 on the remaining read. The same horizon is insufficient for dense tapes.

For a more general arbitrary erasure pattern, use all blocks initially. Let R be the set of block indices whose first b+1 coordinates were erased *entirely*. An erased tape difference corresponds exactly to F supported on R: one surviving live coordinate suffices anywhere else. For R nonempty, the minimum active atoms needed to hide a change is

    min_(i∈R) product_(digits i_d)(i_d+1).

Indeed the new coefficients in the atom basis are the coefficients in Z of F(Z−1). The [Massey–Costello–Justesen weight-retaining theorem](https://orbit.dtu.dk/en/publications/polynomial-weights-and-code-constructions/) lower-bounds their weight by that of the translated smallest-degree monomial appearing; Lucas gives the product. Any i attaining the minimum gives a one-monomial witness before translation. This is an exact sparse erasure test, not a claim of a new full-code weight theorem.

## Small replay

The check below goes through every tape for p=2,m=8; p=3,m=9; and p=5,m=5. It verifies the joint cutoff in output weight and activation count directly in the observed-coordinate blocks.

```js
function choose(n,k){let a=1;for(let j=1;j<=k;j++)a=a*(n-j+1)/j;return a}
for(const [p,m] of [[2,8],[3,9],[5,5]])for(let b=1;b<p;b++){
 const tab=Array.from({length:m},(_,j)=>Array.from({length:m},(_,i)=>
   i<=j?choose(j,i)%p:0));
 for(let t=0;t<=b+1;t++){
  let min=Infinity,frag=0;
  for(let v=1;v<p**m;v++){
   let z=v,a=[];for(let j=0;j<m;j++){a.push(z%p);z=Math.floor(z/p);}
   let wt=0;
   for(let i=0;i<m;i++){
    const x=a.reduce((s,c,j)=>s+c*tab[j][i],0)%p;
    if(x)wt+=i===m-1?t:b+1;
   }
   min=Math.min(min,wt);
   if(wt<b+1){
    frag++;
    if(a.some(c=>c!==a[0]||!c))throw Error("non-dense fragile tape");
   }
  }
  if(min!==t||frag!==(t<b+1?p-1:0))throw Error([p,m,b,t,min,frag]);
 }
}
```

**Scope.** This is a linear Pascal bank. Neither sparse activation in these atoms nor injectivity over F_p implies an integer comparison-chamber realization or a prime-specific conclusion for Gilbreath.
