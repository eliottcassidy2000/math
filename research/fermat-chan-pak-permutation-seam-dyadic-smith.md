# The first missing dyadic digit of a Hamilton seam

Continue the [named cut computation](https://github.com/eliottcassidy2000/math/blob/2092d0465cc2ac742095209a7e6bbfdb6b644c1f/research/fermat-tate-exchange-gilbreath-prime-rectangle-and-hamilton-seam.md). For k ports put K[a,b]=1 if a b is a k-cycle, 0 otherwise, for a,b in S_k. All claims concern the universal compatibility matrix, before imposing which path covers a specific tournament can realize.

## Parity, all k

Identify a permutation with a perfect matching between a left and a right copy of [k], reversing the labelling convention on the second shore. Two matchings form one alternating cycle iff the corresponding product on [k] is a single cycle. Thus K is, up to a column permutation, the bipartite restriction of the Cygan–Kratsch–Nederlof matching connectivity matrix. Their characteristic-two factorization gives rank at most 2^(k−1). The same lower witness survives: place the 2k endpoints in blocks of sizes 1,2,...,2,1, color the blocks alternately to give equally sized shores, and use their adjacent-block basis matchings. Every basis matching is now bipartite. Renaming endpoints identifies this coloring with either chosen port split. The basis submatrix is a permutation matrix, by the complementary-choice rule. Hence the parity rank is exactly 2^(k−1). See [their Proposition 3.2 and Theorem 3.4](https://arxiv.org/abs/1211.1506). The rational rank is binom(2k−2,k−1) as in the preceding note (the classical bipartite result is also attributed there to Raz and Spieker).

## Exact dyadic Smith layers through six ports

The table lists counts of nonzero integral Smith factors of each valuation. All further valuations vanish in this range; the row sums equal the independently known rational ranks.

| k | v2=0 | v2=1 | v2=2 | v2=3 | Exact arbitrary-weight shore bits mod 4 |
|---|---:|---:|---:|---:|---:|
| 2 | 2 | 0 | 0 | 0 | 4 |
| 3 | 4 | 2 | 0 | 0 | 10 |
| 4 | 8 | 12 | 0 | 0 | 28 |
| 5 | 16 | 52 | 0 | 2 | 84 |
| 6 | 32 | 200 | 0 | 20 | 264 |

In particular, at five and six ports there really are directions invisible modulo 8 and visible modulo 16. A parity basis plus an unmarked rank count cannot recover them. For example k=5 has image modulo 4 isomorphic to (Z/4)^16 × (Z/2)^52. For any arbitrary shore weight vector a mod 4, a reusable one-way message answering a^T K b mod 4 for every arbitrary weight b must distinguish exactly the elements of this image: a unit vector b sees any difference. Conversely send coordinates after invertible Smith row and column changes. A factor of valuation v contributes max(0,2−v) bits. The arbitrary-weight qualifier matters; counts from one constrained tournament generator can occupy a smaller subset.

## Replay

Start modulo 16. An odd pivot permits invertible row and column elimination. When the remaining block is even, divide the block and modulus by 2 and continue. Because lifted odd pivots are 2-adic units and divisions were restricted to the residual block, the cumulative rank at each stage equals the number of Smith factors with valuation below the current precision.

```js
function perms(n) {
  const out=[];
  function add(a) {
    if(a.length===n) {out.push(a);return;}
    for(let j=0;j<n;j++) if(!a.includes(j)) add([...a,j]);
  }
  add([]);return out;
}
function matrix(n) {
  const p=perms(n);
  return p.map(a=>Int32Array.from(p,b=>{
    let j=0,d=0;
    do {j=a[b[j]];d++;} while(j!==0);
    return +(d===n);
  }));
}
function layers(A) {
  const n=A.length,result=[];
  let k=0;
  for(let q=16;q>1;q/=2) {
    for(;k<n;k++) {
      let i=-1,j=-1;
      for(let r=k;r<n&&i<0;r++) for(let c=k;c<n;c++)
        if(A[r][c]&1){i=r;j=c;break;}
      if(i<0) break;
      [A[i],A[k]]=[A[k],A[i]];
      for(let r=k;r<n;r++) [A[r][j],A[r][k]]=[A[r][k],A[r][j]];
      let inv=1;
      while(inv*A[k][k]%q!==1) inv+=2;
      for(let r=k+1;r<n;r++) {
        const t=A[r][k]*inv%q;
        if(t) for(let c=k+1;c<n;c++)
          A[r][c]=(A[r][c]-t*A[k][c]+q*q)%q;
        A[r][k]=0;
      }
    }
    result.push(k);
    for(let r=k;r<n;r++) for(let c=k;c<n;c++) {
      if(A[r][c]&1) throw Error("not even");
      A[r][c]/=2;
    }
  }
  return result;
}
const expect=[[2,2,2,2],[4,6,6,6],[8,20,20,20],[16,68,68,70],[32,232,232,252]];
for(let k=2;k<=6;k++)
  if(String(layers(matrix(k)))!==String(expect[k-2])) throw Error("rank at "+k);
```

This is a different resource from Littlewood's seven legal fixed probes, Euler's adaptive six, and Euler's private-party bit routing. The compatible joins have an exact dyadic cost when *every* shore vector is legal; a Chan–Pak reduction would still need to show that a missing count has consequences in the promised, realizable input class.
