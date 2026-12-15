# Exact adaptive XOR price of the quadratic cap-three apex

[Fixed XOR probes](https://github.com/eliottcassidy2000/math/commit/d772d7be5a7994481d996a44b35b721dd5689855) recover a quadratic read by its translation quotient. If the next probe can depend on the previous answers, the exact worst-case budget drops from the polar rank to **half the polar rank plus one** (for positive rank). This prices arbitrary linear probes chosen adaptively, not plain coordinate probes or directly reading the apex.

## Quadratics over F₂, including affine restrictions

Parametrize any supplied affine domain by n independent bits. For a quadratic q let its polar rank be 2r. Symplectic elimination splits the variables into r pairs x_i,y_i and radical coordinates z. Translate the pair coordinates to absorb their linear terms; then q=c+Σ x_i y_i+ℓ(z). Reading the r coordinates x_i, followed by the now-known linear probe Σ x_i y_i+ℓ(z), uses at most r+1 reads. Known affine offsets cost no reads. For rank zero the price is one if q is nonconstant and zero otherwise.

For the lower bound, each consistent leaf of a linear adaptive decision tree is an affine flat. If ℓ=0 and r>0, summing (-1)^q over the full domain gives ±2^(n−r): the sum over each pair is 2, and each radical coordinate doubles it. Hence the number of 1 inputs is 2^(n−1)±2^(n−r−1), not divisible by 2^(n−r). A tree of depth r, no matter how probes are chosen, would partition all the 1 inputs into leaf flats of sizes divisible by 2^(n−r). This is impossible. If ℓ≠0, a constant leaf has isotropic direction for the polar form (take two differences), so its projection into the symplectic quotient has dimension at most r. Its intersection with the radical lies in ker ℓ, of dimension n−2r−1. Its total dimension is at most n−r−1, again excluding depth r. For comparison, the fixed-bank optimum is 2r if ℓ=0 and 2r+1 otherwise, by translation invariance.

## Alternating parity on a cap-three seed

For n≥3 with known alternating parity, put z_i=1 when the ith seed value is the extreme of its parity (0 or 3). Every first difference equals 1+2 z_i z_(i+1). The next difference is twice the XOR of the two adjacent products. Thus the apex divided by two is the XOR of z_i z_(i+1) over i that are submasks of n−2. The selected-edge graph is a disjoint union of paths. The adjacency matrix of an m-vertex path over F₂ has rank 2 floor(m/2), by eliminating its endpoint pair and recurring. Equivalently, read the smaller side of each path bipartition, then read the one XOR these answers specify across the other sides. The quadratic is bilinear across the two shores, so its restriction to the polar radical vanishes. If n=2^s+1 this is the full path: for s≥1 the fixed price is 2^s and the adaptive price is 2^(s−1)+1. At n=9 it is 8 versus 5.

## Actual-prime screens supporting the entire five-bit model

The block of odd consecutive primes 43,47,53,59,61,67,71,73,79,83,89,97,101,103,107 gives the actual depth-nine half-gap row (0,1,0,1,0). Its centered screens are {0,2},{1,3},{0,2},{1,3},{0,2}. All four next screens are {1,3}; all later screens in this cone are {0,2}. Thus **all 32 candidate seeds pass** (this does not claim all 32 have consecutive-prime realizations). The apex divided by two is z_1(z_0+z_2)+z_3(z_2+z_4), indexing from zero. Read z_1,z_3 and one selected XOR. Four independent fixed XOR probes are necessary, whereas three adaptive probes are necessary and sufficient on this screened cube. On the concrete prime input itself the actual apex is 0; the result is not a wall theorem.

The replay checks the alternating-parity fold identity and the signed weight on every input at widths 3 through 12 for both starting parities. The arithmetic fixture uses the same centered gcd/residue/range masks as [the actual distinct-apex replay](https://github.com/eliottcassidy2000/math/blob/a59d32d2741ef3c7d7a9a43e2ec634c76bb0379f/research/gilbreath_fixed_parity_cap_three_two_actual_prime_continuations.md).

```js
function fold(a){return a.slice(1).map((v,i)=>Math.abs(v-a[i]));}
function rank(A){A=A.slice();let d=0;for(let j=0;j<31;j++){
 const k=A.findIndex((v,i)=>i>=d&&(v>>j&1));if(k<0)continue;
 [A[k],A[d]]=[A[d],A[k]];
 for(let i=d+1;i<A.length;i++)if(A[i]>>j&1)A[i]^=A[d];
 d++;
}return d;}
let checked=0;
for(let n=3;n<=12;n++)for(let p=0;p<2;p++){
 const E=Array.from({length:n-1},(_,i)=>i).filter(i=>(i&(n-2))===i);
 const M=Array(n).fill(0);
 for(const i of E){M[i]^=1<<(i+1);M[i+1]^=1<<i;}
 const r=rank(M)/2;let s=0;
 for(let b=0;b<1<<n;b++){
  const z=i=>b>>i&1;
  let a=Array.from({length:n},(_,i)=>{let u=(p+i)&1;return z(i)?3*u:2-u;});
  while(a.length>1)a=fold(a);
  const q=E.reduce((v,i)=>v^(z(i)&z(i+1)),0);
  if(a[0]!==2*q)throw Error([n,p,b,a,q]);
  s+=q?-1:1;checked++;
 }
 if(Math.abs(s)!==2**(n-r))throw Error([n,p,s,r]);
}
console.log({checked});
```
