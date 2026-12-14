# No late loss of affine rank in Gilbreath's dyadic wall phases

The [exact invertible block read](https://github.com/eliottcassidy2000/abstract-structures/blob/65addaf9178d841844e6ca420cd067636d037bd8/cards/marked-ray-escape/gilbreath-shift-mismatch-exact-binary-block.md) transfers individual wall blocks to prime bits. Here is a different kind of persistence: an affine equation among a fixed dyadic bank of wall phases cannot become true merely by moving far down the wall. This is unconditional and does not identify an odd height as 1.

Let \(p_i\) run through the odd primes from \(p_0=3\), \(c_i=(p_i-1)/2\bmod2\), and \(w_t\) be the parity of the height at depth \(t\) in the left column of the half-gap triangle. Write \(\mathcal P\) for the binary Pascal transform, \(y=\mathcal P c\); then \(y_{t+1}=w_t\). For dyadic \(B=2^b\), group consecutive \(y\)-bits as
\[
V_k=(y_{Bk},\ldots,y_{Bk+B-1})\in\mathbf F_2^B.
\]
(The artificial entry \(y_0=c_0\) occurs only in \(V_0\).) For every \(K\), the affine hull of \(\{V_k:k\ge K\}\) equals the affine hull of \(\{V_k:k\ge0\}\). In particular, one verified nonconstant XOR of phases takes both values infinitely often, and a fixed progression of black wall bits cannot have a nonzero but finite support. The residue class \(t\equiv-1\bmod B\) has infinitely many black and infinitely many white bits *without* any finite rank check.

A finite replay finds **full affine hull for every dyadic \(B\le1024\)**, using only blocks with \(k\ge1\). Thus for each such \(B\) every nonzero XOR of its \(B\) wall phases takes both values infinitely often. At \(B=1024\) all \(1025\) of the first nonartificial phase blocks are already affinely independent. This does not assert constant gaps, positive density, or that every \(1024\)-bit pattern occurs. It is stronger than checking one fixed periodic template, but different from a local recurrence complexity bound on moving bands.

## Decimation, inverse, then a prime marker

Lucas's theorem factors \(\binom{Bk+r}{Bj+t}\) modulo 2 as \(\binom{k}{j}\binom{r}{t}\) for \(0\le r,t<B\). For any linear functional \(\lambda\) on \(V_k\), let
\[
\mu_t=\sum_{r=0}^{B-1}\lambda_r\binom rt\bmod2,\qquad
a_j=\bigoplus_{\mu_t=1}c_{Bj+t}.
\]
Then \(z_k=\lambda(V_k)=(\mathcal P a)_k\). Here \(\lambda\mapsto\mu\) is the invertible finite Pascal matrix. The original identity \(y_{t+1}=w_t\) is just summation of the adjacent XORs \(b_i=c_i\oplus c_{i+1}\), using the Pascal relation.

Suppose \(z_k=\beta\) for all \(k\ge K\). Then \(z+\beta\mathbf 1\) has finite support. Over \(\mathbf F_2\), \(\mathcal P\) is an involution and \(\mathcal P\mathbf 1=\delta_0\). Hence
\[
 a+\beta\delta_0=\mathcal P(z+\beta\mathbf 1)
\]
is periodic on the entire ray with a dyadic period: it is a finite sum of terms \(\binom{k}{j}\bmod2\), each periodic with the first dyadic period greater than \(j\).

By [Maynard's consecutive-prime strings, Theorem 3.3](https://arxiv.org/pdf/1405.2593#page=3), the prime sign tape has arbitrarily far monochromatic blocks of arbitrary fixed length in each color. Each sufficiently long block contains arbitrarily many successive *aligned* \(B\)-blocks, losing at most \(B-1\) sites at each end. If the size of the mask \(\mu\) is odd, these give arbitrarily long runs of each bit in \(a\), impossible for \(a+\beta\delta_0\) periodic. If its size is even, either monochromatic prime color gives arbitrarily long zero runs in \(a\) and hence in \(a+\beta\delta_0\). Periodicity then makes \(a+\beta\delta_0\) identically zero, so \(z_k=\beta\) for **all** \(k\). This proves the affine claim; for the phase \(r=0\), the mask is the singleton \(t=0\) so the odd-mask case applies. Using the spectral mismatch nowhere in this argument is deliberate: the recurrent phase read is carried by the independently proved monochromatic prime blocks.

## Self-contained finite replay (JavaScript)

```js
const M = 1<<21, limit=38000000, composite=new Uint8Array((limit>>1)+1);
for(let p=3;p*p<=limit;p+=2) if(!composite[p>>1])
  for(let j=p*p;j<=limit;j+=2*p) composite[j>>1]=1;
let c=new Uint8Array(M), n=0, last=0;
for(let p=3;p<=limit&&n<M;p+=2) if(!composite[p>>1]){
  c[n++]=(p>>1)&1; last=p;
}
if(n!==M || last!==34136059) throw Error("prime prefix");
for(let b=1;b<M;b*=2) for(let i=0;i<M;i+=2*b)
  for(let j=i+b;j<i+2*b;j++) c[j]^=c[j-b];
const want=[2,4,5,9,17,34,65,133,258,516,1025];
for(let B=1,t=0;B<=1024;B*=2,t++){
  let piv=Array(B+1), rank=0, k=1;
  for(;k<=want[t];k++){
    let x=1n; // affine constant coordinate, followed by B phase bits
    for(let j=B-1;j>=0;j--) x=(x<<1n)|BigInt(c[B*k+j]);
    while(x){
      let p=x.toString(2).length-1;
      if(piv[p]===undefined){piv[p]=x;rank++;break;}
      x^=piv[p];
    }
    if(rank===B+1)break;
  }
  if(rank!==B+1 || k!==want[t])throw Error("rank "+B);
  console.log(B,rank,k);
}
```

## Archive transfers

- [Rule 30 cusp and comparison probes](../05-knowledge/results/rule30_cusp_axes_fifteen_comparison_dictionary_20261209.md): characterize all affine probes instead of choosing a favorite one and assuming the others are redundant.
- [The Golay 89 Moore line orbit](../05-knowledge/results/shannon_golay89_cap_and_decorated_moore11_line_orbit_20261212.md): fixed phase labels and a global recurrence count convey different information.
- [Nine tilings and knight-probe span](../05-knowledge/results/nine_tilings_knight_62_clifford_20261204/README.md): port probes become comparable when sharing a rank certificate. Here the finite certificate is made permanent by the exact Pascal inversion and prime markers, not by assuming the same block repeats.
