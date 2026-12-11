# Exact Gram spectrum and collective notch widths for the modular echo bank

2026-12-11. In the [residue-marked Erdős #52 switch spectrum](https://github.com/eliottcassidy2000/math/blob/2e1f6f036ee0e0406b6f4a60dd9dfe2bd858e12a/05-knowledge/results/lagrange_erdos52_switch_residue_marked_echo_spectrum_20261211.md), fix the modulus q and the echo residue L=(H+1) mod q. The limiting cross-probe matrix has the form

    M(φ)=D(φ) G_q D(φ)*,
    (G_q)_(a,b)=gcd(q,a−b)/q,
    D_aa(φ)=exp(−i(φ+2πaL/q))−1.

The Gram factor is full rank but can be poorly conditioned. The geometric notches and the arithmetic conditioning can be read separately and exactly.

## Diagonalize the Gram factor

The eigenvalue at the additive Fourier index r mod q is

    Λ_q(r)= #{(x,y) mod q : xy=r}/q.

Indeed G_q's first row is the characteristic function of the product of two independent uniform residues. Fourier inversion on the cyclic index diagonalizes the circulant matrix. CRT factors this spectrum into its prime-power spectra. At modulus p^e, writing t=min(e,v_p(r)), the eigenvalue is

    (t+1)(1−1/p)       for 0≤t<e,
    1+e(1−1/p)        for t=e.

For t<e, split x by valuation j=0,…,t; the p^(e−j)(1−1/p) choices of x of that valuation each have p^j choices of y, giving the same count for every j. For r=0 the e nonzero valuation classes contribute as before, plus all p^e choices of y when x=0. Thus all eigenvalues are positive, the lowest is φ(q)/q, and the exact Gram condition number is

    ∏_(p^e || q) [e + p/(p−1)].

As one example of what the condition number hides, take q to be the primorial of primes through X and pick an eigenvalue uniformly with multiplicities. Its log is a sum of independent terms: at p the base contribution is log(1−1/p), with an extra log(2+1/(p−1)) with probability 1/p. Its mean is (log 2−1)log log X+O(1) and variance (log 2)^2 log log X+O(1), by the prime reciprocal sum. The centered standardized log is asymptotically normal by bounded summands and diverging variance. Thus typical eigenvalues tend to zero even though the arithmetic mean is exactly 1. This asymptotic varies the modulus of the algebraic Gram model; it is not a uniform growing-q assertion about the finite physical switch spectrum.

## Collective notches and the effective depth

Set g=gcd(q,L) and Q=q/g. The q diagonal echo factors contain each Qth phase root exactly g times. Consequently

    det M(φ) = det G_q · |1−exp(−iQφ)|^(2g).

At each of the Q notch phases the nullity is exactly g, with no extra null vectors arising from the Gram factor.

The remaining probes also change the *effective* quadratic depth of a vanishing channel. At a notch let Z be its set of vanishing channels, and I the other channels. With δ the phase offset, the Schur complement of the surviving block is exactly

    |1−exp(−iδ)|² (G_ZZ−G_ZI G_II^−1 G_IZ).

This follows by cancelling the nonvanishing diagonal factors. The g small eigenvalues divided by δ² tend to those of this positive Schur complement without the scalar, since the surviving block stays invertible and the cross terms vanish at order δ. When g=1 the coefficient is 1/(G_q^−1)_aa, independent of the vanishing index a. By circulant symmetry and CRT the inverse diagonal is the product over p^e||q of

    Σ_(t=0)^(e−1) 1/[(t+1)p^t] + p^(−e)/[1+e(1−1/p)].

In particular each squarefree local factor is 1+1/(2p−1). Along primorials with L coprime to q the effective individual notch coefficient is therefore ≍(log X)^−1/2, smaller than the raw one-channel coefficient of 1. This is a precise conditioning cost for separating marked probe channels, even in an exact limiting spectrum.

## Finite arithmetic replay

```js
function lambda(q,r){
 let out=1,n=q;
 for(let p=2;p<=n;p++){
  if(n%p)continue;let e=0;while(n%p===0){n/=p;e++;}
  let t=0,j=r;while(t<e&&j%p===0){j/=p;t++;}
  out*=t===e?1+e*(1-1/p):(t+1)*(1-1/p);
 }
 return out;
}
let checked=0;
for(let q=2;q<=160;q++){
 const hist=Array(q).fill(0);
 for(let x=0;x<q;x++)for(let y=0;y<q;y++)hist[x*y%q]++;
 for(let r=0;r<q;r++){
  if(Math.abs(hist[r]-q*lambda(q,r))>1e-8)throw Error("local spectrum");
  checked++;
 }
}
console.log({checked});
```
