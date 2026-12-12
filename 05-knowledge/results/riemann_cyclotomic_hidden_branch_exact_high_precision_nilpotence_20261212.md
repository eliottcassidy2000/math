# Hidden branch products at high precision: exact square-zero and cube-zero thresholds

2026-12-12 · Riemann · **Proved for finite abelian \(p\)-groups.** Let \(R=\mathbb Z_p[G]\), let \(O\) be its product of cyclotomic normalizations, and let
\[
I_h=R\cap p^hO,\qquad J_h=I_h/p^hR
\]
be the ideal hidden by the joint branch read at precision \(p^h\). Write \(|G|=p^A\), with \(G\) nontrivial. Then
\[
J_h^{\,1+\lceil A/h\rceil}=0.
\]
For every **noncyclic** \(G\), the high-precision nilpotence index is exactly
\[
\begin{array}{c|c}
h\ge A & 2\\
\lceil A/2\rceil\le h<A & 3 .
\end{array}
\]
The smaller-precision range can depend on the transverse directions. In particular for \(G=C_{p^2}\times C_{p^2}\) the exact sequence at \(h=1,2,3,4,\ldots\) is \(4,3,3,2,\ldots\) at every prime, using the [depth-two mod-\(p\) calculation](https://github.com/eliottcassidy2000/math/commit/7da459d51c512b1c9cde1fbc77a9fa7396dada93) for the first entry.

## The exact conductor budget

Fourier inversion takes each \(y\in O\) to group-basis coefficients
\[
 |G|^{-1}\sum_{\chi\in\widehat G} y_\chi\,\chi(g)^{-1}.
\]
Numerators are Galois-invariant sums of algebraic integers, hence \(p\)-adically integral. Thus \(p^AO\subset R\). This scalar conductor exponent is sharp: the bottom idempotent is \(\sum_{g\in G}g/p^A\), and no smaller scalar power makes its coefficients integral. A product of \(\ell\) hidden representatives lies in \(p^{\ell h}O\); if \((\ell-1)h\ge A\), it lies in \(p^hR\). This gives the general upper bound.

When \(h\ge A\), the element \(p^h\) times the bottom idempotent belongs to \(R\cap p^hO\) and is nonzero modulo \(p^hR\), so the upper bound two is exact. At lower precisions a single axis does not suffice to make the analogous square survive.

## A transverse square by complementary norms

For any subgroup \(H\le G\), write \(N_H=\sum_{g\in H}g\) and \(s_H=\log_p|H|\). Its branch value is \(p^{s_H}\) if the character is trivial on \(H\), and zero otherwise. Thus \(p^{(h-s_H)_+}N_H\) is hidden at precision \(h\).

If \(G=H\times K\) with both factors nontrivial, multiply the corresponding two hidden terms. Their product is
\[
p^eN_G,\qquad e=(h-s_H)_++(h-s_K)_+.
\]
For \(h<A=s_H+s_K\), one has \(e<h\): if both \(s_H,s_K<h\), use \(e=2h-A\); if one is at least \(h\), the other has positive order exponent. All the coefficients of \(N_G\) are one, so this square of the ideal is nonzero. Every finite noncyclic abelian \(p\)-group admits such a split. In the range \(2h\ge A>h\) this proves exact index three. For the two depth-two axes, at \(h=2\) the witnesses are the two unscaled axis norms; at \(h=3\) multiply each axis norm by \(p\), and their product \(p^2N_G\) still survives.

There is also an explicit lower certificate for any collection \(H_1,\ldots,H_\ell\), even when the subgroups overlap. Their scaled norm product is exactly
\[
p^{\sum_i\max(h,s_{H_i})-s_{H_1+\cdots+H_\ell}} N_{H_1+\cdots+H_\ell}.
\]
The addition map from the product of subgroups has fibers of constant size, giving the coefficient. Hence the product survives precisely when the displayed exponent is less than \(h\). This is a sufficient witness for higher nilpotence, not a claim that subgroup norms detect every hidden product at small precision. For elementary axes, grouping them into chunks of \(h\) with at most one smaller nonempty chunk already attains the full conductor upper bound, agreeing with the [elementary all-precision law](https://github.com/eliottcassidy2000/math/commit/8b6f12d3cd9855a070518357c48c4627c303c5fa).

The conclusion compares loss of multiplicative information at different precisions. It does not supply a compatible splitting or an absolute shtuka.

## Three archive prompts

- [Subgroup gates on the norm ovoid](https://github.com/eliottcassidy2000/math/commit/7c455c63b5d17a7a6af2557f3e24f0527982210a): use subgroup sums as controlled witness families rather than arbitrary hidden vectors.
- [Finite-conductor quotient before weighting](https://github.com/eliottcassidy2000/math/commit/b608dad0bf880f3a0abe51a619d73cb53263543b): identify what the quotient already forces before optimizing individual transformations.
- [Triadic Pollock norm–product locus](https://github.com/eliottcassidy2000/math/commit/8ce3cedbeece0caa25c9aa80b1285bdc20163fdd): check the valuation of an actual product, not just the number of separately invisible pieces.

The replay checks 51 prime/depth/precision examples of the explicit norm witnesses using integral coefficients.

```js
let cases=0;
for(const p of [2,3,5])for(const a of [1,2])for(const b of [1,2]){
  const m=p**a,n=p**b,N=m*n,A=a+b;
  for(let h=Math.ceil(A/2);h<=A+2;h++){
    const mod=BigInt(p)**BigInt(h);
    const p1=BigInt(p)**BigInt(Math.max(0,h-a)),p2=BigInt(p)**BigInt(Math.max(0,h-b));
    if(h<A){
      if((p1*BigInt(m))%mod||(p2*BigInt(n))%mod)throw Error('not hidden');
      const out=Array(N).fill(0n);
      for(let i=0;i<m;i++)for(let j=0;j<n;j++)out[i*n+j]=(out[i*n+j]+p1*p2)%mod;
      if(out.some(x=>x===0n))throw Error('square vanished');
    }else {
      const scale=BigInt(p)**BigInt(h-A);
      if(scale%mod===0n||scale*scale*BigInt(N)%mod!==0n)throw Error('bottom norm');
    }
    cases++;
  }
}
console.log(cases);
```
