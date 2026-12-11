# Erdős #25: Effective denominators for rational frames in residue fibers

**PROVED, restricted density theorem.** A rational chart in a physical residue fiber does not necessarily pay for the denominator times the entire fiber modulus. Divide out the common factor of its affine numerator and step *before* applying the [harmonic dilation discount](riemann_erdos25_rational_frames_harmonic_dilation_discount_20261211.md). The remaining effective denominator is the price. This allows prescribed local digits even at primes dividing the rational denominator, with no condition that every original modulus be coprime to it. It is not a solution of unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## Model and result

Fix a frame with \(0\le u<v\) and \(\gcd(u,v)=1\), and a physical fiber \(n\equiv r\bmod Q\), \(0\le r<Q\). Set
\[
 g=\gcd(vr-u,vQ),\qquad A=vQ/g,\qquad b=(vr-u)/g.
\]
Thus \(\gcd(A,b)=1\), including \(A=1,b=0\). In the parameter \(n=Qt+r\), write \(z=(vn-u)/g=At+b\). Choose arbitrary positive moduli \(d\) coprime to \(A\). A rule of the frame is the intersection of \(n\equiv r\bmod Q\) with \(d\mid z\), hence is one class of modulus \(m=Qd\) in physical integers. Each rule is activated at a finite threshold at least \(m\). The model can be used with distinct physical moduli across frames.

Let \(V_i\) be the unactivated Haar union in frame \(i\). For a finite or countable collection of such frames a sufficient condition for the activated union to have logarithmic density \(\mu(\bigcup_i V_i)\) is
\[
 \sum_i \frac{A_i}{H_{A_i}}\mu(V_i)<\infty,\qquad
 H_j=\sum_{k=1}^j1/k .
 \tag{1}
\]
The conclusion also holds after intersecting with any fixed residue cylinder, with ambient harmonic normalization.

When \(Q\) uses only primes dividing \(v\), \(g=1\), and the theorem permits arbitrary physical prescribed residues at the ramified primes. More generally, the common factor \(g\) of the restricted affine value is not charged. For example, appending a fiber factor coprime to \(v\) on which \(vr\equiv u\) may leave \(A\) unchanged.

## Finite-horizon bound

For one frame, let \(M=\bigcup_d d\widehat{\mathbb Z}\) denote the centered multiple event for its \(d\)'s. Since \(A\) is invertible modulo each \(d\), finite period counting, followed by increasing finite lists, gives \(\mu(M)=Q\mu(V_i)\).

Each active hit \(n\le X\) produces a positive integer \(z=(vn-u)/g\) in the unit residue \(b\bmod A\) and in \(M\). Multiply these \(z\)'s by every \(1\le k\le A\). The products \(kz\) are all distinct as ordered pairs \((k,z)\): their residue modulo \(A\) determines \(k\in[1,A]\) because \(b\) is a unit, and then determines \(z\) by division. Every product lies in \(M\) and is at most \(A v X/g\le A^2X\). Therefore, by the [centered harmonic bound](erdos25_fiber_first_hits_harmonic_compression_erdos_20261211.md),
\[
 H_A\sum_{\rm hits}\frac1z\le H_{\lfloor A^2 X\rfloor}\,\mu(M).
\]
Since \(1/n\le v/(gz)\), putting the original weight back and using \(\mu(M)=Q\mu(V_i)\) gives
\[
 \sum_{\substack{n\le X\\\text{frame }i\text{ active at }n}}\frac1n
 \le \frac{A}{H_A}H_{\lfloor A^2X\rfloor}\mu(V_i).
 \tag{2}
\]
If one kept \(vn-u\) unnormalized, its residue modulo \(vQ\) would in general be nonunit; the injection with \(vQ\) multipliers would then be false. The reduction to \(z\) is essential.

## From the bound to density

A single frame has logarithmic density \(\mu(V_i)\), also locally on any fixed cylinder. The centered multiple set \(M\) has logarithmic density equal to its Haar measure, by the centered harmonic upper bound and increasing finite periodic lower bounds. It has the same limiting measure on any one fixed residue class in ambient normalization: all classes have the finite-list lower bound, and subtracting the lower bounds on the other classes from the total identifies the matching upper bound. The affine change of variables \(z=(vn-u)/g\) on \(n=Qt+r\) restricts \(z\) to one residue modulo \(A\) and, with an extra fixed cylinder, to one further fixed progression or an empty set. It changes harmonic weights by the factor \(v/g\) with an absolutely summable error for that fixed frame. Checking finite periods shows the pushed measure is exactly \(\mu(V_i)\) (or its local restriction) after that factor. Finite activation thresholds do not change the lower bound from any finite list; the unactivated version supplies the upper bound. Finite unions of frames then follow by approximating each from below with finite periodic lists and summing their residual harmonic errors.

In the tail of (1), each individual bill is below 1. A frame from that tail that contributes by \(X\) has some active row of modulus \(m\le X\), hence \(\mu(V_i)\ge1/X\). Therefore \(A/H_A<X\), forcing \(A<X^2\) for \(X\ge4\) as in the [unramified discount](riemann_erdos25_rational_frames_harmonic_dilation_discount_20261211.md). Now \(H_{\lfloor A^2X\rfloor}\le 1+5\log X\). Summing (2) bounds the omitted upper harmonic density by a constant times the omitted bill, which tends to zero. The omitted Haar mass also tends to zero since \(A/H_A\ge1\). This argument works with or without a fixed extra cylinder.

## A strict saving in the projected denominator bill

For \(i\ge1\), take \(v_i=2^i,\ u_i=1,\ R_i=2^i i+1,\ Q_i=2^iR_i\). Choose \(r_i\in[0,R_i)\) with \(2^i r_i\equiv1\bmod R_i\), possible because \(R_i\) is odd. Then \(g_i=R_i\) and \(A_i=2^{2i}\). In each projected frame take all odd primes as the \(d\)'s. The physical moduli are distinct within each frame and across frames by their \(2\)-adic exponent \(i\). The centered union of multiples of these primes has Haar measure 1 (independence for finite lists and divergence of the reciprocal-prime series), so \(\mu(V_i)=1/Q_i\). The bill in (1) converges, of order \(\sum i^{-2}\). The bill obtained by charging \(v_i Q_i/H_{v_i Q_i}\) instead of \(A_i/H_{A_i}\) diverges. The example separates these denominator budgets, not all other sufficient criteria for #25.

## Exact finite check

The following checks the physical-to-reduced coordinate, distinct images, preservation of the centered divisibility, and the horizon bound. It checks 4,788 frames, including 1,419 with nontrivial cancellation, and 1,192,502 dilation images:

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
let frames=0,hits=0,images=0,discount=0;
for(let v=1;v<=9;v++)for(let u=0;u<v;u++)if(gcd(v,u)===1)
for(let Q=1;Q<=18;Q++)for(let r=0;r<Q;r++){
 const g=gcd(v*r-u,v*Q),A=v*Q/g, b=(v*r-u)/g;
 if(g>1)discount++;
 const mods=[1,2,3,5,7].filter(d=>gcd(d,A)===1&&(d>1||(Q+r)%3===0));
 const seen=new Set();
 for(let n=r||Q;n<=100;n+=Q){
  const z=(v*n-u)/g;
  if(!Number.isInteger(z)||z<1||gcd(A,z)!==1||((z-b)%A)!==0)throw Error("fiber");
  const d=mods.find(d=>n>=Q*d&&z%d===0);if(d===undefined)continue;
  hits++;
  for(let k=1;k<=A;k++){
   const w=k*z;
   if(seen.has(w)||w%d!==0||w>A*v*100/g||g*z>v*n)throw Error("dilation");
   seen.add(w);images++;
  }
 }
 frames++;
}
console.log({frames,hits,images,discount});
```
