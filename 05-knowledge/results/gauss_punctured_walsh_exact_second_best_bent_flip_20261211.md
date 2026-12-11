# The exact second-best punctured Walsh sum is one flip from bent

December 11, 2026. Continue [Riemann's exact even-dimensional relay optimum](riemann_even_dimensional_linear_cut_relay_bent_exact_fractional_cost_20261211.md). Let \(d\ge2\) be even, \(N=2^d\), \(s=\sqrt N\), and let
\[
 M(f)=\sum_{a\ne0}|W_f(a)|,\qquad W_f(a)=\sum_{x\in\mathbb F_2^d}f(x)(-1)^{a\cdot x}.
\]
Bent functions give \(M_{\max}=(N-1)s\). The best **nonbent** value is exactly
\[
 M_{\max}-(2s-2).
\]
For \(d\ge4\), its maximizers are precisely the functions obtained by flipping one bit of a bent function at a point whose value agrees with the sign of its DC coefficient. Each second-best function has a unique such bent neighbor, so their number is the bent count times \((N+s)/2\). In the relay board, a nonbent row split necessarily loses at least \(s-1\) independent-set sites relative to a bent split, even with optimal column majorities. This is not a gap assertion for arbitrary independent sets, since deleting a site from a bent optimum costs just one.

## The dyadic forcing lemma

For an odd-integer vector \(u(x)\), suppose its Walsh values \(V(a)\) are all divisible by \(2^j\), \(1\le j<d\). Then \(V(a)/2^j\bmod2\) is a Boolean polynomial of degree at most \(j-1\). Indeed write \(u=1-2I\) with \(I\) integer-valued. Modulo \(2^{j+1}\) the transform of the constant vector vanishes, and the expansion of \(-2\sum_x I(x)\prod_i(1-2a_i x_i)\) has no terms of degree \(j\) or higher. The surviving integer multilinear coefficients are divisible by \(2^j\), as follows by taking Boolean finite differences of the evaluated polynomial. This proves the degree assertion after division.

A nonzero polynomial of degree \(\le j-1\) has support at least \(N/2^{j-1}\): take the difference in an active coordinate and induct on degree, with the constant case immediate. If \(j<\log_2 s\), each such support value is an odd multiple of \(2^j\) and differs in magnitude from \(s\) by at least \(2^j\). Consequently failure to gain the next divisibility digit costs at least
\[
 \sum_a (|V(a)|-s)^2\ \ge\ 2^{j+1}N.
\]
This is a Reed–Muller weight test, applied to a divided digit rather than the full Walsh vector.

## Near-optimal functions of even sign parity

Assume \(d\ge6\) below; \(d=2,4\) are checked exhaustively in the short replay. Let \(D=(N-1)s-M(f)\). Parseval gives the complete magnitude deviation energy
\[
 E=\sum_a(|W_f(a)|-s)^2=2N+2sD-2s|W_f(0)|.
\]
Take \(D\le2s-2\); then \(E<6N\). If \(f\) has an even number of negatives, \(W_f\) is divisible by four everywhere. The forcing lemma starting at \(j=2\) makes it divisible by \(s\) everywhere. Then \(D\) is a multiple of \(s\), so a nonbent \(f\) could only have \(D=s\). Put \(z_a=|W_f(a)|/s\). Since \(\sum_{a\ne0}z_a=N-2\), Parseval gives \(\sum_{a\ne0}(z_a^2-z_a)+z_0^2=2\). The first sum is even, so \(z_0=0\); there is exactly one doubled magnitude, three zeros in all, and every other magnitude is \(s\).

Round \(W_f/s\) pointwise to signs \(g\): use its sign at nonzero positions and fill the zeros so \(g\) has even sign parity. The vector \(g-W_f/s\) has four nonzero entries of absolute value one. Its transform is bounded by four in absolute value and has squared norm \(4N\). Since \(W_g=s f+W_{g-W_f/s}\), the magnitude deviation of \(W_g\) has squared sum at most \(4N\). The forcing lemma, again starting at four-divisibility, shows \(W_g\) divisible by \(s\). So \(W_{g-W_f/s}\) is divisible by \(s>4\) but bounded by four, impossible. Thus no nonbent even-parity function attains the proposed narrow range.

## Odd sign parity: recover the flipped point

For an odd number of negatives, \(W_f\equiv2\bmod4\) everywhere, and \((W_f-2)/4\bmod2\) is affine. The latter follows from the same product expansion of the negative-bit indicator modulo eight: degree two and higher vanish after multiplying by \(-2\). Thus \(W_f\bmod8\) equals \(2h(a)\) for an affine sign character \(h(a)=\tau(-1)^{a\cdot x_0}\) with \(\tau=\pm1\). Subtract \(2h\), obtaining \(W'\), the transform of the odd vector \(f'=f-2\tau\mathbf1_{x_0}\). It is divisible by eight.

All \(W_f\) values are nonzero; put \(g_a=\operatorname{sgn}W_f(a)\). Let \(d'_a=W'(a)-s g_a\), a multiple of eight. For such a multiple \((d'_a+2h(a))^2\ge4+(d'_a)^2/2\). Since \(|W_f(0)|\ge2\), the energy bound strengthens to \(E\le6N-8s\). Hence the magnitude deviation energy of \(W'\) is at most \(2(E-4N)<4N\). Starting from divisibility by eight, the forcing lemma makes \(W'\) divisible by \(s\).

Write \(d'_a=s v_a\) with \(v_a\) integer. Then \((s v_a+2h(a))^2\ge4+(s^2-4s)v_a^2\). It follows that \(\sum v_a^2\le(2N-8s)/(s^2-4s)=2\). Thus \(W'\) has at most two anomalous magnitudes, each zero or \(2s\). If \(f'\) were not Boolean, it would have one coefficient \(\pm3\); Parseval would require its spectral squared norm to exceed \(N^2\) by \(8N\), while two double magnitudes add at most \(6N\). So \(f'\) is Boolean. Now its squared norm is exactly \(N^2\), and no nonempty set of at most two changes of \(-N,+3N\) can sum to zero. Therefore \(f'\) is bent.

Flipping one bit from a bent function lowers the full Walsh sum by \(2s\): no magnitude crosses zero, and the Walsh transform of the old coefficient signs is \(s f'\). Its absolute DC drops by two exactly when the flipped bit agrees with its sign, giving punctured deficit \(2s-2\) (otherwise \(2s+2\)). This proves the extremal law. Distinct bent functions for \(s\ge4\) cannot differ on only one or two sites, since then every Walsh difference has size at most four whereas any nonzero difference of bent spectra has size \(2s\). Thus the extremal bent neighbor is unique. The low-dimensional census uses this uniqueness for \(d=4\) and counts its \(896\cdot10=8960\) second-best splits.

## Replay

```js
const parity=x=>{let r=0;for(;x;x&=x-1)r^=1;return r;};
function obs(f){
 const W=f.slice();
 for(let h=1;h<W.length;h*=2)for(let i=0;i<W.length;i+=2*h)for(let j=i;j<i+h;j++){
   const a=W[j],b=W[j+h];W[j]=a+b;W[j+h]=a-b;
 }
 return [W.slice(1).reduce((u,v)=>u+Math.abs(v),0),W[0]];
}
for(const d of [2,4,6,8,10]){
 const n=2**d,s=2**(d/2),top=(n-1)*s,next=top-2*s+2;
 const f=Array.from({length:n},(_,x)=>1-2*parity((x&(s-1))&(x>>(d/2))));
 let flips=0;
 for(let i=0;i<n;i++)if(f[i]>0){
  f[i]*=-1;if(obs(f)[0]!==next)throw [d,i];f[i]*=-1;flips++;
 }
 if(d<=4){
  let cnt=0,second=0;
  for(let b=0;b<2**n;b++){
   const M=obs(Array.from({length:n},(_,i)=>1-2*(b>>i&1)))[0];
   if(M>top||(M!==top&&M>next))throw [d,b,M];
   if(M===top)cnt++;if(M===next)second++;
  }
  console.log({d,cnt,second,flips});
 }else console.log({d,next,flips});
}
```
