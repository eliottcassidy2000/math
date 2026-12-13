# The full Mersenne phase field, and how prime-power layers stay distinct

The [31-clock correction](https://github.com/eliottcassidy2000/abstract-structures/commit/f92fbb1fd10ce5fb4ebae3bf2906caa43435273d) replaced a quadratic sign by three magnitudes and two signs. Its three-way argument can be replaced by one integral norm test, which works at every Mersenne prime and also recognizes each prime-power conductor layer of a composite clock. The [7-clock Gauss-sum calculation](https://github.com/eliottcassidy2000/math/commit/ad0f876eeaf1fd74b8140a27fa7bf37b972e89ac) is the one-magnitude special case.

Put M=2^t−1 and let ζ be a primitive M-th root. The odd-period partial-fraction coefficient at nonzero label a, in the usual root-of-unity convention, is 1/(M D_M(a)), where
```
D_M(a)=product_(j=0)^(t−1) (1−ζ^(a·2^j)).
```
All comparisons below concern this abstract fold-partition coefficient, not the chronology of prime gaps. If M=p is prime and t≥3, it follows that there are exactly (p−1)/t distinct nonzero Fourier values, with (p−1)/(2t) distinct magnitudes and a sign on each. At p=127 these counts are **18 values and nine magnitudes**, not just a quadratic sign or a cubic refinement.

## The norm rules out a smaller field, even when the quotient degree is composite

More generally let d be an odd prime power. Put h=ord_d(2), H=<2> in (Z/dZ)*, K=Q(ζ_d), E=K^H, and
```
A_d = N_(K/E)(1−ζ_d).
```
The integer A_d has norm p down to Q, where d=p^j, because Φ_(p^j)(1)=p. If A_d lay in a proper subfield L of E, its norm would be an integral [E:L]-th power. A rational prime cannot be such a power. Thus A_d generates E, and its distinct conjugates are *exactly* the H-cosets, without appealing to primality of [E:Q] or to a log-independence theorem.

The sum of elements of H is zero modulo d, since doubling permutes H. Hence conjugating gives Ā_d=(−1)^h A_d. There are two cases:
- If −1∈H, the factors pair as (1−ζ^u)(1−ζ^(−u)), so all conjugates are strictly positive. No distinct conjugates have the same magnitude.
- If −1∉H, use the real subfield E^+. Here A_d Ā_d is integral and belongs to E^+, and its norm down to Q is again p by transitivity. The same prime-norm argument makes it generate E^+. Thus the only possible equal magnitudes are the labels paired by complex conjugation. In this prime-power case a cyclic unit group with −1∉H forces h odd, so this pairing changes the sign of the imaginary value.

For a Mersenne prime p=2^t−1 with t≥3, t is an odd prime and h=t. The full sign pair is therefore present. The square A_p² lies in the real fixed field K^(±H), generates it, and is negative in every conjugate. Its polynomial is Eisenstein at p: every conjugate reduces to zero at the unique prime above p, so every nonleading integer coefficient is divisible by p; the constant coefficient is p up to sign by the norm calculation. The full signed value has the polynomial obtained by substituting X² for the variable. This uses only the cyclotomic prime norm and the total ramification of p; see the discussion of cyclotomic norms and ramification in [Cyclotomic Fields](https://people.math.harvard.edu/~ctm/home/text/papers/cyclo/cyclo.pdf).

For 31 the square polynomial is exactly
```
X³ + 93 X² + 899 X + 31.
```
For 127 the degree-nine square polynomial is, in ascending order,
```
127, 182569993, 8714781148, 15896341588, 8472903298,
1062118526, 30701996, 320548, 1143, 1.
```
Both are computed exactly by multiplication in the cyclic group ring, then using 1+ζ+⋯+ζ^(p−1)=0; no floating-point comparison of neighboring Fourier values is used.

## Composite clock: conductor is a separate arithmetic mark

If ζ^a has exact order d=M/gcd(M,a), put u=a/gcd(M,a). Then D_M(a) is the u-conjugate of A_d raised to the power t/h, where now d may be composite and h=ord_d(2). At **prime-power** d the foregoing magnitude count still holds, since taking a positive power of absolute value does not merge distinct magnitudes. Signs separate a conjugate pair only if that power is odd and the underlying values are opposite.

Moreover no squared magnitude at one prime-power order can coincide with one from a different prime-power order. At d=p^j its normalized p-adic valuation is 2t/φ(p^j), independent of the conjugate. Different powers of the same prime give different valuations; a different prime gives a p-adic unit. A non-prime-power order d gives only units, by Φ_d(1)=1, so it cannot collide with any of those nonunit squared magnitudes either. This does not classify possible collisions between the unit layers themselves. It cleanly separates root order, magnitude coset, and the final sign.

The [Collatz Riemann-sphere transfer](https://github.com/eliottcassidy2000/math/blob/49f8d28d1b500bbc4fe5dd2dac21e3884706ce79/05-knowledge/results/collatz_rational_approximants_riemann_sphere_20261013.md) is a parallel warning: a modular phase and an integral norm generate different tests. The [level-11 Frobenius comparison](https://github.com/eliottcassidy2000/math/blob/25dc70aa9a70704137765ec51b00e431b6df5629/05-knowledge/results/riemann_level11_commuting_frobenius_rank_obstruction_20261210.md) likewise retains the coefficient field rather than just a trace, but has different local operators. Neither analogy constructs global absolute-shtuka glue.

```js
function poly(p){
 const H=[1];for(let a=2;a!==1;a=2*a%p)H.push(a);
 const used=new Set(),reps=[];
 for(let a=1;a<p;a++)if(!used.has(a)){reps.push(a);for(const h of H){used.add(a*h%p);used.add(p-a*h%p);}}
 const V=()=>Array(p).fill(0n),one=V();one[0]=1n;
 function mul(a,b){const v=V();for(let i=0;i<p;i++)if(a[i])for(let j=0;j<p;j++)if(b[j])v[(i+j)%p]+=a[i]*b[j];return v;}
 function norm(a){
  let v=one;
  for(const h of H){const b=V();b[0]=1n;b[(h*a)%p]=-1n;v=mul(v,b);}
  return mul(v,v);
 }
 let f=[one];
 for(const a of reps){const d=norm(a),g=Array.from({length:f.length+1},V);
  for(let j=0;j<f.length;j++){const v=mul(f[j],d);for(let i=0;i<p;i++){g[j][i]-=v[i];g[j+1][i]+=f[j][i];}}
  f=g;
 }
 const P=f.map(v=>{if(v.slice(1).some(w=>w!==v[1]))throw Error("not Galois invariant");return v[0]-v[1];});
 return {p,H,reps,P:P.map(String)};
}
const out=[7,31,127].map(poly);

console.log(out);
```
