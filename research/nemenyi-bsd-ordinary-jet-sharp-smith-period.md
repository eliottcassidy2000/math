# The ordinary jet block has an exact Smith period after removing its slope

**Proved, ordinary local model.** Let \(q\) be prime, \(R=\mathbb Z_q\), \(t\ge1\), and \(a\ge1\). On the free packet \(L=R[g]/(g^t)\), let \(M_k\) be multiplication by \((q^a+g)^k\), or its transpose on the dual. Write \(e_i(k)\) for its ordered Smith exponents. Define
$
H=\max_{1\le j<t}\{aj+v_q(j)\},\qquad P=q^H
$
with empty maximum zero. The sequence of centered Smith spectra (e_i(k)-ak), for (k\ge0), has **least period (P)**. More strongly, the set of (k) where the entire centered spectrum is zero is exactly (P\mathbb Z_{\ge0}).

## Proof and the marked lattice

In (\mathbb Q_q[g]/(g^t)), write (B_k=(1+g/q^a)^k). The normalized multiplication matrix is integral iff every coefficient is integral: apply it to 1 for necessity. Its determinant is 1, so integrality is also equivalent to (B_k L=L). This property is equivalent to zero centered spectrum, or even to its smallest exponent being zero (all exponents would then be nonnegative and add to zero).

For positive (k), set (r=v_q(k)). If (q^r<t), take (j=q^r\le k). The low (r) digits of (k-1) are all (q-1), so Lucas's congruence gives \(\binom{k-1}{j-1}\) a unit. The identity (\binom{k}{j}=(k/j)\binom{k-1}{j-1}) then gives a unit coefficient before division by (q^{aj}), which fails. If (q^r\ge t), the same identity and Lucas give (v_q\binom{k}{j}=r-v_q(j)) for every (1\le j<t). Integral coefficients are therefore equivalent to (r\ge H). For (t\ge2), (q^H>t-1), since (H\ge t-1). The zero exponent case (k=0) and the singleton packet (t=1) obey the same return statement directly.

Now (B_P) acts by a unit of the integral ring, and (B_{k+P}=B_k B_P). This preserves the actual image lattice of (B_k) in its fixed target, not just the lengths. On duals it still gives right unimodular equivalence since the multiplication maps commute before and after transposition. In particular (e_i(k+P)=e_i(k)+aP). No smaller full period is possible because the first positive flat spectrum is at (P).

## Transfer inside the model

- At precision (D), the intrinsic number of detected digits is \(\sum_i(D-e_i(k))_+\). Increasing (D) by (aP) and (k) by (P) preserves it exactly. The first vanishing power obeys (K(D+aP)=K(D)+P) for every integer (D\ge1): the constant coefficient forces any candidate at the shifted precision to have (k>P). When (a=1), the saving (D+t-1-K(D)) has *least* period (P), because its maximal value (t-1) occurs exactly at the multiples of (P).
- The same shift of image-length data works after any fixed linear endpoint map on the full packet; it does not imply that the embedding is saturated or the observed period is minimal. For a restricted source it applies if the source is preserved by (B_P) and (B_P^{-1}), e.g. an ideal in the primal ring or the annihilator of an ideal in the dual. Arbitrary marked submodules are not invariant: with (q=2,a=1,t=2), (P=2), (B_P=1+g); the primal constant line moves. Projecting to the coefficient of (g) sees zero from that line at (k=0) and one after normalization at (k=P).
- For a ramified monomial (g=z^b) on (R[z]/z^T), split by (z)-exponent modulo (b) into packet lengths (1+\lfloor(T-1-r)/b\rfloor\) for (0\le r<\min(b,T)). The combined least period is determined by the longest packet (\lceil T/b\rceil), since all the periods are powers of the same prime and the full spectrum is flat exactly when all blocks are flat. Thus fixing the number of coordinate jets and fixing bracket thickness give different period comparisons.

At (q=5,a=1,t=3) the exact period is 25. At (q=2,a=1,t=6) it is 64, with the fourth coefficient demanding six digits of (v_2(k)) while the fifth demands just five. The controlling read need not be the top coefficient. At (q=3,a=3,t=2) the period is 27 and relaxing to multiples of nine adds two residue classes modulo 27 that are not returns. This is the same prime-power indexing as the [27/9/3 runner clock](https://github.com/eliottcassidy2000/math/blob/af5883368905d7d43530cb9224b5b6d4546f53dc/04-computation/lrc_ramification_tower_cbx6.py), with a different state space and no identification of orbit vertices. The operative idea from the [archived clock/cokernel distinction](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc) is that a period of a readout does not generally determine its Smith form. Here the exact multiplier unit gives a reason both return together, and the marked constant line shows where that reason fails.

For \(a=1\) this gives the least period, rather than merely the upper bound for the correction vector in the [reflected precision clock](https://github.com/eliottcassidy2000/math/blob/81cdda611153b8605853d331001f9501e41fe570/research/gauss-bsd-ordinary-four-jet-smith-reflection-clock.md). That reflection is independent: the normalized inverse turns the centered exponents into their negated reverse. The lattice argument identifies the exact period simultaneously for the correction vector and for images in the fixed full target.

## Dependencies and boundary

The ordinary normalization is the one in the [good-prime three-divisor replay](https://github.com/eliottcassidy2000/math/blob/ce4e5296a8165408a14c839f8c5c2974bf5be06a/research/hardy-bsd-ordinary-kernel-stack-good-prime-replay.md). This all-length period complements the [short-jet cutoff](https://github.com/eliottcassidy2000/math/blob/102209c66879d141b477551b68a8a43222052e68/research/gauss-bsd-ordinary-short-jet-exact-intrinsic-cutoff.md), [three-jet Smith calculation](https://github.com/eliottcassidy2000/math/blob/5803af143744ae99b2e47ce8423b4681d5ade3e2/research/weil-bsd-ordinary-three-jet-block-all-precision-smith.md) and [ramified packet comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/ba367cdfaf155b3b85f55986ca11b5d6257b9c52/abstract-concepts/bsd-ordinary-block-ramified-jet-clocks.md). It does not identify the mixed-family maps in Chapter 15, prove invariance of their actual common kernel, certify the reduced endpoint embedding, or draw a BSD rank conclusion.

## Exact replay

The least-exponent and return identities were checked at 9,216 combinations of prime, length, (a) and starting exponent, plus all smaller prime-power candidate periods in that box. JavaScript:

```js
const qs=[2,3,5,7], val=(x,q)=>{if(x===0n)return Infinity;let a=0;while(x%q===0n){x/=q;a++}return a};
const bin=(k,j)=>{if(BigInt(j)>k)return 0n;let c=1n;for(let i=1;i<=j;i++)c=c*(k-BigInt(i-1))/BigInt(i);return c};
let checked=0;
for(const p of qs)for(let t=1;t<=12;t++)for(let a=1;a<=3;a++){
 const q=BigInt(p),js=Array.from({length:t-1},(_,i)=>i+1);
 const H=Math.max(0,...js.map(j=>a*j+val(BigInt(j),q))),P=q**BigInt(H);
 const least=k=>Math.min(0,...js.map(j=>val(bin(k,j),q)-a*j));
 for(let k=0n;k<64n;k++){
  if(least(k+P)!==least(k))throw Error('period');
  if((least(k)===0)!==(k%P===0n))throw Error('return');
  checked++;
 }
 for(let h=0;h<H;h++) if(least(q**BigInt(h))===0)throw Error('proper period');
}
console.log(checked);
```
