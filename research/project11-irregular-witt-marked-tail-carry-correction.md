# A marked Witt-tail read recovers the irregular Bernoulli coefficient

[Euclid’s irregular-prime shift alias](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3567e8ab43ef32b97c5f38f917e46306c2877760/notes/project11-irregular-prime-witt-shift-profile-alias.md) left a concrete question: does the formal coefficient modulo p² occur in an actual Witt read? **Yes in the literal erasure fixture, if the read keeps the head digit and compares the two trailing slots jointly.** There is an exact correction using only those named slots. A single-slot erasure at depth four is a different read and does not supply this result.

## The marked tail and its correction

Work over W(F_p)=Z_p and write [a] for the Teichmüller lift of a∈F_p. Use the [weighted source fixture](https://github.com/eliottcassidy2000/math/blob/569ae775eb6df8e46761d7396395b2817dcfc7e8/research/ramanujan_project11_weighted_witt_erasure_quadratic_cone.md):

    X_i=L+a_i b_i,    Z=p(sum X_i+c),    s=c+Σ a_i b_i.

Place the constant c in one input if the relation is written without an explicit constant. Take L divisible by p^(H+1). At precision p^(H+2), Z=p s. Write a=s mod p, u=[a], and t=(s-u)/p mod p^H. Retaining Witt coordinates 0 and 1 of Z but erasing coordinates 2 through H+1 changes Z by p²t. Indeed in W(F_p) the original second digit is a and the truncation through it is p[a]; each remaining Witt digit supplies one term p^j[z_j]. The full relation has value zero. Subtracting the erased evaluation from the true evaluation, with a consistent choice of overall sign, reads t modulo p^H after dividing the known p² factor. In particular H=2 means the depth-four test comparing **both digits 2 and 3** while marking coordinate 1. This is a well-defined comparison in the actual literal fixture, not an identification of ordinary radix digits with Witt digits.

Let f_0(s)=(s−s^p)/p, an integer. Since u^p=u and s=u+p t, the exact conversion in Z_p is

    f_0(s)=t − Σ_(j=1)^p binom(p,j) p^(j−1) u^(p−j) t^j.

Every coefficient in the correction sum is divisible by p. Thus for each marked u this polynomial is an isometry: subtracting its values at t,t′ gives (t−t′) times a unit congruent to 1 mod p. Consequently it is also a permutation at every finite depth. At depth four the correction simplifies to

    f_0(s) ≡ (1−p·1_(a≠0)) t  (mod p²).

The missing next digit is therefore repaired by the **existing unit/nonunit mark of the preserved head**. One does not substitute a naive formal Taylor lift for an unmarked higher Witt coordinate. Nor is it enough to replace p²t by p²[z₂]: the latter is determined by the single first-erasure output and may discard the p³ contribution. Keep the marked correction pointwise before taking the alternating sum.

The usual source fixture height slack is obtained by choosing L large after the bounded label and constant changes, and the equality Z=pΣX_i is retained at all marked points. Arithmetic conversion is valid at every H; if using the source's admissible dimensions, restrict H+2 to its depth cap (the case H=2 is within the p=691 fixture). The erasure here is a deliberate diagnostic comparing two inputs, not an instruction to alter the intact Lean test.

## From actual corrected reads to the formal log series

Take Boolean alternating differences of f_0(c+Σa_i b_i) in r≥2 Boolean bits. The linear term dies, and an exponent tuple contributes only if every a_i exponent is positive. Over Z_(p), not just its residue field, the result is exactly

    −(p−1)! [T^(p−r)] exp(cT) ∏_i ((exp(a_i T)−1)/T).

This follows by expanding the pth power: the coefficient −p!/p becomes −(p−1)!, each retained denominator a multi-index factorial. All exponent denominators in the range are prime to p since r≥2. Divide by the **exact** unit −(p−1)!, rather than replacing it by its mod-p Wilson residue, to recover the formal profile at depth H. The top two coefficients recover P=∏a_i and S=Σa_i; using the unit Vandermonde on d+1 different constant shifts, d=p−r, then recenter and take the truncated logarithm. Its even coefficient at m=2j is B_m Q_m/(m m!). All operations in that range commute with reduction to the required precision.

For Euclid’s banks at p=691, take r=679 and H=2. The two banks have the same formal mod-p reads at all 691 constant shifts, but Q₁₂ differs by a unit and v₆₉₁(B₁₂)=1. The actual marked two-tail-slot read, corrected as above at every Boolean vertex, consequently separates the banks modulo 691² for every choice of integral label lifts, using 13 constant shifts. This assertion is about the **literal modified evaluation** in the explicit weighted fixture. It neither proves that arbitrary source comparisons expose these marked digits nor asserts that the complete intact predicate had an alias. The original question “does the next digit mix with a carry?” is answered here by the precise head-dependent carry subtraction.

As a different repair if the labels themselves may move, translate every label by +1 modulo 691 while leaving the basepoint c a separate parameter. The top product in that translated bank is 163 versus 302, so the alias is already broken mod 691. In general with all label translations available, the top product is the monic polynomial ∏(a_i+h), and its roots give the whole multiset. Values at translations giving zero labels are certified zero via the same product, not by dividing by it. This is not an available repair when the actual allowed family freezes the labels; the marked-tail procedure is the one that uses only the original constant shifts.

## Three archive checks of the distinction

- [Bernoulli denominators versus Hurwitz ramification](https://github.com/eliottcassidy2000/math/blob/023e390d27c9fcdcf0ac384ed78ae1420624ad30/07-reflections/bernoulli-hurwitz.md) is an earlier example of a Bernoulli valuation that must not be promoted to a different invariant. Here the valuation reaches the erased read only after an explicit carry correction.
- [Kaprekar cuboid digit census](https://github.com/eliottcassidy2000/math/blob/023e390d27c9fcdcf0ac384ed78ae1420624ad30/04-computation/experiments/kaprekar_cuboid_20260928.py) keeps leading zeros when interpreting digits. Here the slot index and preserved head determine the comparison; a raw radix reading is not equivalent.
- [Paley switches and the projective Pisano clock](https://github.com/eliottcassidy2000/math/blob/023e390d27c9fcdcf0ac384ed78ae1420624ad30/05-knowledge/results/chanpak_moonshine_prime_blocks_20261118/PISANO_SWITCHING_CLOCK.md) distinguish projective from signed returns. Likewise a mod-p constant-shift profile can agree while the same marked read at the next precision separates.

## Finite exact replay

7,952 scalar conversion checks and 1,224 full Boolean-versus-polynomial checks. The p=691 large bank comparison uses the proof and unit difference, not a traversal of its exponentially large Boolean cube.

```js
function verify(){
  const mod=(a,m)=>(a%m+m)%m;
  const pow=(a,n,m)=>{let r=1n;for(a=mod(a,m);n>0n;n>>=1n){if(n&1n)r=r*a%m;a=a*a%m;}return r;};
  const inv=(a,m,p)=>pow(a,m/p*(p-1n)-1n,m);
  let ct=0,fp=0;
  for(const p0 of [3,5,7,11,17,31,691]){
    const p=BigInt(p0);
    for(const h of [1n,2n,3n,4n]){
      const m=p**h,m1=p*m;
      for(let k=-29;k<=41;k++)for(let b=0;b<4;b++){
        let s=BigInt(k)+BigInt(b)*p*p, u=pow(s,p**h,m1), t=mod((s-u)/p,m);
        const target=mod((s-s**p)/p,m), pol=mod((s-mod((u+p*t)**p,m1))/p,m);
        if(target!==pol)throw Error("tail polynomial");
        ct++;
      }
      if(p>17n)continue;
      for(let r=2;r<=Math.min(7,p0-2);r++)for(let seed=0;seed<17;seed++){
        let d=p0-r,a=Array.from({length:r},(_,i)=>BigInt(1+(seed*13+i*7+i*i)%(p0-1))),c=BigInt(seed-8);
        let total=0n;
        for(let mask=0;mask<1<<r;mask++){
          let s=c, b=0;for(let i=0;i<r;i++)if(mask>>i&1){s+=a[i];b++}
          let u=pow(s,p**h,m1),t=mod((s-u)/p,m);
          total+=BigInt((r-b)%2?-1:1)*mod((s-mod((u+p*t)**p,m1))/p,m);
        }
        const fact=[1n];for(let j=1;j<=p0-1;j++)fact[j]=fact[j-1]*BigInt(j);
        let R=Array.from({length:d+1},(_,j)=>mod(pow(c,BigInt(j),m)*inv(fact[j],m,p),m));
        for(let u of a){let B=Array(d+1).fill(0n);for(let i=0;i<=d;i++)for(let j=0;i+j<=d;j++)B[i+j]=(B[i+j]+R[i]*pow(u,BigInt(j+1),m)*inv(fact[j+1],m,p))%m;R=B;}
        if(mod(total,m)!==mod(-fact[p0-1]*R[d],m))throw Error("Boolean polynomial bridge");
        fp++;
      }
    }
  }
  return {ct,fp};
}
console.log(verify());
```
