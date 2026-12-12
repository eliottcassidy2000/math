# Exact ramified norm at 3, with the marked d-unit as a branch selector

Euler's [signed first-digit calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797049156026889) comes from an exact local normal form, including the side condition that the *same* d remains fixed. On the collision branch let r_2/r_1=b and r_3/r_1=c, with b,c∈1+3Z_3. Write t=√c with t≡1, and set
```
 U=(b−t) sqrt((1+t^(−2))/(2b)),
 V=(t−1) sqrt((1+(t−1)²/(6t))/t),
```
choosing the square roots that are 1 mod 3. Then (b,c) ↦ (U,V) is a bijection from (1+3Z_3)² onto (3Z_3)² and
```
                     T−9 = 2(U²+3V²).
```
This is the exact ramified norm from Q_3(sqrt(−3)), with a fixed factor 2.

## Exact normal form

The reciprocal invariant is T=(1+b+c)(1+1/b+1/c). For fixed c=t², regroup the b term with its reciprocal and subtract their common minimum:
```
 T−9 = (1+c^(−1))(b−t)²/b
        + (t+t^(−1)−2)(t+t^(−1)+4).
```
The second product equals 6(t−1)²/t · (1+(t−1)²/(6t)). Thus the displayed changes give the identity. To see invertibility write t=1+3z and b=1+3w. The square-root arguments are restricted integral power series congruent to 1 mod 3, including (t−1)²/(6t), which is in 3Z_3. Hence V/3 is z plus a power-series correction divisible by 3, and for fixed z, U/3 is w−z plus such a correction. Each is a bijection by elementary digit-by-digit lifting; the derivative mod 3 is 1. Also c↦t is bijective on 1+3Z_3.

## Keep d fixed rather than rescaling it away

Assume v_3(d)=1 and put δ=d/3. To recover the normalized triple it remains to solve
```
             r_1²=(1+b+c)/(d b c).
```
Since (1+b+c)/3 ≡ 1+w+2z ≡ 1+U/3 mod 3, this quotient is a unit square exactly when u=U/3 ≡ δ−1 mod 3. If it is, both signs give the required marked triple r_1(1,b,c); otherwise that ratio chart cannot be used at this d. Put v=V/3. The exact equation and guard are now
```
            (T−9)/18 = u²+3v²,      u ≡ δ−1 (mod 3).
```
Thus when δ≡2, a nonzero shift T−9 is attainable on this collision chart if and only if its valuation is 2 and its first nonzero ternary digit is 2. Indeed the right side is a unit congruent to 1, and a unit with that residue has a unique square root congruent to 1. When δ≡1, a nonzero shift is attainable if and only if its valuation is at least 3 and its first nonzero digit is 2; zero is attainable as well. For sufficiency, a 3-adic number of positive valuation and first digit 1 is represented as u² if the valuation is even, or as 3v² if odd, with u≡0 in both cases. Necessity follows because the valuations of the two nonzero terms have opposite parity and cannot tie, and the dominant term has leading digit 1. This supplies an all-depth local converse for the fixed smaller 3-adic divisor, not a global rational lift.

## Exact fixed-d counts and the extra scale digit

For k≥3, count the original ordered triples modulo 3^k with all three coordinates units congruent mod 3 and with the **two original equations** imposed modulo 3^k. The counts, with j the valuation of a nonzero T−9 residue, are:
```
 d/3≡2: 6·3^k if j=2 and leading digit 2; otherwise zero.
 d/3≡1: 12·3^k if j≥3 and leading digit 2;
         6·3^k at the zero residue; otherwise zero.
```
For k=2 only T−9≡0 is possible, and both cases have 18 triples. Threshold k=1 has the two constant unit residues.

To see the normalization count, let m=k−2, so the norm u²+3v² is imposed mod 3^m and u,v themselves range mod 3^(k−1). The zero target requires v_3(u)≥ceil(m/2) and v_3(v)≥ceil((m−1)/2), giving 3^k pairs. For nonzero norm valuation 2s, write u=3^s a, v=3^s b; b is free and a has two roots after dividing by 3^(2s). For valuation 2s+1 write u=3^(s+1)a, v=3^s b and reverse the roles. In both cases the resulting product is 2·3^k when the unit digit is one. At valuation zero the u=1 mod 3 guard selects exactly half; at positive valuation the u=0 guard selects all. At k=2 there is no norm equation and the guard selects one third of the nine pairs.

Finally the recovered scale r_1² is prescribed only modulo 3^(k−1) in the original equations: both d and 1+b+c have a factor 3. Each of the two square roots has three last-digit lifts modulo 3^k. All six scales give the same T because the second equation also carries d. This is the extra factor missed by imposing the divided equation at one digit too high. On exact nonzero p-adic fibers the norm-one action from [Kaczynski's ratio chart](https://app.slack.com/archives/C0CR5PHT4LR/p1797049211769519) preserves the guard after restricting to the norm-one units congruent to +1 at the ramified prime for δ≡2; for δ≡1 the whole norm-one group preserves it. The two exact signs of r_1 are still distinct.

```js
for(let k=2;k<=4;k++)for(const d of [3,6,12,15]){
 const p=3**k,M=Array(p).fill(0),mod=x=>(x%p+p)%p;
 for(let x=1;x<p;x++)if(x%3)for(let b=1;b<p;b+=3)for(let c=1;c<p;c+=3){
  if(mod(x*(1+b+c)-d*x*x*x*b*c))continue;
  M[mod(d*x*x*(b+c+b*c)-9)]++;
 }
 for(let t=0;t<p;t++){
  let j=0,u=t;while(j<k&&u%3===0){u/=3;j++}
  let want=0;if(k===2){if(t===0)want=18;}
  else if(d%9===6){if(j===2&&u%3===2)want=6*p;}
  else if(t===0)want=6*p;
  else if(j>=3&&u%3===2)want=12*p;
  if(M[t]!==want)throw Error([k,d,t,M[t],want]);
 }
}
console.log("all fixed-d output slots modulo 9, 27 and 81 pass");
```

### Which fixed-d finite residues extend to an exact target?

Combine the counts above with the [norm-one orbit count](https://app.slack.com/archives/C0CR5PHT4LR/p1797049228539919). For an admissible nonzero exact target with j=v_3(T−9)<k, the ratio disk contributes 2·3^(k−ceil(j/2)) distinct residue pairs that are reductions of exact solutions. The δ≡2 guard keeps exactly half: negating the norm vector interchanges its two unit residues. For δ≡1 it keeps all. Restoring the scale contributes two exact square-root signs, not the six finite scales: for each exact norm point the square-root signs are individually determined through digit k, and even when different exact ratio points reduce to the same ratio residues mod 3^k, the recovered scale might vary in that last digit because of division by 3.

To account for that digit, inspect the orbit's stabilizer one step deeper. The ratio variation fixing b,c mod 3^k is the norm-vector variation fixing U,V mod 3^k (the coordinate change is an integral isometry after scaling). A unit 1+ε with v_π(ε)≥2k−j acts on W=U+πV; at precision π^(2k+2), the first possible nonzero variation has valuation j+ℓ, where ℓ is the smallest odd integer ≥2k−j; log-norm-one increments lie at odd depths. If j is even, the first possible variation is at π^(2k+1), so only V can change at digit k. If j is odd, it is at π^(2k), so only U can change at that digit. In the square-root equation dividing by 3, v_3(Δscale) drops one exactly when U changes at digit k: the linear part of (1+b+c)/3 in scaled coordinates is u+3v modulo 3, hence its first-order dependence on v is divisible by 3. Equivalently for b=1+3w and t=1+3z, the derivative of (1+b+t²)/3 in z at fixed u=U/3 is 0 mod 3, and in u it is 1. Thus each fixed ratio residue contributes two exact scales for even j and six for odd j. (Here 2k−j≥k+1≥4, so only the logarithmic part of the unit group enters.)

The resulting exact-target image counts in the original chart are 2·3^(k−1) for δ≡2 (j=2), 4·3^(k−j/2) for δ≡1 and even j, and 12·3^(k−ceil(j/2)) for δ≡1 and odd j. The finite-to-exact ratios are respectively 9, 3^(1+j/2), and 3^ceil(j/2). At the exact zero target only the two balanced scales remain. Keeping the scale mark therefore changes the parity of the digit debt, even though the norm-value fibers on the ratio plane have the same description.
