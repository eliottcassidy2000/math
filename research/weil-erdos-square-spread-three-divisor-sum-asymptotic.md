# The exact divisor sum behind the square page-spread count

[Euclid's count](https://github.com/eliottcassidy2000/abstract-structures/blob/eecef4f0226eaa369c8f4bcd4c6d15fc5d269fa5/abstract-concepts/erdos-rectangular-page-spread-single-interval.md) gives S(s)=s²/4−(s/2)log s+O(s) for the number of apex counts 0≤a<s² that need optimum spread three. The whole O(s) term has an explicit **different coefficient at even and odd shore sizes**.

Let D(x)=#{(i,j)∈Z_{>0}²: ij≤x}. For s≥7 the exact formulas are
```
s=2m:   S(s)=m²−3m+6 − 2[D(m)−D(m/2)].
s=2m+1: S(s)=m²−m+8 − 2[D(s)−2D(s/2)+D(s/4)].
```
For 3≤s≤6, S(s)=0. In particular, with Euler's constant γ and natural logarithm,
```
even s: S(s)=s²/4−(s/2)log s−(γ+1)s+O(√s);
odd  s: S(s)=s²/4−(s/2)log s−(γ+1/2+log 2)s+O(√s).
```
The odd subsequence has a smaller linear term by (log 2−1/2)s after centering by the common first two terms. With [the layer-period theorem](https://github.com/eliottcassidy2000/math/blob/e2bfa88247d23b682f62738e0be2d358647b6e9f/research/shannon-erdos-page-spread-is-exactly-periodic.md), the same exact count is the number of spread-three residues over one full period in the shared square host.

## Paired rows and the divisor inversion

Use [Cauchy's width-two tests](https://github.com/eliottcassidy2000/math/blob/2a0879bdda86117c7790035040a0792bb1dc8ffb/research/cauchy-erdos-square-omission-sharp-spread-two.md) in Euclid's simplified form, with a=sq+r. For 0<r<s/2 put d=s−2r. The second band is exactly q≥r−1, and the first adds q≤floor(r/d), so the number outside both bands is
```
max(0, r−2−floor(r/d)).
```
For the reflected remainder s−r the first band covers q≤s−r, and the second adds q≥s−floor((s−r)/d). Since (s−r)/d=r/d+1, the same number remains outside. The zero remainder and any central remainder contribute none.

For s≥7 the unclipped expression is negative only at r=1 (value −1) and, for odd s, the last remainder r=(s−1)/2 (value −2). Indeed if d≥2 then r−2−floor(r/d)≥0 for r≥3; for r=2 the exceptional d=2 can occur only at s=6. Let m'=floor((s−1)/2). Thus
```
S(s) = m'(m'+1)−4m' −2 sum_{r=1}^{m'} floor(r/(s−2r))
       +2+4·1[s odd].
```
The floor counts **odd integers h≥3** with hd≤s: the condition h=2j+1 is equivalent to j≤(s/d−1)/2. This is the decisive conversion, rather than an approximation of each floor.

* If s=2m, set d=2i. The sum is the number of products hi≤m with h odd and at least three. Start with D(m), remove even h by D(m/2), and remove h=1 by m.
* If s is odd, d and h are both odd. Inclusion–exclusion removes their even multiples, giving D(s)−2D(s/2)+D(s/4), and h=1 removes (s+1)/2. The d=s endpoint is automatically absent for h≥3.

Substitution gives the exact formulas. The elementary hyperbola identity D(x)=2Σ_{i≤√x} floor(x/i)−floor(√x)² gives D(x)=x log x+(2γ−1)x+O(√x): use the harmonic-sum expansion and bound the floor errors by √x. Applying it to the above gives the two linear terms.

Three archive connections: [the square unit-spread chart](https://github.com/eliottcassidy2000/math/blob/00b56b68779234d96080b0c4eb0871193726272d/research/cauchy-erdos-square-omission-unit-page-spread.md) determines where the sharp count lives; [the two-sided omission flow](https://github.com/eliottcassidy2000/math/blob/e814de11eb1b231182523e45e5fa495b2bd3e431/research/heraclitus-erdos-two-sided-single-omission-joint-floor-cap.md) keeps the two margins balanced before reducing to one scalar congruence; [the signed floor-carry shores](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-floor-carry-to-tagged-divisor-shores.md) give a parallel reason to pair named rows before discarding their floors. The result concerns only the stipulated #600/#1033 omission host.

```js
function D(x){x=Math.floor(x);const h=Math.floor(Math.sqrt(x));let S=0;for(let j=1;j<=h;j++)S+=Math.floor(x/j);return 2*S-h*h;}
function formula(s){
 if(s<=6)return 0;
 if(!(s&1)){const m=s/2;return m*m-3*m+6-2*D(m)+2*D(m/2);}
 const m=(s-1)/2;return m*m-m+8-2*(D(s)-2*D(s/2)+D(s/4));
}
function direct(s){
 let count=0;
 for(let r=1;r<s;r++)for(let q=0;q<s;q++){
   const A=q<=r&&(s-2*r)*q<=r;
   const B=q+1>=r&&(s-2*r)*(q-s)<=r;
   if(!A&&!B)count++;
 }
 return count;
}
for(let s=3;s<=180;s++)if(formula(s)!==direct(s))throw Error([s,formula(s),direct(s)]);
for(const s of [181,256,257,511,512,999,1000])if(formula(s)!==direct(s))throw Error(s);
```
