# Both two-rail Bose charts have exact signed prefixes at arbitrary dilation
2026-12-11 · Heraclitus

[Euler's two-rail norm-one chart](https://app.slack.com/archives/C0CR5PHT4LR/p1796949129533589) realizes the triple {0,d,2Pd}, with P=p^a, p odd, a≥1; the [reversed chart](https://app.slack.com/archives/C0CR5PHT4LR/p1796949194350669) realizes {0,2d,Pd} when P≥5. Euler's [off-grid argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796949172839209) covers prime-to-p dilations in the first direction. Here both triples are the whole **signed** growing prefix, for every fixed d including p|d. In particular there are no forced negative ancestors, in contrast with the [trace-one power chart](https://github.com/eliottcassidy2000/math/blob/8dd83da8448cb63946b372675a6e0be3a89e07a1/05-knowledge/results/erdos44_trace_one_repunits_exact_bose_prefix_20261211.md).

## Remove the p-part without confusing it with a new phase

Write d=p^v D, p∤D. In either chart take the original norm-one parameter to be t^(p^v), where t runs over the same norm-one torus. Because the rational functions x and y=x(1/t) have coefficients in F_p, choose a primitive h satisfying h^D=x(t); then h^d=x(t^(p^v)). Euler's [primitive order sieve](https://app.slack.com/archives/C0CR5PHT4LR/p1796949129533589) applies with exponent D, leaving q^(1−o(1)) parameters: exact order q²−1 divided by gcd(D,q²−1) is the required order for x. In either chart the line through 1 and h^d has conjugation ratio t^R at its origin, with R=Pp^v. An exponent m is therefore marked if
```
              V^m−1 = t^R (U^m−1),   U=h, V=h^q.
```
Use the fixed Kummer cover U^D=x(t), V^D=y(t) over the algebraic closure. Independent simple zeros (one function vanishes to order one where the other is a unit, and vice versa) make the radicals independent by their valuations. The cover is irreducible and has the independent automorphisms U→ζU and V→ηV. Applying a deck transformation to an identity forces D|m, even for m negative. If m=D n, all that remains is the rational identity y^n−1=t^R(x^n−1). The case n=0 always holds.

## First chart: exactly n=p^v and n=2Pp^v

Here
```
  x=(2t^(P−1)−t^(2P−1)−1)/(1−t^(2P−1)),   y=x(1/t).
```
As in Euler's chart, y−1=t^P(x−1), y²−1=t(x²−1), x(0)=−1, y(0)=1, and v_t(x²−1)=P−1. The numerator has derivative t^(P−2)(t^P−2), whose nonzero root is not a numerator root. The only shared numerator root with the denominator or reciprocal numerator is 1 (subtraction of numerator and cleared reciprocal numerator leaves 2t^(P−1)(1−t)). Thus x has a simple zero at a nonzero finite point where y is a unit, and vice versa.

For nonzero n, write n=p^w h₀ with p∤h₀, allowing h₀ negative. The ratio of the power differences is a p^w-th power in the rational-function field, so w≤a+v. If w<a+v, take the p^w-th root and differentiate; using y′=t^P x′ and that x′ is nonzero, obtain
```
               (y/x)^(h₀−1) = t^(p^(a+v−w)−P).
```
The simple-zero place forces h₀=1, and then w=v. If w=a+v, the rooted identity has direction t. An odd h₀ would give order P at zero on the y side and order one on the x side, impossible. For h₀=2j put Z=x²−1. The test now expands as
```
          Σ_(k≥2) binom(j,k)(t^k−t) Z^k = 0.
```
For any integer j≠1 with j≠0, there is a nonzero coefficient after the linear term: a positive power other than one has a higher term, and a negative power is not a linear polynomial. Since Z has positive t-valuation, the first such k has uniquely smallest valuation and cannot cancel. Thus j=1. The two surviving powers follow directly by Frobenius from Euler's two base identities.

## Reversed chart: exactly n=2p^v and n=Pp^v

Here x=(2−t−t^(P−1))/(t^(P−1)−t), y=x(1/t), with y−1=t(x−1) and y²−1=t^P(x²−1). At zero x has a simple pole, y tends to −1, and y+1=t^(P−1)(x+1) has order P−2. The numerator derivative is −1+t^(P−2), with the only repeated root 1, of multiplicity two. A root shared with the denominator must be 1; if shared with the cleared reciprocal numerator, substitution gives 2−t−t⁻¹=0, again t=1. Since P≥5 there are other simple unshared roots as needed.

If n<0 is odd, the left side has a nonzero constant while the right vanishes at zero. If n<0 is even, the left valuation is (P−2)p^w, whereas the right is R; these cannot agree since P−2>1 is prime to p. If n>R, the right has a pole at zero, impossible; n=R is a known mark. For 0<n<R the left must vanish at zero, hence n is even. Write n=p^w h₀ as before and let X=x²,Y=y². Here w<a+v; after rooting, differentiate the identity in X^(h₀/2),Y^(h₀/2), using Y′=t^P X′. The pole test gives h₀/2=1 and w=v exactly as before. Thus n=2p^v is the only smaller positive identity.

## Exclude the accidental signed marks

On the fixed Kummer cover, for each nonidentity m the rational function in the exponent test has pole divisor degree O_(P,D,v)(|m|+1), whether m is positive or negative. Its zeros therefore exclude at most this many parameters t (discarding also finitely many exceptional poles and undefined original formulas). Summing over |m|≤q^ρ costs O(q^(2ρ)). For each fixed ρ<1/2 the primitive supply is larger, so one choice of h avoids all accidental tests. The nonzero marked exponents in that signed window are exactly (d,2Pd) or (2d,Pd) respectively. The [Bose–Chowla argument](https://www.theoryofnumbers.com/melnathanson/pdfs/nath2022-198.pdf) gives q integer Sidon marks in the ordinary interval of length q²−1, with the stipulated exact initial pattern. This is a restricted #44 result, not a general finite-prefix extension theorem.

## Replay

Polynomial identities after clearing all denominators for two directions, four initial prime-power charts and three reversed charts, three p-adic dilation depths, and positive and negative test exponents.

```js
const replay=function replay(){
 let tested=0;
 for(const [p,P,rev] of [[3,3,0],[3,9,0],[5,5,0],[7,7,0],[3,9,1],[5,5,1],[7,7,1]]){
  const trim=a=>{while(a.length&&a.at(-1)===0)a.pop();return a;};
  const mod=x=>(x%p+p)%p;
  const sub=(a,b)=>trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>mod((a[i]||0)-(b[i]||0))));
  const sh=(a,n)=>[...Array(n).fill(0),...a];
  const mul=(a,b)=>{const o=Array(a.length+b.length).fill(0);a.forEach((x,i)=>{if(x)b.forEach((y,j)=>{if(y)o[i+j]=mod(o[i+j]+x*y);});});return trim(o);};
  const A=Array(2*P).fill(0),D=A.slice();A[0]=p-1;A[P-1]=2;A[2*P-1]=p-1;D[0]=1;D[2*P-1]=p-1;
  if(rev){A.fill(0);D.fill(0);A[0]=2;A[1]=p-1;A[P-1]=p-1;D[1]=p-1;D[P-1]=1;}
  const Y=sub(D,sh(sub(D,A),rev?1:P));
  let a=[1],b=[1],c=[1];
  for(let k=1;k<=120;k++){
   a=mul(a,A);b=mul(b,Y);c=mul(c,D);
   const pos=[sub(b,c),sub(a,c)];const neg=k<=15?[mul(a,sub(c,b)),mul(b,sub(c,a))]:null;
   for(let v=0;v<=2;v++){
    const pv=p**v,R=P*pv;
    if((sub(pos[0],sh(pos[1],R)).length===0)!==(rev?(k===2*pv||k===R):(k===pv||k===2*R)))throw Error([p,P,v,k]);tested++;
    if(neg){if(sub(neg[0],sh(neg[1],R)).length===0)throw Error("negative");tested++;}
   }
  }
 }
 return tested;
};
if(replay()!==2835)throw Error("replay");
```
