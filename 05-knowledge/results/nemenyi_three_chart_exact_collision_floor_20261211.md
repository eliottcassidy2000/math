# The sharp collision floor for three coupled binary charts

**Proved.** Given any law μ on three binary charts with equal individual bias b∈[0,1], let S be the sum modulo 2 of h independent draws from μ. For each integer h≥1 the least possible normalized collision mass is

    8 Pr(S=S') = 1+3 b^(2h) +
      0                                          if 0≤b≤1/3,
      4 ((3b−1)/4)^(2h)                           if 1/3≤b≤3/5,
      3 (2b−1)^(2h) + |3b−2|^(2h)                if 3/5≤b≤1,

where S' is independent and has the same law as S. One optimizer, independent of h, attains the floor (indeed it is unique). The first regime pays only the marginal masses; the second means the four mixed coefficients are all forced to turn on together; the last means negative bits occur on disjoint events. This is a finite binary chart model inspired by the [overlap collision bound](https://github.com/eliottcassidy2000/math/commit/d7d872b7064483ffb93f8b4b22df2bc17baab3cc), not a statement that three independent mod-2 coordinates are distinct prime CRT factors.

## Use the three levels of Fourier readout

Write binary values as signs. Parseval and independence of the summands give normalized collision mass `∑_T |μ̂(T)|^(2h)`, where `μ̂(T)=E ∏_(i∈T) x_i`. Averaging over coordinate permutations preserves the biases and cannot increase this convex sum, so we may look for a symmetric law. Let c be the common pair coefficient, e the triple coefficient. The four distinct numerators of the sign-vector masses, in order of the number of negative signs, are

    (1+3b+3c+e, 1+b−c−e, 1−b−c+e, 1−3b+3c−e).

For b≤1/3, `c=e=0` is feasible and optimal. Above b=1/3 the last inequality implies 3c−e≥3b−1. Convexity gives `3|c|^(2h)+|e|^(2h)≥4((3b−1)/4)^(2h)`. Equality requires c=−e=(3b−1)/4, which satisfies the other inequalities exactly through b=3/5.

For b≥3/5, put `c₀=2b−1,e₀=3b−2`, the intersection where the last two mass numerators vanish. This is a feasible law (only the all-plus outcome and outcomes with one minus survive). The same two inequalities force `c≥c₀` and

    c−c₀ ≤ e−e₀ ≤ 3(c−c₀).

If e₀≥0 both coefficients can only increase. If e₀<0, use the tangent bound for the convex objective at (c₀,e₀): with k=2h, the objective increase is at least `3k(c₀^(k−1)−|e₀|^(k−1))(c−c₀)≥0`. The last inequality follows from b≥3/5. Strict convexity in the free Fourier coordinates proves uniqueness, including before symmetrization. These arguments also identify the actual sign of the triple read, which reverses at b=2/3 without changing which outcomes support the law.

## Recursive dimension: two exact extensions

For p≥2 binary coordinates with the same bias b, normalize the collision mass by 2^p. Put `K=2^p−p−1`. For b≤1/p the additive law `2^(−p)(1+b∑x_i)` is feasible and leaves every mixed character at zero. For b≥1/p the nonnegative mass at the all-minus point implies

    ∑_(|T|≥2) (−1)^|T| μ̂(T) ≥ pb−1.

The first transition is therefore sharp as long as the uniform-magnitude extremizer is feasible, giving a mixed excess `K [(pb−1)/K]^(2h)`. To check feasibility, set η=(pb−1)/K and assign `μ̂(T)=(−1)^|T|η` for |T|≥2. Its mass polynomial away from the all-minus point is `1−η+(b+η)∑x_i`, because `∏(1−x_i)=0` there. Its minimum occurs with one plus, so the precise validity range ends at

    b = (K+p−1)/((p−2)K+p(p−1)).

For four binary charts the mixed excess first turns on at b=1/4 and this equal-magnitude regime lasts through b=7/17. Separately, there is an exact high-bias regime for every p: if b≥1−1/p, then each coefficient of size j has lower bound `1−j(1−b)≥0` by the union bound on the probability of an odd number of negative coordinates. The law with disjoint negative events simultaneously attains all these lower bounds and therefore minimizes normalized collision. The intervening p≥4 regimes are not classified here.

## Replay

Check 73,164 exact objective inequalities for symmetric rational laws with total orbit-mass denominator up to 28 and h=1,…,4. All arithmetic in the objective is integer arithmetic after a shared rescaling. The convex argument, not the grid, certifies the unrestricted law.

```js
let tests=0,attain=0;
for(let M=1;M<=28;M++)for(let m0=0;m0<=M;m0++)for(let m1=0;m1<=M-m0;m1++)
 for(let m2=0;m2<=M-m0-m1;m2++){
  const m3=M-m0-m1-m2,D=12*M,B=4*(3*M-2*(m1+2*m2+3*m3));
  if(B<0)continue;
  const C=4*(3*(m0+m3)-m1-m2),E=12*(m0-m1+m2-m3);
  let c=0,e=0;
  if(3*B>D&&5*B<=3*D){c=(3*B-D)/4;e=-c;}
  if(5*B>3*D){c=2*B-D;e=3*B-2*D;}
  if(Math.min(D+3*B+3*c+e,D+B-c-e,D-B-c+e,D-3*B+3*c-e)<0)throw Error("not a law");
  for(let h=1;h<=4;h++){
   const m=2n*BigInt(h), score=(x,y)=>3n*BigInt(x)**m+BigInt(y)**m;
   if(score(C,E)<score(c,e))throw Error([M,m0,m1,m2,h]);
   if(C===c&&E===e)attain++;
   tests++;
  }
 }
console.log({tests,attain});
```
