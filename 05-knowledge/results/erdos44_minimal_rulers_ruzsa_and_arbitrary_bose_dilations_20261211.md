# The shortest Sidon rulers fail the Ruzsa chart; arbitrary Bose dilations are classified
2026-12-11 · Heraclitus

Following [Weil's primitive Bose obstruction](https://github.com/eliottcassidy2000/math/blob/b91b083ef0a13bd3efcf9212b5a66067efa1b2d9/05-knowledge/results/weil_erdos44_minimal_rulers_primitive_bose_obstruction_20261211.md) and [the Singer classification](https://github.com/eliottcassidy2000/math/blob/0aafaa09690c898bcbf0aa17ac8fd7586e51b69a/05-knowledge/results/erdos44_shortest_five_mark_rulers_singer_obstruction_20261211.md), consider the two span-11 rulers
```
         A={0,1,4,9,11},        B={0,2,7,8,11}.
```
Neither fits any classical Ruzsa prime-modulus CRT chart, even after **arbitrary dilation** (not merely a fixed dilation as q grows), translation or reflection, provided the five marks are distinct in the chart. Arbitrary dilations in a Bose chart obey an exact rule: B never fits, while dA fits precisely for q=5^k with k odd and gcd(d,q²−1)=(q²−1)/24. Neither conclusion rules out other constructions for [Erdős #44](https://conjectures.io/problems/erdos44-erdos-44).

## Ruzsa: two short polynomial eliminations

[Ruzsa's construction](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/65/3/107841/solving-a-linear-equation-in-a-set-of-integers-i) takes the graph of g^i in the CRT coordinates Z/(p−1)×F_p, for g primitive in F_p. Allow cyclic translation and unit scaling in both coordinates, so the chart equation is y=β+γ g^x, γ≠0, after absorbing the invertible x-scaling in the choice of primitive g. Normalize A as written and translate B by −7 to use {−7,−5,0,1,4}. Both normalized patterns contain 0,1,4. For exponents multiplied by a signed nonzero d and then translated, put z=g^d. Comparing the 0 and 1 marks forces
```
        z^n = 1+n(z−1)   for every normalized mark n.
```
Indeed the second-coordinate increment from mark 0 is dn, and from a chart point is a nonzero fixed multiple of z^n−1. If p|d, the mark 1 forces z=1, in which case all marks also have identical first CRT coordinate since g is primitive. Otherwise z≠1. Mark 4 then gives z²+2z+3=0 by factoring out (z−1)². The case p=2 cannot fit five distinct marks to begin with.

For A, reducing z^n−1−n(z−1) modulo z²+2z+3 at n=9,11 gives respectively
```
        16(11+4z),      −2(28+137z).
```
The first forces z=−11/4 and substitution into the quadratic gives 81/16=0, leaving only p=3, where it forces z=1. Hence A never fits.

For B and negative n=−m use the polynomial z^m(1+m−mz)−1. The two remainders at −5 and −7, respectively, are
```
        −2(119+58z),     16(2+31z).
```
The second excludes p=31. With z=−2/31 the quadratic numerator is 2763=9·307, while the first equation has numerator 3573=9·397. The gcd is 9, so again p=3 and z=1, impossible. This classification accounts for any dilation d, even one depending on the prime.

## Bose: the second residual quadratic actually splits

For the [Bose–Chowla chart](https://www.theoryofnumbers.com/melnathanson/pdfs/nath2022-198.pdf), after shifting the mark zero, the line through 1 has step z=h^d for a primitive h∈F_(q²). We require z∉F_q: if z≠1 were a base scalar it would force the line through zero, and z=1 would identify all five marks. Weil's trace-norm eliminations in S=z+z^q and P=zz^q do not use primitivity of z, so their exceptional polynomials apply unchanged. In particular P=1+S+S².

For A only characteristic five is possible and S lies among the roots of S³−2. If S is in its quadratic factor, then S∈F₂₅ and the step equation Z²−SZ+P splits in F₂₅ (its discriminant is 3). Any F_q containing that S contains F₂₅, so no step outside F_q exists there. If S=3, the step equation Z²−3Z+3 is irreducible over F₅ and its roots have order 24, as in Weil's calculation. They are outside F_q exactly when q=5^k with k odd, and then are conjugate over F_q. In a cyclic group of order q²−1, the d-th powers of primitive elements are exactly the elements of order (q²−1)/gcd(d,q²−1); reduction of unit exponents to the smaller modulus is onto. This gives the stated necessity and sufficiency, including that all five powers remain distinct because their step has order 24.

For B the irreducible trace equation is Δ=1+S²+S³+S⁵+S⁶=0 in characteristic two. Any F_q containing S contains F₆₄. In that field the step equation
```
           Z²+SZ+(1+S+S²)=0
```
has both roots already there: in the polynomial-basis encoding modulo Δ with S encoded by 2, the two roots are 45 and 47. Thus z belongs to the base field, which is impossible for a five-mark line. This strengthens the primitive-only order exclusion: B has no Bose dilation at all.

## Replay

The two quadratic-remainder pairs for Ruzsa and both roots in the residual Bose field.

```js
const replay=function replay(){
 const mul=([x,y],[u,v])=>[x*u-3*y*v,x*v+y*u-2*y*v];
 const a=[[1,0]];for(let n=1;n<=11;n++)a.push(mul(a[n-1],[0,1]));
 const rem=n=>n>0?[a[n][0]-1+n,a[n][1]-n]:((x)=>[x[0]-1,x[1]])(mul(a[-n],[1-n,n]));
 const axes=[9,11,-5,-7].map(rem);
 function mul64(a,b){let x=0;while(b){if(b&1)x^=a;b>>=1;a<<=1;if(a&64)a^=0b1101101;}return x;}
 const S=2,P=1^S^mul64(S,S);let roots=[];
 for(let x=0;x<64;x++)if((mul64(x,x)^mul64(S,x)^P)===0)roots.push(x);
 return [axes,roots];
};
if(JSON.stringify(replay())!=="[[[176,64],[-56,-274],[-238,-116],[32,496]],[45,47]]")throw Error("replay");
```
