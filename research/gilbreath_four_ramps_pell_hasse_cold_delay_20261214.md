# A Pell choice extends the Hasse construction to four ramps

[Three ramps](https://github.com/eliottcassidy2000/math/blob/246c23028473a15888306f31ab169247797647e3/research/gilbreath_three_quadratic_ramps_hasse_cold_delay_20261214.md) give a first-hot cold delay at least 3B/2−84 for every even cap B≥90. This note gives **2B−4** cold comparisons on an explicit unbounded Pell subsequence of even caps, with first hot half-height 4. The sequence is fully wheel-admissible but is not shown on consecutive primes.

## Pell protects the opposite centers

Write b=h+1 and P=2(b²−1). Use half-gaps
    1,2,…,b ; b−1,…,1 ; 2,…,b ; b−1,…,1 ; 5.
There are 4(b−1) cold comparisons and the last jump in half-units is 4. The full cap is B=2b, for b≥5. The four cold pieces lie in the complete-square images whose two positive centers and two negative centers are
    A=−1/4, C=P−1/4 ; D=P+9/4, E=2P+9/4.
The four opposite-center differences, up to sign and repetitions, are 5/2, (4b²+1)/2, (8b²−3)/2. The first two are never zero at p≡3 mod 4 with p>193. Make the third a norm by taking a Pell solution x²−8b²=−7, since 8b²−3=x²+4. No odd p≡3 mod 4 can divide x²+4. At p≡1 mod 4 any coincident centers have consistent demands. Thus one can merge coincident demands without ever imposing both signs on the same nonzero character.

The Pell equation has seed (1,1). The integral update (x,b)↦(3x+8b,x+3b) preserves the equation and is invertible modulo every integer. Let M be the product of primes p≤193. Choose the period t of the seed modulo M (or the order of the update matrix in GL₂(Z/MZ)). Then each positive multiple of t gives x≡b≡1 mod M, and positive b grow without bound. For these b the four images at any odd p≤193 reduce to the two images of n(n+1) and −n(n+3); the one final offset 2P+12 reduces to 12. All 43 odd primes in that range leave a hole, by the exact replay below. Parity handles 2.

## Large primes via Hasse

For at most three distinct centers use the estimates in the preceding note (at most one final point is appended). For four distinct centers count simultaneous nonsquares by expanding the product of four factors (1−χ) and dividing by 16. The singles vanish and the six pair sums have magnitude 1. Each of the four cubic sums has magnitude ≤2√p by [Hasse](https://geodesic.mathdoc.fr/item/JRAM_1936__175_149968/). The quartic is squarefree, with smooth genus-one model and two points at infinity for its square leading coefficient, so its character sum has magnitude ≤2√p+1. Excluding the four centers costs at most 4/2. The result is at least (p−39−10√p)/16>1 for p≥197. Removing the one final offset leaves a hole at every prime.

## A fifth equal ramp needs a genuine prime in its parameters

Appending a third positive ramp would add center 2P−1/4. Its difference from the first negative center P+9/4 equals (9−4b²)/2. Of the two factors 2b−3 and 2b+3 of 4b²−9, exactly one is 3 mod 4, namely W=2b+3(−1)^b. If W is composite and b≥6, some prime p≡3 mod 4 dividing W satisfies p≤W/3≤b−1. All relevant ramps contain at least p consecutive arguments and give their full images there. Their opposite coincident centers force those two images to fill the entire wheel. Consequently this five-equal-ramp family needs W itself to be prime; this is a necessary condition, not an existence theorem or a universal bound for other families.

The comparison with the randomized archive’s [composite norm graphs and Pell genus](https://github.com/eliottcassidy2000/math/commit/ad10738e2048c49b074d64ca997ad11e496fb463) is operational: mark the integer lift that gives a norm, rather than keeping only the shape of a real branch.

## Small-prime replay

```js
const ps=[], m=(a,p)=>(a%p+p)%p;
for(let p=2;p<197;p++){
 if(ps.some(q=>q*q<=p&&p%q===0))continue;ps.push(p);
 const A=new Set([m(12,p)]);
 for(let n=0;n<p;n++){A.add(m(n*(n+1),p));A.add(m(-n*(n+3),p));}
 if(A.size===p)throw Error("admission failed at "+p);
}
if(ps.length!==44||ps.at(-1)!==193)throw Error("prime loop");
let x=1n,b=1n;
for(let j=0;j<200;j++){
 if(x*x-8n*b*b!==-7n||8n*b*b-3n!==x*x+4n)throw Error("Pell");
 [x,b]=[3n*x+8n*b,x+3n*b];
}
console.log("44 small wheels and the Pell norm identity certified");
```
