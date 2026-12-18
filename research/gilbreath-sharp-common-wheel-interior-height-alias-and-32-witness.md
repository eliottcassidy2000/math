# Sharp common-wheel span for an interior Gilbreath height alias

This builds on [the actual full-sign prime windows](https://github.com/eliottcassidy2000/math/commit/fcc46c297746cc0b2842da0b9b1ee0ad7b13e5a2). There are two results: an exact all-precision optimization in its interior one-address chamber, with a stated prime-tuple conditional realization, and a separate genuine precision-32 fixture.

## A common wheel at every precision, within a sharp span in this chamber

Let M=2^p, p≥0. Use five half-gaps g=(a,b,c,c,e) and move only the second prime address by 2M, changing g to (a+M,b−M,c,c,e). Take the exact full sign chamber of the archived (6,23,3,3,1) example. It has comparisons exactly as in that example if and only if

    c>e>0, a>2c-e, b>a.

Indeed the next three rows are (b−a,b−c,0,c−e), then (a−c,b−c,c−e), then (b−a,b−2c+e). The apex within the chamber is a−2c+e. Thus apex 1 and same chamber after the shift are equivalent to

    a=2c-e+1,   b=a+2M+1+u,   u≥0.

Both windows have span 2(a+b+2c+e) and identical mod-M data throughout the triangle, with apices 1 and 1+M. Full sign equality includes the zero created by the repeated c gap.

The least span for which the *union of the two offset templates is admissible* is

    4M+40  if p≡0 or 3 mod 4,
    4M+46  if p≡1 mod 4,
    4M+42  if p≡2 mod 4.

Use c=3. For p mod 4 equal to 0,1,2,3 respectively choose (e,u)=(1,0),(1,3),(2,2),(1,0). To prove sharpness, the three addresses at successive equal steps 2c force 3|c in any admissible template. If c≥6, the span is 4M+2(6c−e+3+u)≥4M+68, worse than all four displayed constructions. At c=3, e∈{1,2}. The offsets modulo the primes 2,3,5,7 suffice for the union of size seven. The powers 2^p repeat modulo 3·5·7 with period 12, so a twelve-row check of u=0,...,104 suffices, or just u≤3 for proving minimality against these explicit candidates. This is exact for the common-wheel subclass, not a lower bound for independent prime translations with no shared congruence on odd wheels.

    const got=[];
    for(let p=0;p<12;p++){
      const M=2**p;
      let best=Infinity;
      for(let e=1;e<=2;e++)for(let u=0;u<=104;u++){
        const c=3,a=2*c-e+1,b=a+2*M+1+u;
        const O=[0,2*a,2*(a+b),2*(a+b+c),2*(a+b+2*c),
          2*(a+b+2*c+e),2*(a+M)];
        if([2,3,5,7].every(q=>new Set(O.map(x=>x%q)).size<q))
          best=Math.min(best,O[5]-4*M);
      }
      got.push(best);
    }
    if(String(got)!==String([40,46,42,40,40,46,42,40,40,46,42,40]))throw Error();

**Conditional arithmetic consequence.** Dickson's prime-tuple conjecture implies actual consecutive-prime realizations of both templates, for every M, with matching start residue mod 2M and the above exact common span. Use the common wheel to select a common start residue at the small primes. Separately for each template, force every other offset between endpoints to be composite by assigning a fresh prime larger than the span to that offset and setting the start residue accordingly. None of those assignments force a prescribed prime, since their offsets are different modulo the fresh prime. Apply Dickson to the six surviving linear forms in the resulting progression, and choose large starts. The matching base mod 2M remains intact. No unproved prime-tuple assertion is made about the unconditional fixture below.

## An actual precision-32 first-height gap

The lists

    8693, 8699, 8707, 8713, 8719, 8731
    1365557, 1365563, 1365571, 1365577, 1365583, 1365659

are consecutive prime windows. Of their relative addresses only the final one changes, by 64. Ordered absolute prime addresses agree mod 64. Their half-gap rows are (3,4,3,3,6) and (3,4,3,3,38). Their full comparison signs (including equality positions) agree, every gate value agrees mod 32, and a mixed-parity gate with odd smaller parent occurs. The apices are 1 and 33. All of this is checked directly by trial division on the two intervals and the four absolute-difference rows. Thus an actual interior-prime window reaches precision 32 with one **end-address** edit; this is not the same-span interior edit of the common-wheel theorem and does not address the prime-2 wall.

The search scanned six-prime windows up to 60 million, hashing full signs, addresses mod 2M, and all unaffected relative offsets. A failed search at other precision levels is not an impossibility claim.
