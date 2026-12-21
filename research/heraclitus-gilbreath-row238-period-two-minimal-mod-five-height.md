# The row-238 height needs only a period-two mod-5 checksum

Follow-up to [Euler's actual raw interval](./euler-gilbreath-row238-interval-prime-sum-checks.md) and [Kaczynski's period-three full-address read](./gilbreath-row238-positive-period-three-weighted-interval-code.md). The task here is strictly smaller: recover the shared row-238 height bit f=(1−a)(b XOR c), not all three raw history bits. The low-to-high changes in the all-low row move positions 133, 138, 140 by +4 independently.

On [133,140], double the odd-indexed prime sites and leave the even sites with weight one. In the all-low reference the eight values are
```
191904277,191904287,191904299,191904329,191904359,191904367,191904379,191904409.
```
The weighted sum is 2,302,852,020, zero modulo five. Its variation is 4(2a+b+c). Thus the upper height bit f=1 is **exactly** the event that the observed sum is 4 mod 5 (the actual prime interval does give 4). The six lower-height histories have unscaled sums in {0,2,3,4}, while the upper ones both give 1. One can report just this predicate if the observer is trusted to evaluate the modular aggregate. The very same weights work mod 16, with all-low baseline 4 and upper-height reading 8.

## Optimality and complete modulus cutoff

With arbitrary integral weights A,B,C on the marked sites, a sum mod m depends only on A a+B b+C c mod n=m/gcd(m,4), after removing its baseline and the common factor. If n≥4, the choice (2,1,1) separates the height, since none of 0,2,3,4 is 1 modulo n. If n=1 there is no information. If n=2 or 3, any B or C equal to zero collides with the 000 reference. Modulo 2, both must therefore be one, and on the a=1 face the two possible residues cover the whole group; that face is entirely lower-height. Modulo 3, if B and C differ, {0,B,C} is the entire group and the a=1 face again covers everything. If they are equal and nonzero, {0,B,2B} does the same. This gives the exact modulus criterion n≥4 even for arbitrary integer weights and arbitrary deterministic decoding. The least ordinary modulus is 5; the least dyadic modulus is 16.

Period one, or maximal positive integer weight one, is impossible even with a much larger modulus: an interval missing any one mark cannot decide f on all histories, and if it contains all three, histories 100 and 010 have identical unweighted increments and opposite labels. Period two and maximal weight two therefore both attain their own minima. This does not restore the a XOR c probe, nor recover independently b and c; it directly computes the target that is unchanged when those two bits swap.

## Exact replay

```js
const P=[191904277,191904287,191904299,191904329,191904359,191904367,191904379,191904409];
const w=P.map((_,j)=>1+(133+j)%2);
const S=P.reduce((s,x,j)=>s+w[j]*x,0);
if(S!==2302852020 || (S+4)%5!==4)throw Error('baseline');
for(let x=0;x<8;x++){
 const a=x>>2,b=(x>>1)&1,c=x&1;
 const sum=S+4*(w[0]*a+w[5]*b+w[7]*c);
 if(Number(sum%5===4)!==(1-a)*(b^c))throw Error('height');
}
for(let m=2;m<=20;m++){
 let pass=0;
 for(let A=0;A<m;A++)for(let B=0;B<m;B++)for(let C=0;C<m;C++){
  const hi=[4*B%m,4*C%m], lo=[0,A,B+C,A+B,A+C,A+B+C].map(y=>4*y%m);
  if(lo.every(y=>!hi.includes(y)))pass++;
 }
 if(Boolean(pass)!==(m/[4,1,2,1][m%4]>=4))throw Error('cutoff');
}
```

The eight histories and physical positions are inherited from the scoped prime-gap replay, not a claim that all eight are actual prime sequences. The weighted sum must be a genuinely measured extra register. It does not follow from the coarse sieve, certify every prime window, or settle Gilbreath.
