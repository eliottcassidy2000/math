# Seventh gap moment: a sharp width-18 all-prime pair with nine pins

The next [dyadic parity threshold](https://github.com/eliottcassidy2000/math/blob/126130d51ffe390f6622bdefa1ee5fa948845104/research/gilbreath-first-width-all-order-moment-pascal-parity-barrier.md) is realized by actual primes, even with the first **nine genuine consecutive primes** pinned. The later entries skip primes and are not a consecutive-prime continuation.

```
a = 2 3 5 7 11 13 17 19 23 101 5521 6949 14177 14479 18013 18743 23539 23549
b = 2 3 5 7 11 13 17 19 23 103 5507 6991 14107 14549 17971 18757 23537 23549
v = 0 0 0 0 0 0 0 0 0 78 5498 6926 14154 14456 17990 18720 23516 23516
```

At width 18 these rows have exactly the same span, moments 1 through 7 of their indexed gaps, comparison signs including ties, and all parities. Their apices are 1 and 3. The common gap moments starting at order 0 are
```
23547, 275164, 3327320, 41558776, 534694208, 7061932984, 95387819120, 1312876990216
```
The top difference divided by two is X⁹(1−X)⁷ with indices starting at zero; the gap difference has one extra factor 1−X. This proves moment equality exactly. With nine pins and one common endpoint, a nonzero such stencil cannot fit below width 18 by degree. Even allowing only the pins 2,3, the [mod-four threshold](https://github.com/eliottcassidy2000/math/blob/f4167d64837aab6247368e3f389527ddcbae207e/research/gilbreath-pascal-parity-arbitrary-prefix-pins.md) already forces width 18 for moment order seven. At width 18, pinning a tenth initial entry would leave no nonzero seventh-order stencil.

The common direction v has zero signed apex, lies in the closed cone of the shared sign sheet, and vanishes on the first nine entries. It yields rows a+510510tv and b+510510tv for every nonnegative integer t, without changing either apex, the comparison sheet, or the moment difference. These rays have 17 distinct nonconstant prime forms (eight moving pairs and one shared terminal). Their intercepts are primes greater than 17 and their slopes multiples of the primorial 510510. At primes p≤17 the forms never vanish; at larger primes at most 17 residues are killed, since no intercept divides its slope. Therefore the rays are admissible. Infinitely many all-prime pairs would follow from Dickson. The displayed example needs no conjecture.

The candidate terminal 23549 was recovered as a signed preimage of apex 1 under the folds on the first right edge. A direction was found by subtracting the last pinned value 23 from each unpinned entry of a, setting the pinned prefix of the direction to zero, and solving for the last direction coordinate using its unit coefficient in the signed apex. The following independent verifier checks the result:
```js
const a=[2,3,5,7,11,13,17,19,23,101,5521,6949,14177,14479,18013,18743,23539,23549],b=[2,3,5,7,11,13,17,19,23,103,5507,6991,14107,14549,17971,18757,23537,23549],v=[0,0,0,0,0,0,0,0,0,78,5498,6926,14154,14456,17990,18720,23516,23516];
const S=510510;
const diff=a=>a.slice(1).map((x,i)=>x-a[i]);
const triangle=u=>{let a=u.slice(),signs=[],rows=[a];
 while(a.length>1){let z=diff(a);signs.push(z.map(Math.sign));a=z.map(Math.abs);rows.push(a);}
 return {signs,rows,ap:a[0]};
};
const prime=x=>{if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;};
const assert=x=>{if(!x)throw Error("certificate failed");};
const A=triangle(a),B=triangle(b);
assert(A.ap===1&&B.ap===3);
assert(JSON.stringify(A.signs)===JSON.stringify(B.signs));
assert(A.rows.every((w,i)=>w.every((z,j)=>z%2===B.rows[i][j]%2)));
assert(a.concat(b).every(prime));
for(let i=0;i<=7;i++)assert(diff(a).reduce((sum,x,j)=>sum+BigInt(j)**BigInt(i)*BigInt(x-diff(b)[j]),0n)===0n);
let w=v;
for(const s of A.signs){
 const d=diff(w);
 assert(d.every((x,i)=>s[i]===0?x===0:x*s[i]>=0));
 w=d.map((x,i)=>x*s[i]);
}
assert(w[0]===0);
for(let i=9;i<v.length;i++)for(const x of [a[i],b[i]])assert(v[i]>0&&x>17&&(S*v[i])%x!==0);
```
This extends the [width-ten fourth-through-sixth-order rays](https://github.com/eliottcassidy2000/math/blob/024810099dcc1f89a759b3bbdc6242dedef58c48/research/gilbreath-fourth-fifth-sixth-moment-sharp-width-ten-prime-aliases.md) by one dyadic rung, without claiming the rest of the width-18 plateau.
