# The common Collatz suffix has an exact cutoff after the spill

Keep one fixed rung k≥7 of the marked (32,32) family, the same final inverse suffix, and the guards at landings 4, 5, and 3k−2. Write Z=9^k m with m≡1 mod 8. The [two-spill result](https://github.com/eliottcassidy2000/math/blob/12281627c5a5ee2d37bf919ba081f9a59b55422b/research/collatz-fixed-rung-common-suffix-through-two-spill-landings.md) gives two disjoint choices: guard the first spill or guard the second. Here is the exact effect of adding the consecutive forward landings after both spills:

| Retained spill guard | Add the first post-spill landing at 3k+3 | Also add the next at 3k+4 | Also add 3k+5 |
|---|---|---|---|
| First | 7 classes of Z mod 1024 | exactly Z≡241 mod 256 | impossible |
| Second | exactly Z≡105 mod 128 | impossible | impossible |

The successful longest runs use just a seven-move common suffix, with y≡43 or 11 mod 128 respectively. The exact marked seed proportions attaining these longest runs at a fixed rung are 1/32 and 1/16. The [dyadic isometry on the actual Pell rays](https://github.com/eliottcassidy2000/math/blob/d9f68efc5334969a7cbf258a70c0607bd4e81e3e/research/collatz-fixed-rung-full-dyadic-seam-refinements-on-pell-rays.md) supplies every indicated seed residue; it does not make the guarded rivals integer squares or prove they exist.

## Proof on the same rung and suffix

After k repeats of 110 the landing is Z−5, which has valuation 2. The spill landings are (Z−5)/2 and (Z−5)/4. The next move is odd and gives H=(3Z−11)/8. A common suffix of length b fixes its normalized carry y mod 2^b independently of the older carry, and the source-plus-landing read at Y is y+Y mod 2^b. The early and penultimate guards force
```
y≡11 mod 32,    y≡23−4Z/3 mod 128.
```
As usual, division by odd integers is dyadic.

**First spill.** Its guard requires Z≡1 mod 16, so H is odd. The H-read is (519−23Z)/24 mod 128. As Z runs through its 64 classes mod 1024 this visits all the even residues once. The seven classes for which that read can be square are
```
Z = 241, 273, 401, 497, 753, 913, 1009 mod 1024.
```
The zero class of the H-read can be refined to a square by using eleven common moves; the other classes need at most nine, as in the spill square test. Now the next forward landing is J=(9Z−25)/16. Its raw read is odd in these seven classes. It is 1 mod 8 on just 241, 497, 753, 1009, equivalent to Z≡241 mod 256. There y≡43 mod 128, and H-read has valuation 2 and odd part 1 mod 8, so seven moves suffice. J is then 6 mod 16. The next move is even; its raw read is y+J/2≡6 mod 8, which is impossible.

**Second spill.** Its seven classes from the spill ledger all have Z≡9 mod 16, so H is even. The H-read is odd and passes iff Z≡41 mod 64. This retains 105,233,361,489 mod 512, equivalently Z≡105 mod 128. In all four, y≡11 mod 128, and the second-spill raw read has valuation 2 and odd part 1 mod 8. Seven moves suffice. The next forward move halves H; H/2≡3 mod 8 on the retained classes, so its raw read is 6 mod 8 and fails.

The archive distinction is between [keeping the same rung and suffix](https://github.com/eliottcassidy2000/math/blob/10fc99ca7ea99a826966c6b1a74dd09ff8005f16/research/heraclitus-collatz-common-suffix-fixed-rung-dyadic-boundary.md), [retaining a common address](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/landing-cylinder-overlap-and-joint-square-conic.md), and [preserving labels under a lift](https://github.com/eliottcassidy2000/math/blob/dd3c16c0e1c1d05a1fa292fef8b79d6814be5f75/research/collatz-8191-square-sharp-degree312-three-digit-lift.md). The two impossible residues already appear at the read level, not as assumptions about a full inverse path.

```js
const mod=(x,p)=>(x%p+p)%p;
const Q=new Set(Array.from({length:128},(_,i)=>i*i%128));
const Y=z=>mod(23-4*43*(z%32),128);
const F=[],J=[],G=[];
for(let z=1;z<1024;z+=16){
 const y=Y(z),h=(3*z-11)/8,j=(9*z-25)/16;
 if(!Q.has(mod(y+h,128)))continue;F.push(z);
 if(mod(y+j,8)===1){J.push(z);if(y!==43||j%16!==6||mod(y+j/2,8)!==6)throw Error("first");}
}
for(let z=1;z<512;z+=8){
 const y=Y(z),s=(z-5)/4,h=(3*z-11)/8;
 if(Q.has(mod(y+s,128))&&mod(y+h,8)===1){G.push(z);if(y!==11||mod(y+h/2,8)!==6)throw Error("second");}
}
if(F.join()!=="241,273,401,497,753,913,1009"||J.join()!=="241,497,753,1009"||G.join()!=="105,233,361,489")throw Error("ledger");
```
