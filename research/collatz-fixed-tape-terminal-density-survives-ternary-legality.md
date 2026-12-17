# A fixed tape's terminal 1/6 survives its exact ternary legality mark

For the genuine fixed (32,32) family on any rung k≥7, imposing the **exact integer legality** of a fixed reverse tape either empties a marked terminal cylinder or leaves its dyadic distribution unchanged. Hence the [conditional terminal square fraction 1/6](https://github.com/eliottcassidy2000/math/blob/050b0c0a40044c50b75cbc879a8f59def72b71d9/research/ramanujan-collatz-fixed-reverse-tape-terminal-spill-density.md) holds also after this legality screen whenever the screen is compatible. This concerns a 2-adic square test on genuine positive integer seeds, not whether an endpoint is an ordinary integer square.

## The two registers on one Pell exponent

Use the [fixed-rung Pell parameter](https://github.com/eliottcassidy2000/math/blob/dd221b71e1a1636e5723a316c6a7e9364279335e/research/littlewood-collatz-fixed-pair-penultimate-seam-all-four-genuine-seed-colors.md)
`B(e)=(8·3^20 v_e²+92064214136)/14755320499`,
where uₑ+vₑ√6=(1+√6)U^e and U=5+2√6. Each allowed original integrality exponent class has modulus N=14,755,320,498, with v₂(N)=v₃(N)=1 and e≡1 mod 3. On any such class, both uₑ and vₑ are units at 3: the two possible residues e modulo 6 are 1 and 4. For δ divisible by 6, write U^δ=a+b√6. The unit U^6 has coefficients (470449,192060), so v₃(b)=1+v₃(δ), by cubing and then taking an exponent prime to 3. In the cube the term 3a²b has lower valuation than 6b³. The norm identity gives v₃(a−1)=1+2v₃(b). Thus the change in v is b uₑ+(a−1)vₑ, with the first term strictly dominant, and vₑ'+vₑ is a unit. It follows that
`v₃(B(e')−B(e))=21+v₃(e'−e)`
on each integrality class. In particular, each such class fills its entire B-cylinder modulo 3^22, consistently with the [previous marked projection](https://github.com/eliottcassidy2000/math/blob/b5dfbe1e93754fa23791bde9b5051b7cd79b505b/research/collatz-third-square-join-exclusion-65-marked-prefix.md). Its dyadic register satisfies the known independent identity v₂(B(e')−B(e))=5+v₂(e'−e). At specified finite precisions, the constraints on the extra exponent digits at 2 and 3 can therefore be combined by ordinary CRT *within the original integrality class*. The fixed rung and any additional low dyadic terminal mark do not cost a ternary digit, and a compatible ternary mark costs no dyadic digit.

## Apply the full tape, not a local yes/no proxy

A fixed affine landing can be written x=(3^g/2^j)B−d, with the same statement applying to any prescribed forward itinerary to a marked spill. With L inverse steps and q odd inverses, the endpoint is (2^L x+c)/3^q. Its integrality at 3 is the affine congruence
`2^L·3^g B ≡ 2^j(2^L d−c)  (mod 3^q).`
At the other primes there is no additional denominator in the inverse walk once x is an ordinary integer. If this congruence holds, all intermediate inverse values are also integers: run the affine equations backward from the endpoint; division by 2 preserves 3-adic integrality and every intermediate rational has only powers of 3 in its denominator. The inverse formulas then ensure the declared even or odd type. If compatible, the congruence fixes one class of B modulo 3^max(0,q−g). A finite list of fixed tapes just intersects these cylinders. If it is nonempty, conditioning resizes the seed population by a factor 3^(−max(0,q−g−22)) for one tape (use the strongest exponent for a compatible list), leaving every finite dyadic refinement equidistributed.

On the terminal cylinder the normalized raw square read still has odd slope on the full dyadic disk, so its square fraction is 1/6. Equidistribution here is in marked exponents, equivalently the height-bounded logarithmic seed count: each finite congruence class is an arithmetic progression in the exponent, and the tail error in testing a 2-adic square tends to zero since it is confined to a shrinking zero disk. Any separately imposed finite family of congruences **only at 3** has the same noninterference property. Additional height, freshness, other prime tests or choosing the tape as a function of the seed may change the population and are not included.

### Unit check
```js
let a=1,b=1;const out=[];
for(let e=0;e<6;e++){
 if(e===1||e===4)out.push([a%3,b%3,b*b%9]);
 [a,b]=[(5*a+12*b)%81,(2*a+5*b)%81];
}
if(String(out)!=="2,1,4,1,2,4"||192060%9||192060%27===0||14755320498%9!==3||14755320499%3!==1)throw Error("register constants");
```
