# Reciprocal Collatz rays have reflected square wheels at every modulus

The [sharp marked square cutoffs 71 and 89](https://github.com/eliottcassidy2000/math/blob/33455d9c53ec328112ce1f9786987ba6f3d89478/research/collatz-marked-pell-sharp-square-cutoffs-71-and-89.md) give paired Pell rays. Their coincidence is structural: the full pass/fail sequences are related by **h↦−h−1**, not just the reported prime tests. This cuts each paired replay to one ray.

## Exact identities

Write a ray as αE^h, with E the marked norm-one stride unit, and write a bar for conjugation in the real quadratic ring. For both reciprocal controls the companion has the form β=εE·bar(α), with ε∈{+1,−1}:

| Control | Field radicand | Fundamental unit used | Marked stride | ε |
|---|---:|---|---|---:|
| Square drop with raw square chord | 290 | 579+34√290 | sixth power | +1 |
| Square drop with square rival sum | 59 | 530+69√59 | sixth power | −1 |

The exact starter coordinates in the linked replay agree with these identities over the integers; no modular orbit assumption is needed. Since bar(E)=E⁻¹, the companion's exponent h is the conjugate of the first ray at exponent −h−1, up to the global sign ε. Both controls test an expression in the **square** of one marked coordinate (after the stated exact divisions). Neither conjugation nor the global sign changes it. Thus the two candidate-square integers are identical under exponent reflection on the two-sided orbit. In particular every modulus yields the reflected allowed exponent set, with the same smallest period. For actual positive rays this is a claim about modular phase schedules; it does not identify their positive starters or equate their increasing integer sequences.

The same identity holds for all five pairs in the length-31 census. The reduced starters are (X,Y) and (X,−Y); the respective marked exponents sum to the stride 214990848. Therefore the marked starting pair differs by E times conjugation. Both marked coordinates enter the added-square expression only through their squares.

## Why the same cutoff works, and how sharpness transfers

On the second reciprocal control, the first ray's joint 3,11,41 requirement is h=13 mod 15. Reflection gives −14=1 mod 15, the second ray's requirement. Its first-ray allowed set modulo 89, {1,4,6,8,11} modulo 15, reflects to {3,6,8,10,13}. Both restrictions fail for exactly the same reason under this permutation. The exact identity is stronger than matching that one table: any collection of moduli is inconsistent for both or for neither. A common exponent witnessing sharpness below a cutoff on one ray reflects to a common witness on the other; one can add a common multiple of the finite bank periods to make the reflected exponent nonnegative. Frozen residues are preserved numerically as well, not just as square classes.

This does not derive the initial cutoff on one representative or extend the bounded-arm Collatz exclusion. It eliminates duplicated phase calculations after the ray pairing is known.

## Exact replay of the new identities

```js
const cases=[
[290n,[579n,34n],[98080023079498n,5759457268275n],[4634258n,272133n],1n],
[59n,[530n,69n],[7686054n,1000639n],[1061200108674n,138156486481n],-1n]];
for(const [D,u,a,b,sgn] of cases){
 const [x,y]=u;if(x*x-D*y*y!==1n)throw Error("norm");
 let [r,s]=[a[0],-a[1]];
 for(let j=0;j<6;j++)[r,s]=[x*r+D*y*s,y*r+x*s];
 if(sgn*r!==b[0]||sgn*s!==b[1])throw Error("exact reciprocal starter");
}
for(const [a,b] of [[85943717,129047131],[15498813,199492035],[91478888,123511960],[22069429,192921419],[185840597,29150251]])
 if(a+b!==214990848)throw Error("length-31 reflected phase");
const v=[1,4,6,8,11].map(h=>(14-h+15)%15).sort((x,y)=>x-y);
if(String(v)!=="3,6,8,10,13"||(14-13)!==1)throw Error("89 clock");
```
