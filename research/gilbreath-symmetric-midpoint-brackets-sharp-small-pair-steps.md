# The symmetric midpoint bracket reaches the full 210 wheel at four pairs

In the [cap-18 symmetric-bracket construction](https://github.com/eliottcassidy2000/math/blob/7ffb4d6406fbcecec4b2c26a61cbabc8bcb0dcd0/research/ramanujan_gilbreath_exact_midpoint_symmetric_brackets_210.md), keep r symmetric pairs in every gap, with common multiplier step s and gap-dependent starting multiplier a_j. Assume at least seven marked terms in the common flat bulk. The least positive step s compatible with admissibility, and attained by the same finite-complexity prime construction, is exactly
```
number r of pairs      1      2      3      4 or more
minimum common s       1      6     30      210
```
Midpoints can still be forced composite. This does not certify consecutive marked primes or a fixed absolute distance from the midpoint.

## The sharper lower bound uses both sides of the midpoint

At p=3,5,7 the flat bulk forces A=0 in any locally admissible residue assignment: the marked forms on that bulk are consecutive terms of a progression of step 2A. Then B cannot be zero, because the combined marked and midpoint constants cover the entire residue field. At p=2 the midpoint constants themselves have both parities, and all midpoint slopes of A are odd, so again B cannot be zero. If p does not divide s, divide by the progression step in the multiplier coordinate. At a midpoint whose residue is z, the two forbidden positions, in step units, are ±z/(Bs). A run of r multipliers must fit between them **on the same cyclic line**.

- For p=2 the unpaired forbidden class leaves only one choice, so two pairs force 2|s.
- For p=3, the midpoint residues cover every class. Choose z nonzero. The two forbidden positions leave only one choice, so two pairs force 3|s.
- For p=5, x=4 is the only permitted endpoint translation once A=0; the midpoint residues z then include 0,1,3,4. This meets each nonzero opposite pair. Choose z=±Bs; the forbidden positions are then ±1, so the longest admissible run has length two. Three pairs force 5|s.
- For p=7 the midpoint residues cover every class, regardless of the allowed translation. Choose z=±2Bs. The forbidden positions ±2 leave gaps of lengths two and three, so four pairs force 7|s.

The constants used are those of the source packet. Independently, their finite tests are:
```js
const C=[0,0,4,18,34,34,70,70,70,102,130,150,174,190];
const H=C.slice(1).map((x,i)=>(x+C[i])/2);
const mod=(x,p)=>(x%p+p)%p, size=(A,p)=>new Set(A.map(x=>mod(x,p))).size;
for(const p of [2,3,5,7])if(size([...C,...H],p)!==p||size(C,p)===p)throw Error('wheel');
for(const p of [2,3,7])if(size(H,p)!==p)throw Error('midpoint coverage');
if([0,1,2,3,4].filter(x=>C.every(c=>mod(x+c,5))).join()!=='4')throw Error('translation');
if([...new Set(H.map(h=>mod(4+h,5)))].sort().join()!=='0,1,3,4')throw Error('opposite pairs');
```

## Sufficiency

At p=2,3,5,7 use A=0 and B=1, and choose a translation avoiding the marked endpoint zeros. If p|s, choose a_j away from the at most two forbidden residues and the whole run works. If p is odd and does not divide s, any two forbidden points leave a cyclic run of at least (p−1)/2 remaining residues in step units. Each proposed minimal s leaves p undivided only when r≤(p−1)/2; the p=2 case with r=1 is direct. Thus the gap-dependent starting multipliers exist by CRT; use positive representatives modulo 210. At primes p≥11 use A=B=0 and the missing residue of the original union of endpoint and midpoint constants; this is independent of s and r.

Now the forms have distinct linear parts, because the endpoint and midpoint slopes of A have opposite parity, and within a gap the signed positive multipliers are distinct (s>0). Force composite midpoints with auxiliary primes and apply the source's finite-complexity argument in boxes with B/A tending to zero. This gives exactly symmetric prime pairs with the claimed steps. The matching between the two sides matters: a one-sided residue calculation only forces the large wheel once the run fills a whole prime field, whereas the two-sided condition sees both deleted residues at once.
