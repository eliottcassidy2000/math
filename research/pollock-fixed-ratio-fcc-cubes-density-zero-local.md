# Fixed-ratio FCC Pollock cubes have a density-zero local supply

[Hadamard's nonpaired Pell families](https://github.com/eliottcassidy2000/math/blob/7ce381bf4831b4dda40b1eade1950582823004b4/research/hadamard-pollock-nonpaired-pell-fcc-outside-affine-atlas.md) prove actual representations at infinitely many roots. How much does allowing **every** separation in one fixed-ratio chart add? For each of its two ratios, the answer is still density zero, even at the level of all local congruences.

With F(x)=(x³−x)/6, retain the pinned fifth index m in the FCC chart and set m=qk, Z=k. Put L=X+Y and r=X−Y. Then the original cubic equation becomes

    (4q³−12q) k² + 20q = 3( (2q+1)L² + (2q−1)r² ).

Here r and L may both vary with k. No bound, sign restriction, fixed norm or fixed Pell orbit is imposed on them in the exclusion below.

## The 3:1 chart

The equation is 7L²+5r²=24k²+20. Mod 5 forces both k and L to be multiples of 5, since L²=2k² there. Mod 7 forces k≡0,3,4: the possible k² residues 0,1,2,4 give r² residues 4,6,1,5. Thus the small wheel retains at most 3/35 of k. At p=23, the binary form on the left is anisotropic (−35 is a nonsquare), whereas 6k²+5 has two simple zeros ±7. For any odd prime p not dividing 70, anisotropy makes the valuation of the left side even: after removing the common factor p from L and r as long as possible, the primitive remaining form is nonzero mod p. Hence at 23 it is impossible to have an odd valuation of 6k²+5.

At a simple two-root prime, exact valuation j≥1 has frequency 2(1−1/p)/p^j over k. Summing odd j gives 2/(p+1). In particular **exactly 1/12** of all k fail this mod-23 power test, independently in each allowed class modulo 35; the combined upper density is at most 11/140, before the remaining primes. For example k=315 passes the 5–7 gates and has (6k²+5)/23=25885 not divisible by 23, so root 945 fails this fixed-ratio chart before any positivity test. This is not a nonrepresentation of 945³ by five tetrahedra.

## Infinitely many independent exclusions

In fact p≡241 mod 840 already supplies enough primes for q=3. At such p, quadratic reciprocity gives (−30/p)=+1 and (−35/p)=−1. The first makes 6k²+5 split with simple roots; the second imposes even valuation of its value as above. Just forbidding valuation exactly one removes 2(p−1) classes of k modulo p². For a finite collection P, the Chinese remainder theorem bounds the upper natural density by

    product over p in P of [1−2(p−1)/p²].

The reciprocal primes in that progression diverge by [Dirichlet's logarithmic density theorem](https://kskedlaya.org/18.785/dirichlet.pdf), so these finite upper densities tend to zero. No uniform estimate in a growing modulus is needed.

More generally take an integer q≥2. Away from the finite bad primes, the target splits iff the character of −5(q²−3) is +1, and the left binary form is anisotropic iff the character of 1−4q² is −1. If 5(q²−3)(4q²−1) is not a square, these are distinct nontrivial quadratic characters, and their two prescribed signs occur in some reduced residue class of their common modulus. The same density-zero proof follows. This covers q=3 and q=5, and even q=2. Any **fixed finite bank** of ratios satisfying the criterion thus has density zero in the natural cube roots m, despite possibly containing infinitely many actual Pollock sums. The unrestricted FCC chart does not require this fixed ratio; neither this obstruction nor the old Pell construction determines the coverage when q or the pinned fifth index can vary with the target.

## Small checks

```js
const S=(a,p)=>Array.from({length:p},(_,x)=>x*x%p).includes((a%p+p)%p);
const roots=(p)=>Array.from({length:p},(_,k)=>k).filter(k=>(6*k*k+5)%p===0);
if(S(-35,23)||roots(23).join()!=="7,16")throw Error("23");
if(S(-35,241)||roots(241).join()!=="21,220")throw Error("241");
let c=0;for(let k=0;k<23*23;k++)if((6*k*k+5)%23===0&&(6*k*k+5)%(23*23)!==0)c++;
if(c!==44||(6*315**2+5)/23!==25885||25885%23===0)throw Error("valuation");
if(7*45**2+5*13**2!==24*25**2+20)throw Error("Pell seed");
```
