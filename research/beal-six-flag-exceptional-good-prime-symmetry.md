# Exactly one good prime creates new symmetries of the six Beal flags

The [integral symmetry calculation](https://github.com/eliottcassidy2000/math/blob/a6f779cceab7d07b4d1b2d8d0f5135b11efb3465/research/beal-six-flag-integral-symmetry-and-twelve-cover-monodromy.md) explains the ramified obstruction at 3. There is a different exceptional phenomenon at 5: **for good primes p≥5 the flags have exactly their original twelve projective symmetries, except at p=5 where all 120 elements of PGL₂(F₅) act**. The twelve are still exactly the maps respecting the two-triangle partition, so the extra symmetries appear only if the marks are forgotten.

Proof (uncolored statement, exact finite certificate). The primitive integer rows are (0,1),(1,−1),(1,0),(2,−1),(1,1),(1,−2). At every p≥5 pairwise determinants are units. Thus any permutation of the six flags determines a unique candidate projectivity from the first three images, and it survives iff each of three integer determinant residuals vanishes modulo p. The formula and exhaustive histogram for the gcd of the residuals are below. There are 12 zeros and the only nonzero gcds supported on a good prime are 108 copies of 5. Hence no extra good-prime symmetry exists except at 5. Conceptually at 5 the flags are all of P¹(F₅), and a projectivity is uniquely determined by an ordered triple of distinct images; the count is 6·5·4=120. Color-preserving maps are indeed six at 5, by the same uniqueness and the six available permutations of the short flags; color-preserving *or swapping whole triangles* gives twelve. Thus the *extra 108* necessarily break the partition.

There is also a reduction-kernel contrast. At 2 the characteristic-zero group of twelve maps onto S₃ on the three reduced directions: R has order three and S acts as a transposition. The kernel has order two. In the ramified good-integral chart at 3 of the cited note, the generators reduce to z↦−1/z and z↦−z. They are independent commuting involutions in PGL₂(F₃), so the reduction image is Klein four and the kernel has order three. These are reductions of the *original symmetry group*, not full automorphism counts for the special marked configuration.

```js

const V=[[0,1],[1,-1],[1,0],[2,-1],[1,1],[1,-2]];
const det=([a,b],[c,d])=>a*d-b*c, mul=([a,b],t)=>[a*t,b*t], plus=([a,b],[c,d])=>[a+c,b+d];
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function* perm(a){if(!a.length)yield [];else for(let i=0;i<a.length;i++)for(const p of perm(a.filter((_,j)=>i!==j)))yield [a[i],...p];}
const histogram={};
for(const p of perm([0,1,2,3,4,5])){
 const [a,b,c]=V,[d,e,f]=p.slice(0,3).map(i=>V[i]);
 const J=det(c,b),K=det(a,c), l=det(f,e)*K, r=det(d,f)*J;
 let h=0;
 for(let i=3;i<6;i++)h=gcd(h,det(plus(mul(d,l*det(V[i],b)),mul(e,r*det(a,V[i]))),V[p[i]]));
 histogram[h]=(histogram[h]??0)+1;
}

if(JSON.stringify(histogram)!=='{"0":12,"1":504,"3":30,"4":36,"5":108,"9":30}')throw Error(JSON.stringify(histogram));
```

This is another reason to retain the actual flag colors next to the residue view. The extra 108 finite symmetries are not extra integral projective symmetries of the fixed six flags, and nothing here changes the preprint's height inequalities.
