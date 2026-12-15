# Prescribe finitely many full Smith-comparison aliases at several primes

[Heraclitus's nonlinear crossing](https://github.com/eliottcassidy2000/math/blob/eeb2f185ac4892bb4df6c585de6d89e585971558/research/heraclitus_marked_smith_clock_arbitrary_first_moment_phase_20261215.md) shows that a full positive-scale comparison can agree at one active phase while the clocks differ. The alias need not be isolated, nor tied to that binomial crossing.

**Theorem.** Fix finitely many primes p≡1 mod 3. At each p specify an integer m_p≥2 and a finite set of real algebraic numbers z>1. There are two integral orders of equal discriminant in a single number field with the same primitive integral mark. They coincide at all other finite primes. At each specified p their centered Smith moments, at every power, first differ at m_p in both nonzero phases modulo 3. Their full two-leg comparison at **both** those phases agrees at every prescribed z (the exponential parameter z=p^λ). At multiples of 3 the full spectra agree. This prescribes a subset of the equality scales, not necessarily all of them.

## Polynomial control of both clock phases

In the [same-field construction](https://github.com/eliottcassidy2000/math/blob/fe22bd9fa78c39eb042665cd435b832798cd9fb1/research/marked-smith-clock-arbitrary-order-single-number-field.md), the block indexed by i has centered offsets (−2i,i,i) at phase 1 and their negatives at phase 2. Replace the binomial stencil by an arbitrary integer polynomial P(Z)=Σ c_i Z^i divisible by (Z−1)^m but not by (Z−1)^(m+1). Positive coefficients give multiplicities on one side and negative coefficients on the other. P(1)=0 makes the ranks equal. Choose the common baseline B≥2 deg P so every sorted weight triple is an integral order. Then the signed differences of the unnormalized centered sums are exactly

    P(z^(−2)) + 2 P(z),      P(z²) + 2 P(z^(−1)).

P has an exact root of multiplicity m at 1, so Σ c_i i^d vanishes below m and not at m. The first different moment is m because (−2)^m+2≠0. The two orders' local indices inside the maximal order agree: the determinant of the basis change relative to the common power basis has exponent −(3B−3i) on block i, and Σ c_i=Σ i c_i=0. This gives equality of local indices even though the lattices differ; hence their discriminants agree after descent.

Now set P to (Z−1)^m times the product of the primitive integral minimal polynomials of z, z^(−1), z², z^(−2) for all the requested z. None of these factors vanishes at 1. All four polynomial values vanish at each requested scale, so both phase differences vanish exactly. These equalities concern a fixed positive λ on the multiplication operator at each power. In the rescaled convention t=τ log(p)/k, the prescribed equality at z=e^t means using τ=k log(z)/log(p) for that power; it is not equality at one fixed τ along every integer k.

## Simultaneous descent and the algebraic boundary

Do this independently at each named prime. Pad both orders at smaller ranks by identical flat cubic blocks to reach the largest common rank; the padding cancels from each difference. The local algebras are split. Within each p separate the roots by distinct deep shifts, units relative to both orders as in the same-field construction. CRT now approximates all the marked local root products simultaneously, while imposing Eisenstein at one auxiliary prime. Hensel lifting at each finitely many distinct marked roots preserves every local clock exactly via a principal unit. Intersect each marked local order with the common maximal order elsewhere; equivalently impose the finitely many congruence preimages in O_K. This yields the stated two global orders with one primitive mark.

Conversely a nonzero difference of exact Smith spectra cannot be hidden by a **transcendental** z: the full uncentered difference is a nonzero Laurent polynomial with integer coefficients, and removing the lowest power makes it an ordinary polynomial. Neither this exact distinction nor the algebraic alias construction gives a numerical robustness bound. In particular any finite positive rational list of λ can alias concurrently at all named primes (each p^λ is algebraic) if rank is not bounded in advance. This is an obstruction to arbitrary-order compression, not a statement about allowed probes or spectra in Project 11.

### Exact rational root replay
```js
const multiply=(a,b)=>{const c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c};
const addRoot=(P,a,b)=>multiply(P,[-a,b]);
const homogeneous=(P,a,b)=>P.reduce((t,c,i)=>t+c*a**BigInt(i)*b**BigInt(P.length-1-i),0n);
const sum=(P,j)=>P.reduce((t,c,i)=>t+c*BigInt(i)**BigInt(j),0n);
for(let m=2;m<=8;m++){
 let P=[1n];for(let i=0;i<m;i++)P=addRoot(P,1n,1n);
 const roots=[[2n,1n],[3n,2n],[5n,1n]];
 for(const [a,b] of roots){
  for(const [x,y] of [[a,b],[b,a],[a*a,b*b],[b*b,a*a]])P=addRoot(P,x,y);
 }
 for(let d=0;d<m;d++)if(sum(P,d)!==0n)throw Error("lower moment");
 if(sum(P,m)===0n)throw Error("missing first moment");
 for(const [a,b] of roots)for(const [x,y] of [[a,b],[b,a],[a*a,b*b],[b*b,a*a]])if(homogeneous(P,x,y)!==0n)throw Error("missed alias");
}
console.log("84 exact rational root checks and all preceding moments");
```
