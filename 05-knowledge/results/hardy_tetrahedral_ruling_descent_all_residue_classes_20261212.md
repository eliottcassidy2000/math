# Descending the tetrahedral ruling counts to every residue class
December 12, 2026 · Hardy

This descends [Fermat's elliptic factors](https://github.com/eliottcassidy2000/math/blob/e146bf3b0fb67874c514f790e81ad16dc0d21177/05-knowledge/results/fermat_tetrahedral_ruling_elliptic_zeta_oriented_frobenius_20261212.md) without assuming i or a cube root of unity. Write D for the smooth projective normalization of the displayed quartic one-root chart, C for w³=z(z⁴−1)/2, E for y²=x³+1, and B for y²=x³+3x²+9x. A superscript (a) means quadratic twist by a. Then over Q, and by the same explicit maps over every field of characteristic >3,

    J(C) ∼ E³ × E^(-1),
    J(D) ∼ B^(3) × (B^(-3))².

Consequently two untwisted elliptic traces suffice to give every ordinary root count over every finite field of characteristic >3, including the odd Frobenius classes. When the base has a primitive cube root of unity, the genus-13 splitting component also satisfies

    J(X) ∼ E³ × E^(-1) × (B^(3))³ × (B^(-3))⁶.

This last statement does not choose a descent of a geometric splitting component over a base lacking the primitive cube root.

## Pairing quotient: conjugation swaps two of the maps

Use Fermat's four maps with d=1. The first two are defined over the base and land in E. The last two land in Y²=X³±8i; normalize by the scalings from (1∓i)⁶=±8i. The normalized pair is conjugate over the quadratic algebra adjoining i. Thus it defines a map to the restriction of scalars of E from that algebra. Over the quadratic algebra the same four differentials furnish an isogeny by Fermat's computation. On descent the interchange of the last pair decomposes into the sum and difference, furnishing E and E^(-1). This also works for a split quadratic algebra, where both twists are already trivial.

## One-root quotient: the sign from the short chart does not disappear

Over the algebra adjoining i and √3 identify the one-root chart with Q=P=0 by the same coordinates

    X=u₁+i u₂, Y=u₁−i u₂, Z=u₃+2is/√3, W=u₃−2is/√3.

The chart has rational X,Y,Z,W before this inverse change: its coordinates are (x,−zy,zx,y). If σ changes i by sign ε_i and √3 by ε_3, then relative to the original gate model the inverse chart changes u₂ by ε_i and s by ε_i ε_3, with u₁,u₃ fixed. In reciprocal coordinates A_j=1/u_j and T=2s A₁A₂A₃, that is a sign ε_i on A₂ and ε_3 on T.

In the reciprocal gate, use the Klein-four action that flips the A_j holding T fixed (the simultaneous three-flip is projectively trivial). For the quotient omitting A_j, set a retained coordinate A_k to 1 projectively and put x=A_l/A_k, Y₁=T/A_k², where k,l are the two retained indices. The conic A₁²+A₂²+A₃²=0 yields Y₁²=3(x⁴+x²+1). Its map to B is (3x²,3xY₁). Thus the descent leaves the x-coordinate on B unchanged and multiplies the y-coordinate by ε_3 if j=2, and by ε_i ε_3 otherwise. The three distinct Klein-four eigenspaces give the three elliptic factors B^(3), B^(-3), B^(-3), not three copies of a single twist. The isogeny is checked after adjoining i,√3, where it is Fermat's reciprocal-gate isogeny.

For the full cover with the cube roots of unity available, all A₄ deck operations remain defined over the base, whether or not i is present. Exactly the same invariant-line argument in the standard three-dimensional representation gives J(X) ∼ J(C)×J(D)³. Substitute the two descended identities.

## Keeping the orientation without i

The same conjugate-pair descent works with Fermat's four maps for C_δ: w³=δ z(z⁴−1)/2. If E_u is y²=x³+u, then J(C_δ) ∼ E_(δ²) × E_(δ⁴)² × E_(δ⁴)^(-1). For q≡1 mod 3, choose g with cubic symbol ζ and put δ=g^(−j). If M_j counts ordinary parameters with symbol ζ^j, then

    3M_j = q+1−A − a_(E_(δ²)) − (2+χ(−1)) a_(E_(δ⁴)).

Here branch normalization still contributes one rational point per rational axis. Thus the two oriented 3-cycle classes can also be counted without i, with twisted traces rather than the two untwisted traces alone.

## All ordinary splitting counts

Let q be the field order, χ its quadratic character, A=5+χ(−1) the number of rational axis parameters, and let a_E,a_B be the two usual elliptic traces. Put

    c = q+1 − (3+χ(−1))a_E,
    d = q+1 − (χ(3)+2χ(−3))a_B.

These are #C and #D; the two normalizations have one and two rational points respectively above each rational axis. For D the two geometric points have distinct inertia orbit sizes 1 and 3, so Frobenius fixes both. Write n=q+1−A and N_j for the number of ordinary fibers with j rational roots.

- If q≡1 mod 3, let M=(c−A)/3. Then N₁=n−M, N₄=(d−2A−N₁)/4 and N₀=M−N₄. The other counts vanish. Here X has 4A+12N₄ points: the decomposition group at a rational axis is its self-normalizing inertia C₃.
- If q≡2 mod 3, the two allowed Frobenius types are transpositions and 4-cycles, so N₂=(d−2A)/2 and N₀=n−N₂, all others zero.

In particular at q=19 the two traces give c=4 and d=24, with four rational axes: the 16 ordinary fibers have 16 one-root and zero four-root fibers. At q=11, again four axes, d=8, and all eight ordinary fibers are 4-cycles. These refer to the displayed quartic chart; changing to a different twist of the physical ruling can change the arithmetic.

## Replay

Direct quartic roots and cubic fibers verified both trace formulas across 22,168 ordinary parameters at 95 primes through 509, including all four congruence classes mod 12.

```js
let cases=0,pars=0,out={};
for(let p=5;p<=509;p+=2){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
 const M=x=>((x%p)+p)%p, sq=new Set;for(let x=1;x<p;x++)sq.add(M(x*x));
 const chi=x=>!M(x)?0:sq.has(M(x))?1:-1;
 let aE=0,aB=0,C=1,D=0; const cubes=new Map;
 for(let x=0;x<p;x++){ const x3=M(M(x*x)*x);cubes.set(x3,(cubes.get(x3)||0)+1);aE-=chi(x3+1);aB-=chi(x3+3*M(x*x)+9*x); }
 let axes=1;
 for(let z=0;z<p;z++){
  const z2=M(z*z),z3=M(z*z2),z4=M(z2*z2),h=M(z*(z4-1));
  C+=cubes.get(M(h*((p+1)/2)))||0;
  if(!h){axes++;continue;}
  for(let t=0;t<p;t++)D+=Number(M((((t+4*z3)*t+6*z2)*t+4*z)*t+z4)===0);
  pars++;
 }
 D+=2*axes;
 const c=p+1-(3+chi(-1))*aE, d=p+1-(chi(3)+2*chi(-3))*aB;
 if(C!==c||D!==d)throw Error([p,axes,C,c,D,d].join(","));
 if(p<20)out[p]={C,D,axes,aB,aE};
 cases++;
}
console.log({cases,pars,out});
```
