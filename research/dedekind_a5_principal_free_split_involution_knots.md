# A5 relative Dedekind RH from split-minus-involution knots

The [17-label positive A5 test](dedekind_a5_seventeen_label_arama_brauer_register.md) keeps the principal zeta factor. There is also an exact **principal-free** test with only two nonzero Frobenius weights and only one positive class. It uses induced one-dimensional characters, whose relevant L-functions are Hecke L-functions; it makes no assumption on irreducible Artin holomorphy.

Let L/Q have Galois group A5. For good rational primes, let θ₁(x) sum log p over completely split primes and θ₂(x) over Frobenius double transpositions. Then the following are equivalent:

1. Every nontrivial zero of the entire quotient Q=ζ_L/ζ_Q is on the critical line.
2. For some C, at every sufficiently large completely split prime P,

       15 θ₁(P) − θ₂(P) ≥ −C sqrt(P) log²(2P).

There is no P main term. This is a relative criterion, **not** a test for ζ_Q or a proof of the inequality.

## Entire packets and two exact identities

Write ρ3,ρ3′,ρ4,ρ5 for the irreducible characters by degree, and use U=ρ3+ρ3′, V=ρ4, W=ρ5. Take S3 and D5 to be the normalizers of the cyclic subgroups of order 3 and 5 respectively. Use the same letters for Artin L-functions when inside L-function identities. Define the actual representations

    H = Ind_(S3)^G sign = U+V,
    W = Ind_(A4)^G ψ,  ψ a nontrivial cubic character of A4/V4,
    U = Ind_(D5)^G sign,
    I = Ind_(C5)^G (sum of the four nontrivial linear chars) = 2U+4V+4W.

To see the identifications without assuming holomorphy of V, the class-value rows at orders 1,2,3,5,5 are U=(6,−2,0,1,1), V=(4,0,1,−1,−1), W=(5,1,−1,0,0). For example Ind_(A4) ψ uses the three involutions in the kernel and the four cycles in each nontrivial cubic class; the induced row is exactly W. The other two sign inductions follow by the same class sums. For I, subtract the trivial C5 induction from induction of the regular C5 representation; its character equality is exact. All four named packets H,W,U,I are entire because each is a product of nontrivial induced linear L-functions. This is the standard Hecke case of Artin formalism. The general relation framework is discussed in [Bartel–Dokchitser](https://ems.press/journals/jems/articles/12387).

In Artin L-functions,

    Q = I · U · W,       (H W)^4 = I · U².

The first identity is Reg−1=(2U+4V+4W)+U+W; the second follows by comparing multiplicities. Crucially each identity is between products of entire functions. Therefore the union of off-line zeros of H and W is exactly the off-line zero set of Q: if H and W have none, I and U have none by the second identity, and conversely use the first identity and then the second. The packet HW also equals ζ_(L^C5) ζ_(L^A4)/ζ_Q² by the character table. Unlike a bare quotient argument, the inductions prove it has no poles.

## The one-sided argument needs only split knots

The sum H+W has values (15,−1,0,0,0), whose mean is zero. Its weighted prime series is the logarithmic derivative of HW, up to a correction holomorphic for Re(s)>1/2 as in [Shannon's Frobenius criterion](https://github.com/eliottcassidy2000/math/blob/1c5986de470592950b8f70a978c6b52fd6e3d167/research/dedekind_rh_one_sided_frobenius_coloring_knots.md). Between consecutive positive arrivals every weight is nonpositive, so the lower bound at the next split prime P bounds the previous scores below up to subtracting 15 log P. There is no linear baseline here to provide an increasing envelope; instead the qualitative Chebotarev prime-number theorem gives P≤2x eventually for the next split prime after x. This only changes the absolute error constant.

After adding a positive error majorant integrable in the Mellin transform for Re(s)>1/2, Landau's lemma rules out a positive-real convergence singularity with negative residue (the residue sign at zeros is negative). Thus there are no off-line zeros. Conversely if the entire quotient Q has RH, H and W do; the fixed-conductor Hecke prime ideal explicit formula yields the same square-root times log-squared bound after omitting higher Euler powers. No Artin conjecture is invoked.

## Exact class check

```js
const U=[6,-2,0,1,1],V=[4,0,1,-1,-1],W=[5,1,-1,0,0],sizes=[1,15,20,12,12];
const H=U.map((u,i)=>u+V[i]),I=U.map((u,i)=>2*u+4*V[i]+4*W[i]);
const w=H.map((h,i)=>h+W[i]);
if(String(w)!=="15,-1,0,0,0"||w.reduce((s,a,i)=>s+a*sizes[i],0)!==0)throw Error("weights");
for(let i=0;i<5;i++){
 if(I[i]+U[i]+W[i]!==60*(i===0)-1 || 4*w[i]!==I[i]+2*U[i])throw Error("identity");
}
```
