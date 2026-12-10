# An exact all-prime sieve density in near-balanced Pollock shells

About **11.2404%** of the integer pairs inside the real near-balanced quadratic/cubic moment region satisfy every p-adic condition **with the same quadratic moment**. This fraction is an exact rational product, and it gives a scalar census in a contiguous window when the moment shells are disjoint. In contrast almost none of those locally admissible pairs have an actual integer representation in the prescribed shell window.

This concerns [Pollock's five tetrahedrals](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral) with a **prescribed balanced index total**, using all five indices, not a fixed arithmetic subsequence of indices. It is not a counterexample to the unrestricted conjecture.

## The exact fraction

Let z be a five-vector with Σz_i=0, and use A=Σz_i²/2, B=Σz_i³/6. Let I_p be the image of these moments over Z_p and μ_p its normalized two-coordinate Haar measure. Then

    δ = ∏ μ_p = (46/93)(45/121)(21/25)(111/121)(165/169)
                × [ (40/49)/(1−7^−5) ]
                × ∏_{p=19,23,47} (1−p^−2)/(1−p^−5)
      = 440520207478725297588940800 / 3919067782443249951835892429
      = 0.11240433489111366…

The established input is [the odd-prime image](https://github.com/eliottcassidy2000/math/commit/b757a5c238203b0c91adb24fc1b1a3b4467ec6bb), [Cauchy's ternary support calculation](https://github.com/eliottcassidy2000/math/commit/cb14c141da46d9e51135bff4fda839282a5ed645), and [the dyadic three-square normal form](https://github.com/eliottcassidy2000/math/commit/d44f7e9ed037da838d850ac1b729bc27da001928). For p=5,11,13, the excluded prime-field counts are 4,10,4 respectively and all others lift. At p=11 each of the five nonzero square residues for A gives two values of B, since 3 is a square. At p=7 there are eight absent pairs and one all-divisible pair; at p=19,23,47 only the all-divisible pair needs weighted descent. A descent multiplies the target-box measure by p^-5, from weights 2 and 3; the primitive measure excludes the origin class, so summing the scaled copies gives the displayed factors.

For clarity the dyadic measure calculation is independent of any finite approximation to the three-square test:

| Primitive dyadic chart | Measure |
| --- | ---: |
| Two odd offsets | 1/4 |
| Four odd, U odd (A≡0 mod 4), B odd | 1/8 |
| Four odd, U even, B≡U mod 4 | 1/16 |
| Singular, A≡6 mod 8, the single allowed B mod 8 | 1/64 |
| Singular, A≡2 mod 8 and B≡2 mod 4, three-square condition | 5/192 |

Here U=(A−2)/2. The last chart has base measure 1/32. In its parametrization W=A/2 is uniform on 1+4Z₂, H=B/2 uniform odd, and u₀ is determined by Wu₀−10u₀³=H. For each W, the map on the odd coset is an isometric bijection, so W,u₀ have product Haar measure with u₀ odd. For each fixed u₀, S₀=(W−5u₀²)/4 is uniform in Z₂. The disallowed three-square values are 4^k(7+8Z₂), of total measure (1/8)/(1−1/4)=1/6. All five primitive charts are disjoint. Their total is 23/48. They are also disjoint from the all-even image (A divisible by 4 and B divisible by 8), whose measure is μ₂/32. Hence μ₂=46/93.

## An effective curved-region count

Define D_R={1≤A≤R, |B|≤A^(3/2)/√10} in the real plane. Then the number of integer pairs in D_R belonging to every I_p is

    δ·4/(5√10) · R^(5/2) + O(R^(5/2−1/72)).

Here is one explicit digit budget. Only the nine primes 2,3,5,7,11,13,19,23,47 matter. At p retain t_p=floor(log R/(18 log p)) digits in each coordinate. The complement and support can be bracketed by unions of cells modulo p^t with uncertain total Haar measure O(p^(-t/4)). For the recursive odd charts, after k=floor((t−2)/3) descents any still unresolved pair lies in p^(2k)Z_p×p^(3k)Z_p; charts away from those descents use at most two digits in the rescaled pair. The purely finite cases are exact once the modulus reaches their stated precision.

At 2 separate branches whose all-even depth is at least floor(t/6); they cost 2^(-5 floor(t/6)). Earlier depths leave at least t/2 digits in both reduced coordinates. In the deepest primitive test the transformations W=A/2,H=B/2, u₀=h_W^−1(H), and S₀=(W−5u₀²)/4 preserve at least s−3 known digits of S₀ if s digits of A,B are known: the middle map preserves known precision because h_W is an isometry and is polynomial in W. A three-square decision needs only the unit residue modulo 8 after stripping powers of 4, so any unresolved point has v₂(S₀)≥s−5. As S₀ is Haar in this branch, its uncertainty is O(2^-s); the weighted outer-depth masses sum geometrically. This proves the bracket. Exact zero values, including the boundary S₀=0, are covered by the uncertainty, not excluded by assumption.

The common CRT modulus Q=∏p^t is at most R^(1/2), and the two bracket proportions differ from δ by O(R^-1/72). For a set of residue pairs modulo Q, its integer count in D_R is its proportion times area, with error O(QR^(3/2)+Q²). In one residue pair, sum vertical interval lengths along the progression of A. Rounding the B counts costs O(R/Q+1); comparing the monotone sum of interval lengths to its integral costs O(R^(3/2)/Q); the total per residue pair is their sum. Multiply by at most Q². The area is 4R^(5/2)/(5√10)+O(1), proving the asserted effective result.

## A real-to-local census in a contiguous target window

Use ordinary tetrahedrals T_x=binom(x+2,3), x≥0. Fix integer M≥2 and prescribe Σx_i=5(M−1). Put x_i+1=M+z_i. The exact excess from the balanced target 5T_(M−1) is **n=MA+B**. For fixed A>0 the real sphere on the sum-zero hyperplane is connected. At an extremum of Σz_i³ the Lagrange equation has at most two coordinate values; if the larger value has multiplicity m, the normalized cubic value Σz_i³/(Σz_i²)^(3/2) is (5−2m)/√(5m(5−m)). The extrema at m=1,4 give exactly |B|≤A^(3/2)/√10. All intermediate values occur by connectedness. For A=O(M^(2/3)) every coordinate bound M+z_i≥1 is automatic for large M. This is the real envelope with **A fixed**, not the scalar interval obtained by treating A as real.

Let integer R→∞ with 2R^(3/2)/√10≤M. In the contiguous excess window 0≤n≤MR, count n with a common integer A admitting the pair (A,n−MA) both over the real nonnegative model and over every Z_p. The exact leading answer is the curved-region count above, with the same error. Indeed the real witness already restricts the possible shell labels. Since z_i≥1−M,
    n= (1/6) Σ z_i²(3M+z_i) ≥ (2/3)MA.
So any real witness has A≤3R/2. On that range the lower envelope MA−A^(3/2)/√10 increases for large M; at A=R+1 it exceeds MR, so integer A≤R. The shells for 1≤A≤R are disjoint (their neighboring half-widths add to strictly less than M). Only the top shell A=R is trimmed, costing O(R^(3/2)); the balanced point A=B=0 adds one. Thus the projection to n is injective in this range. At the limiting shell scale R∼(√10 M/2)^(2/3), only asymptotically 2δ/5 = 4.49617…% of the contiguous targets meet this **same-shell real-and-all-prime test**, even though the scalar problem alone has no finite-prime obstruction.

In fact the number of integral source tuples contributing to this window is O(R²): the first four offsets each have size O(√R) and determine the fifth. So the asymptotically positive local support inside D_R still has only an O(R^-1/2) representable fraction. This states a gap between joint local feasibility and actual bounded integer representation with a prescribed total. Other totals can represent the same target; none is ruled out by this theorem.

## Archive transfers and replay

- [June Pisano-shell ramification tower](https://github.com/eliottcassidy2000/math/commit/949daeda27524f68be071284efae429b3fb0035b) suggested treating the nonunit part by descent and pricing the entire tower. Here it costs a geometric factor of p^-5.
- [July loose-base confinement CRT alignment bands](https://github.com/eliottcassidy2000/math/commit/b6cc9220abfe71cacfa40b430beb8dd97e76bcff) suggested locking the common label before counting compatible residues. In this problem A must be shared across all primes and the real envelope.
- [November signed-response boundary audit](https://github.com/eliottcassidy2000/math/commit/5c029326f0e697f4515664a10b4bfa94429c0a6f) suggested explicitly auditing the boundary and the limits of a finite cutoff. The final A-shell and the uncertain dyadic cells have different costs and are both bounded.

Finite dyadic primitive lower and upper cell counts at q=64,128,256,512, confirming the exact 23/48 primitive fraction lies in each bracket. The replay implements the proven normal form rather than using its numerical output as proof of the factor.
```js
const twoBounds=(q)=>{
 let lo=0,hi=0;
 for(let A=0;A<q;A++) {
   const m=q/2,W=A/2,U=(A-2)/2,g=new Uint16Array(m);
   if(A%8===2) for(let u=1;u<m;u+=2){
     const h=((W*u-10*u**3)%m+m)%m;g[h]=u;
   }
   for(let B=0;B<q;B++){
     let yes=false,unknown=false;
     if(A%2)yes=B%2===(A-1)/2%2;
     else if(A%4===0)yes=B%2===1;
     else if((B-U)%4===0)yes=true;
     else if(A%8===6)yes=B%8===4*((((W-3)/4)%2+1)%2);
     else if(B%4===2){
       const u=g[B/2],L=q/8;
       let s=(((W-5*u*u)/4)%L+L)%L,k=L;
       while(k>=8&&s%4===0){s/=4;k/=4;}
       if(k<8)unknown=true;else yes=s%8!==7;
     }
     lo+=yes;hi+=yes||unknown;
   }
 }
 if(!(48*lo<=23*q*q&&23*q*q<=48*hi))throw Error([q,lo,hi]);
 return [lo,hi];
};
for(const q of [64,128,256,512])console.log(q,...twoBounds(q));
```
