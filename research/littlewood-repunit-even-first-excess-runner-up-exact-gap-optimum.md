# The even-width first-excess runner-up: exact three-defect gap optimum

This closes the outstanding even three-gap optimization in [the central runner-up theorem](https://github.com/eliottcassidy2000/math/commit/232dd99bef09b41abe31e878a82137160e54a9fb), at m=2b−1 for every radix b≥3 and even lane count r. No scan through b^r residues is needed. The input is the previously established theorem that the second distinct largest fiber is central with exactly three defects at even r, and the stated normal-form root properties.

**Theorem.** For r≥6 even, the unique optimal unordered triple of alternating gap lengths is **{1,1,r−5}**. At r=4 the only possible triple is {0,0,1}. Hence the exact runner-up multiplicities are four at r=6 and 2r for r≥8, by [the named rotation count](https://github.com/eliottcassidy2000/math/commit/88bd5c86d1e3def8b22202b1d74ded9d9aee3f50). This proves the conjectured location for all radices and widths, not a statement about later-fold reversion.

## 1. Uniform reduction to a two-gap limiting score

Use the earlier notation C=binom(2b−1,b), L=2b−1, K=C(b−1)/(b+1), characteristic polynomial
    p(x)=x³−Cx²−(C+L)x+CL−K,
with roots rho>C, t0>0, −s0<0, C<rho<C+1, t0<b, s0=t0+rho−C<b+1. Write t=t0/rho, s=s0/rho and
    h_n=g_n/rho^n=a−B t^n−E(-s)^n,
where a,B,E>0 and 0<t<s<1. The established root theorem gives odd h_n strictly decreasing to a, and even h_n strictly increasing to a. Hence every h_n≤h1, every index other than 1 has h_n≤h3, and h0=−2b. Also B+E=a+2b. In particular h1<rho.

Let S=r−3 and order the gaps i≤j≤k, i+j+k=S. The exact rank-one three-defect score, after removal of its common constant and division by rho^(r−3), is
    J= rho[h_i h_(j+k+1)+h_j h_(i+k+1)+h_k h_(i+j+1)]−h_i h_j h_k.
Put H=a+B+E and D=B+E. Replacing h_k,h_(j+k+1),h_(i+k+1) by their limits gives
    J_inf(i,j)=a[rho(h_i+h_j+h_(i+j+1))−h_i h_j],
with the rigorous error estimate
    |J−J_inf| ≤ D s^k [rho H(1+2s)+H²].

For (i,j)≠(0,0), h_(i+j+1)≤h3 (if i+j=1 the index is even; otherwise index≥3). The bracket function of h_i,h_j,h_(i+j+1) is strictly increasing in each over the domain h_i,h_j≤h1<rho. If (i,j)≠(1,1), then at least one of h_i,h_j≤h3. Thus the unique best limiting score is attained at (1,1), with uniform gap
    gap ≥ a(rho−h1)(h1−h3).
For the exceptional (0,0), its third factor is h1 rather than ≤h3. Its exact difference from (1,1) is
    a[rho(h1+h3−2h0)−h1²+h0²]
    ≥ a(rho−h1)h1 ≥ gap.
So it is also dominated. This argument does not require optimizing a three-variable spectral trace directly.

Since k≥ceil(S/3) and for the candidate k=S−2 (r≥6), the displayed strict limiting gap certifies the complete finite three-gap optimum whenever twice the error bound is smaller than the gap. The rest of the proof gives uniform elementary bounds and a very small exact finite remainder.

## 2. All large radices, all r>=8

For b≥11 the following simple bounds hold:
    h1 ≤ 1,   a≤1,   D≤2b+1,   H≤2b+2,
    s<(b+1)/C,   a≥1/(b+1).
Indeed g1=2C/(b+1)+4b−2, giving h1≤2/(b+1)+(4b−2)/C≤1. Also
    h1−a≤Ds≤(2b+1)(b+1)/C≤1/[2(b+1)]
because C≥2(2b+1)(b+1)^2, while h1≥2C/[(b+1)(C+1)]≥3/[2(b+1)]. All binomial inequalities hold at b=11 and persist since C grows by factor 2(2b+1)/(b+1)>3, larger than the polynomial factors.

The earlier exact recurrence identities give
    g3−C²g1 = −C²(3L+1)+2CK+(C+L)g1−K(L+1)
             ≤−C²(3L−7),
using K≤C,L≤C,g1≤3C. Since rho>C, rho<C+1, C≥10,
    h1−h3 ≥ C²(6b−10)/(C+1)^3 > (3/4)(6b−10)/C.
Also rho−h1≥C/2. Thus the limiting gap is ≥3(6b−10)/(8(b+1)), increasing in b.

For r≥8 we have k≥2. Since C≥16(b+1), the bracket rho H(1+2s)+H²≤3C(b+1) (substitute the above bounds). Twice the finite error is therefore bounded by
    6(2b+1)(b+1)^3/C.
At b=11 this is less than 0.677, while the gap is 1.75. Its ratio as b grows decreases strictly by the binomial growth formula, whereas the gap lower bound increases. Thus (1,1,r−5) uniquely wins for all b≥11 and r≥8.

## 3. Large radix at width six

At r=6, gap sum S=3; the only unordered contenders are (0,0,3), (0,1,2), (1,1,1). Use normalized h's. By the earlier root theorem h2,h4>0 for b≥4, and h1,h3≥a. All h_n≤1 for b≥11.

Candidate minus (0,0,3) in normalized score is
    rho(2h1h3−2h0h4)−h1³+h0²h3 > 0,
since 2rho a≥1 and h1≤1 implies 2rho h3≥h1², and the negative h0 gives a further strict gain.

Candidate minus (0,1,2) is
    rho(2h1h3−h2²−h0h4)−h1³+h0h1h2
    ≥rho a²−1−2b >0,
because C≥(b+1)²(1+2b) at b=11 and grows faster than this polynomial. This closes all large-radix widths.

## 4. Small radices with bounded exact remainder

At b=3,...,10, use elementary bounds rho<100000, h1≤2, D≤22, H≤24, s≤2/5. The coefficient a≥1/100 is certified by exact rational root bracketing, code below; no floating estimates. The recurrence inequality of section 2 and rho−h1≥4C/5 imply gap≥(1/100)(4/5)(3/4)(6b−10)>1/25.

For every r≥80, k≥26, twice the finite error is bounded by
    44(2/5)^26 [100000·24·(9/5)+576] < 1/25.
Thus all remaining small-radix widths ≥80 also follow from the limiting-score gap.

For the finite remainder b=3,...,10, r even from 6 through 78, enumerate unordered gap triples using the exact cubic recurrence (rather than all words or residues). **296 checks, every optimum unique at {1,1,r−5}.**

Reproducible certificate:
```js
for(let b=3;b<=10;b++){
 let C=1n;for(let i=1;i<=b;i++)C=C*BigInt(2*b-i)/BigInt(i);
 let L=BigInt(2*b-1),K=C*BigInt(b-1)/BigInt(b+1);
 // Prove the positive Perron residue a=qpoly(rho)/pprime(rho)>=1/100
 let d=1n<<56n,l=C*d,h=(C+1n)*d;
 let p=x=>x*x*x-C*d*x*x-(C+L)*d*d*x+(C*L-K)*d*d*d;
 while(h-l>1n){let m=(h+l)/2n;if(p(m)<0n)l=m;else h=m}
 let qlow=-(L+1n)*h*h+(2n*(C+L)+C*L-K)*l*d-2n*(C*L-K)*d*d;
 let pphigh=3n*h*h-2n*C*l*d-(C+L)*d*d;
 if(100n*qlow<pphigh)throw Error("residue bound");
 // Exact integer trace recurrence and all finite gap triples.
 let g=[-L-1n,C-K+2n*L,C*(C-K-L-1n)+2n*K-L*(L+1n)];
 for(let n=3;n<=80;n++)g.push(C*g[n-1]+(C+L)*g[n-2]-(C*L-K)*g[n-3]);
 for(let r=6;r<=78;r+=2){
   let S=r-3;
   const f=(i,j,k)=>g[i]*g[r-2-i]+g[j]*g[r-2-j]+g[k]*g[r-2-k]-g[i]*g[j]*g[k];
   let win=f(1,1,S-2);
   for(let i=0;i<=S/3;i++)for(let j=i;j<=(S-i)/2;j++){
      let k=S-i-j;if(i===1&&j===1)continue;
      if(f(i,j,k)>=win)throw Error("gap");
   }
 }
}
```

Thus all even widths and all b>=3 are covered by a quantitative limiting-score proof plus 296 finite three-gap checks; no asymptotic conjecture about fixed finite width remains in this runner-up location. The crucial reduction was to retain the third complementary-gap factor in J_inf, rather than replacing all far factors by a.

Archive joins: [odd-prime directed cube layer symmetry](shannon-odd-prime-directed-cube-hamiltonian-symmetry-theorem.md), [shared Petersen partner seam](paley-nine-petersen-seam-and-vertex-degree-laws.md), and [phase-colored Pascal harmonic windows](gauss_pascal_sierpinski_phase_staircases_spheroids_20261214.md). This is the next repunit fiber stratum, not a proof of pi's digit conjecture or a universal claim about Collatz.
