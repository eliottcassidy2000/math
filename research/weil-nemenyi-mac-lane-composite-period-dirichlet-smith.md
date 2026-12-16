# Neményi’s stress pentagon at composite angular periods

This extends the existing [one-stress, two-transport bridge](https://github.com/eliottcassidy2000/math/blob/ee6d2cc979d4016d3411d22dfeccd0cf547a57c1/05-knowledge/results/nemenyi_mac_lane_conductor_pentagon_20261209/README.md), [five-parameter stress normal form](https://github.com/eliottcassidy2000/math/blob/ee6d2cc979d4016d3411d22dfeccd0cf547a57c1/05-knowledge/results/five_stress_connection_atlas_20261112/STRESS.md), and [Mac Lane pentagon on marked transfers](https://github.com/eliottcassidy2000/math/blob/ee6d2cc979d4016d3411d22dfeccd0cf547a57c1/05-knowledge/results/mac_lane_tournament_comparisons_20261208/README.md). The restricted physical equations and marked graph spans are the inherited inputs; neither a global displacement for every isothermal net nor a nontrivial associator selected by elasticity is assumed.

**Main result.** For any odd angular period m≥3 and any block length l≥1, put g=gcd(m,l). On the common integral pressure-plus-angular register, the scalar Dirichlet coefficient for the l-step block has cokernel

    Z^((g−1)/2) ⊕ Z/(l/g).

A summand with l/g=1 is zero. The full adjacent-state transfers compose for every m over every base. But on the conductor reduction mod m^k, a four-block schedule with all **proper intermediate** endpoint eliminations invertible exists exactly when 3 does not divide m, assuming m≥5. Even then the full m-step endpoint elimination is singular. Period nine is the first odd composite counterexample to copying the period-five elimination pentagon without retaining its slope mark.

## Physical input and the simultaneous register

Keep the archived real field q=z(c+dy), p=p₀+dxy in z=x+iy, with isothermal chart Z=(2/3)z^(3/2) locally away from zero. Take c>|d| on the circle and horizontal sampling line. Its Airy function and equilibrium were checked in the source above. Along y=1, the pressure samples are affine in the step index. On the unit circle take a fixed rotation step θ=2πj/m and read x=Re(q/(c+dy)); the adjacent readings satisfy the recurrence of trace x_j=2cos θ. The physical stress is the same for every rotation step. We are collecting different sampling paths, not identifying them by a physical deformation.

Use C₀=0, C₁=1, C_(l+1)=X C_l−C_(l−1) and A(X)=[[X,−1],[1,0]]. For odd m=2r+1 put f_m=C_(r+1)+C_r and B_m=Z[X]/((X−2) f_m). Use f₁=1. The roots of f_m are the distinct nontrivial angular traces; at 2, f_m(2)=m. A useful identity is

    f_m(T+T^(-1)) = T^(-r) (T^m−1)/(T−1).

Thus A acts on all the pressure and angular samples in the prescribed quotient. The degree of B_m is r+1. Given adjacent state (u₁,u₀), the l-step endpoint is u_l=C_l(X)u₁−C_(l−1)(X)u₀. In particular the fibers for recovering u₁ from the two endpoints are translates of the kernel of multiplication by C_l whenever nonempty.

## Integral Dirichlet proof

Since m is odd, an angular root T with T^m=1, T≠1 vanishes for C_l iff T^(2l)=1 iff T^g=1. Hence f_g is the monic gcd of f_m and C_l. Write f_m=f_g V and C_l=f_g W over Z[X]. We claim Res(V,W)=±1.

For T^m=1 with T^g≠1, the formula for C_l, namely T^(1−l)(T^(2l)−1)/(T²−1), gives W(T+T^(-1)) up to a power of T as

    (T^(2l)−1)/[(T+1)(T^g−1)].

In the product over these T, the factors T^(2l)−1 and T^g−1 have identical multisets: T^g runs g times through the nontrivial (m/g)-th roots, and exponent 2l/g permutes them since m/g is odd and coprime to l/g. The product of (1+T) over these T is one (the product over all m-th roots and over all g-th roots is 2 in each case). Powers of T have absolute product one. Since each root of V occurs twice under T↦T+T^(-1), the square of the absolute resultant is one. If V=1 the assertion is immediate. Consequently (V,W)=1 in Z[X].

Multiplication by f_g gives the exact sequence of abelian groups

    0 → Z[X]/((X−2)V,W)
      → Z[X]/((X−2)f_m,C_l)
      → Z[X]/(f_g) → 0.

The first ideal equals (X−2,W), because V is a unit modulo W. That term is Z/(W(2))=Z/(l/g). The last term is free of rank (g−1)/2, so the sequence splits as abelian groups. This proves the stated Smith data, including the torsion not visible from the shared angular roots. Over B_m/m^k each consistent endpoint problem consequently has precisely m^(k(g−1)/2) gcd(l/g,m^k) solutions for u₁.

Concrete controls: at m=9, l=3 the cokernel is Z and at l=6 it is Z⊕Z/2. At m=15, l=10 it is Z²⊕Z/2. At m=5 and l=1,2,3,4 there is no conductor-primary torsion and no free ambiguity; at l=5 the free rank is two, in agreement with the archived pentagon.

## Mac Lane's pentagon survives the failed endpoint chart

Compose graph spans for marked adjacent states along four consecutive blocks with total length m. The five bracketings all carry the same record of the three interfaces and the two end states. The canonical reassociation leaves the record unchanged. This is the graph-span instance of [Mac Lane's pentagon](https://www.mscs.dal.ca/~selinger/papers/papers/graphical-bib/public/MacLane-natural-associativity-and-commutativity-1963.pdf). On endpoint data alone, a proper contiguous duration l is eliminable over B_m/m^k iff gcd(l,m)=1. Each such duration appearing in a block or as a proper grouped block must be checked; the last full interval is never required to invert.

Let the four starts on the cyclic clock be 0=s₀<s₁<s₂<s₃<m. The proper durations appearing across the five bracketings are differences between distinct starts, or their negatives modulo m (the final ordinary endpoint is at m). All are coprime to m iff these four starts are distinct modulo each prime factor. At p=3 this is impossible. If the least prime divisor is at least five, use starts 0,1,2,3. More generally, for b≥2 blocks the maximum b allowing all proper contiguous eliminations is the smallest prime factor of m: select starts 0,…,b−1 for attainability. If 3 divides m, the best schedule leaves exactly three of the five bracketings regular. At least one proper block is bad, and a bad singleton appears in all five trees while a bad pair or triple occurs in two. The schedule (1,1,2,m−4) has only the middle two-block sum 3 bad, so the upper bound is attained. The true stress read must keep a slope through a bad block; this does not produce an associator defect.

One can also keep the conductor return separate from bracket coherence. In B_m, A^m=I+f_m J with J=[[1,−1],[1,−1]] (it vanishes away from the pressure root; evaluation at 2 fixes the coefficient since f_m(2)=m). As J²=0, A has order m^(k+1) on B_m/m^k. The rational-branch order is m^k and the angular branch order divides m, so the latter two read only m^k. On the full register five-step closure in the archived m=5 case generalizes to m-step closure iff (u₁−u₀)(2)≡0 mod m^k. Comparing separately on the rational and whole angular branches only requires that difference vanish mod m^(k−1). The missing divided slope has exactly m possible values. The angular branch here is kept as a single integral algebra; no assertion about normalization at individual cyclotomic conductors is needed.

## Independent finite check

The following direct modular matrix replay does not use the resultant or determinant formula. It verifies 5700 kernel-dimension comparisons over five prime fields, for odd m through 39 and lengths through 60.

```js
const mod=(a,p)=>(a%p+p)%p,gcd=(a,b)=>b?gcd(b,a%b):a;
function plus(a,b,s=1){const c=Array(Math.max(a.length,b.length)).fill(0);for(let i=0;i<c.length;i++)c[i]=(a[i]??0)+s*(b[i]??0);return c;}
const C=[[],[1]];for(let i=2;i<=60;i++)C.push(plus([0,...C[i-1]],C[i-2],-1));
let tests=0;
for(let m=3;m<=39;m+=2){
const r=(m-1)/2,f=plus(C[r+1],C[r]),F=plus([0,...f],f,-2),n=F.length-1;
for(const p of [2,3,5,7,11]){
const inv=x=>{for(let i=1;i<p;i++)if(i*x%p===1)return i;};
const rem=(a)=>{const b=a.map(x=>mod(x,p));while(b.length>n){const x=b.pop();for(let i=0;i<n;i++)b[b.length-n+i]=mod(b[b.length-n+i]-x*F[i],p);}while(b.length<n)b.push(0);return b;};
for(let l=1;l<=60;l++){
const basis=new Map();let b=rem(C[l]);for(let j=0;j<n;j++){
const v=b.slice();b=rem([0,...b]);for(let k=0;k<n;k++)if(v[k]){const w=basis.get(k),z=v[k];if(w){for(let l=k;l<n;l++)v[l]=mod(v[l]-z*w[l],p);}else{const d=inv(z);for(let l=k;l<n;l++)v[l]=v[l]*d%p;basis.set(k,v);break;}}
}const g=gcd(m,l);if(n-basis.size!==(g-1)/2+Number(l/g%p===0))throw [m,l,p,n-basis.size];tests++;
}
}
}
if(tests!==5700)throw Error('replay size');
```

This is a composite-period obstruction on a concrete stress sampling model. It is not a statement about an arbitrary stress net, a construction of an absolute shtuka, or a consequence for prime gaps.
