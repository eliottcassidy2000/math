# Four-coordinate finite Fourier banks: exact anisotropic critical lattices and mandatory phase orders

**Finite directional interpolation, not an inertia lift or global absolute shtuka theorem.** This extends the recent hexagonal three-coordinate optimum and the equal-cap four-coordinate Minkowski packing calculation. The new input is the original critical-lattice classification for a sliced cube, not a conjectural analogy with Platonic solids.

Let the four coordinate caps be (a,b,b,b), write m=a+1 and n=b+1. Project a homogeneous monomial onto its three last exponents after setting the first direction coordinate equal to 1. A lattice quotient L of Z^3 is collision-free on EVERY homogeneous layer iff it contains no nonzero vector with

    |x|, |y|, |z| < n,    |x+y+z| < m.

Indeed the difference of same-degree monomials has first coordinate -(x+y+z); conversely the positive and negative parts of any bounded four-coordinate zero-sum vector are themselves allowable same-degree monomials. No particular layer needs to contain every possible difference. For integral vectors the strict inequalities above are exactly the stated caps.

Thus L is an admissible lattice for the body n K_tau, tau=m/n, where K_tau is the cube [-1,1]^3 clipped by |x+y+z|<=tau. The *index* of any finite subgroup Fourier bank is at least n^3 Delta(K_tau), the critical determinant. This is a bound on the whole quotient, not on the number of samples from a larger character bank or arbitrary interpolation points.

## 1. Lift Whitworth's actual critical-lattice theorem

[J. V. Whitworth, On the densest packing of sections of a cube, section 4](https://link.springer.com/content/pdf/10.1007/BF02415557.pdf#page=6) gives the following critical determinants, in these EXACT coordinates (not a transformed Euclidean approximation):

    tau<=1/2:             Delta = 3 tau/4
    1/2<=tau<=1:          Delta = (-tau^3-3tau^2+24tau-1)/27
    1<=tau<=3:            Delta = tau(tau^2-9tau+27)/27
    tau>=3:               Delta = 1 (ordinary cube).

Consequently the following lower bounds are attained by integral lattices on the indicated infinite sets of anisotropic rungs.

| regime | arithmetic guard | exact minimum index |
|---|---|---|
| 2m<=n | n even | 3mn^2/4 |
| n/2<m<=n | m+n divisible by 3 | (-m^3-3m^2n+24mn^2-n^3)/27 |
| n<=m<3n | m divisible by 3 | n^3-(n-m/3)^3 |
| m>=3n | unrestricted | n^3 |

For the thin case, use the basis columns (n,-n/2,-n/2),(-n/2,n,-n/2),(0,0,m). A nonzero last coefficient immediately violates the sum bound, while on the sum-zero layer the first two generators are the critical hexagonal lattice (coordinates x,y). The other two are just Whitworth's listed critical bases, scaled by n: in the middle let d=(m+n)/3 and take

    [ [2d-n, n-d, n-d], [d,0,-n], [0,-n,d] ].

For the upper clipped regime put e=n-m/3 and take the cyclic matrix

    [ [n,-e,0], [0,n,-e], [-e,0,n] ].

Integer entries exist under exactly the displayed divisibility guards for these bases. The cube regime uses nI. All determinant identities are elementary. On fixed positive ratios, moving n,m upward by O(1) to a nearby divisible rung also gives matching asymptotic optimum (additive O(n^2)). For tau near a regime transition take a nearby rung on either side; the determinant function is continuous at the transitions.

## 2. Smith / root-order NECESSITY on the unique critical rungs

In the strict middle and upper clipped regimes (1/2<tau<3, including tau=1), Whitworth lists one critical lattice up to the symmetries of K_tau. Its section 4.2/4.3 specifies the tau=1 basis from both sides. Hence any index-optimal integral lattice on the above divisible rungs is an integral symmetry transform of the listed scaled critical lattice. That symmetry is unimodular on Z^3: for tau!=1 the unique dependence among the four normalized facet normals has coefficients (1,1,1,tau), forcing the distinguished facet family to stay distinguished and leaving coordinate permutations and simultaneous negation; at tau=1 the four zero-sum coordinates can permute and all reverse. These generate the octahedron's full symmetry group. We are using Whitworth's critical-lattice classification as the primary theorem; no new uniqueness proof of that geometry is asserted.

For the middle matrix put g=gcd(n,d), for the upper g=gcd(n,e)=gcd(n,m/3). The gcd of the entries is g, the gcd of two-by-two minors is g^2 (among the minors occur n^2,d^2 or n^2,e^2 and a mixed product). Thus on these sharp rungs **every** minimum-index finite quotient has Smith type

    Z/g x Z/g x Z/(D/g^2),

where D is its determinant, and must have exponent D/g^2. Over F_q, the least extension containing all required roots is ord_(D/g^2)(q) when coprime; no such finite extension supplies characters of p-divisible order in characteristic p. This is a necessity for an optimal full subgroup bank, not arbitrary interpolation.

For the equal-cap ray m=n=3h, D=19h^3 and Smith (h,h,19h). In particular for h>1 an optimal subgroup bank cannot be cyclic, and its least root order is exactly 19h, not 19h^3. This provides the four-coordinate counterpart to Gauss's anisotropic three-coordinate Smith necessity. At the thin boundary tau=1/2 there are several critical lattices; no all-optima Smith assertion is made there. In the thin regime the displayed direct-sum basis has quotient Z/(n/2) x Z/(3n/2) x Z/m before sorting invariant factors.

## 3. Exact nondivisible controls, and cyclic price

The central dimension for four equal caps c is (2(c+1)^3+(c+1))/3. This follows from inclusion-exclusion on the middle layer. The lattice lower bound is ceil(19(c+1)^3/27) as in [Betke--Henk's octahedral packing study](https://arxiv.org/abs/math/9909172) and the team's independent octahedral reduction. For c>=3 it exceeds the central dimension. This is still only the index of a complete subgroup bank; the middle layer dimension remains the lower bound for arbitrary line evaluations.

A complete integer HNF scan reaches c=7, independently of the balanced upper construction:
| c | middle | packing bound (also dimension bound) | actual minimum index |
|---:|---:|---:|---:|
|1|6|6|6|
|2|19|19|19|
|3|44|46|46|
|4|85|88|89|
|5|146|152|152|
|6|231|242|243|
|7|344|361|362|

For h=1,2,3,4 at index 19h^3 the complete HNF enumeration finds exactly eight lattices each, ALL of the above Smith type. The counts of HNF candidates tested after the two-dimensional filter are 266,44,612,397,404,3,555,280. A separate cyclic restriction checks the smallest cyclic orders at c=5 and c=8: **156 and 519**, rather than the abelian minima 152 and 513. Witness HNF matrices are respectively [[13,2,7],[0,4,2],[0,0,3]] and [[173,19,88],[0,1,0],[0,0,3]]. These cyclic quotients allow a consecutive Vandermonde bank at the rank dimension if an appropriate multiplicative phase modulus is supplied. They do not assert that every modulus above the cyclic minimum works.

## 4. Three older archive mechanisms

- [LRC parity-free low circuit / slice audit](../05-knowledge/results/lrc14_all_parity_low_circuit_reduction_thm4437.md): distinguish exact boundary intercepts from the asymptotic slope; here rounding n,m to legal integral critical rungs is literal.
- [Petersen rail Fourier Galois transport](../05-knowledge/results/harmonic_petersen_rail_fourier_galois_transport_exact_ideal_20261210.md): a primitive field address is load-bearing, motivating the quotient exponent rather than just cardinality. No stress-rank theorem is imported.
- [Pollock fixed-sum Clebsch shell](../05-knowledge/results/cauchy_pollock_five_fixed_sum_clebsch_shell_20261211.md): zero-sum slices retain geometry after eliminating a coordinate; four slots give this clipped octahedron, five slots in the older problem meet a cubic condition instead. This is not a Pollock proof.

The next open finite problem is simultaneous thinning of the noncyclic 19h^3-character bank to its 18h^3+h dimension without increasing exponent, and then actual inertia-lift transfer. Neither follows merely from the crystal lattice classification.

## Replays
The first checks the stated anisotropic bases by exhaustive inverse bounds on the coefficient box. Through n=60,m=180 it checks 465 thin,300 middle,1180 upper and5370 rectangular cases, with 81,394 bounded nonzero coefficient vectors. The HNF loops test all upper-triangular column HNFs with positive diagonal; off-diagonal coordinates range within the pivot row residue intervals. With x coordinate pivot a>C, candidates whose y or z is nonzero are rejected exactly when an x in the required congruence class lies in the intersection [-C,C] intersect [-C-y-z,C-y-z]; symmetry allows positive z and then positive y for z=0.

```js

function det(A){return A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])-A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])+A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0])}
function adj(A){return Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>{let r=[0,1,2].filter(x=>x!==j),c=[0,1,2].filter(x=>x!==i);return ((i+j)%2?-1:1)*(A[r[0]][c[0]]*A[r[1]][c[1]]-A[r[0]][c[1]]*A[r[1]][c[0]])}))}
let count=[0,0,0,0],checks=0;
for(let n=1;n<=60;n++)for(let m=1;m<=180;m++){let A,D,t;
 if(2*m<=n&&n%2===0){A=[[n,-n/2,0],[-n/2,n,0],[-n/2,-n/2,m]];D=3*m*n*n/4;t=0;}
 else if(2*m>n&&m<=n&&(m+n)%3===0){let a=(2*m-n)/3,b=(2*n-m)/3,c=(m+n)/3;A=[[a,b,b],[c,0,-n],[0,-n,c]];D=(-(m**3)-3*m*m*n+24*m*n*n-(n**3))/27;t=1;}
 else if(n<=m&&m<3*n&&m%3===0){let d=n-m/3;A=[[n,-d,0],[0,n,-d],[-d,0,n]];D=n**3-d**3;t=2;}
 else if(m>=3*n){A=[[n,0,0],[0,n,0],[0,0,n]];D=n**3;t=3;}
 else continue;
 if(Math.abs(det(A))!==D)throw Error("det "+n+","+m);
 let J=adj(A),caps=J.map(r=>Math.floor((n-1)*r.reduce((v,x)=>v+Math.abs(x),0)/D));
 // thin case: sum of x is m*k3, hence k3=0 in collision body
 if(t===0)caps[2]=0;
 for(let x=-caps[0];x<=caps[0];x++)for(let y=-caps[1];y<=caps[1];y++)for(let z=-caps[2];z<=caps[2];z++){if(!x&&!y&&!z)continue;checks++;let q=A.map(r=>r[0]*x+r[1]*y+r[2]*z);if(q.every(v=>Math.abs(v)<n)&&Math.abs(q.reduce((a,b)=>a+b))<m)throw Error("collision "+JSON.stringify({n,m,A,q,x,y,z}));}
 count[t]++;
}
console.log({count,checks});

```
```js

function find(N,C){let tested=0;for(let a=C+1;a<=N;a++)if(N%a===0)for(let b=1;b<=N/a;b++)if((N/a)%b===0){let f=N/a/b;for(let u=0;u<a;u++){let ok=true;for(let k=1;k<=Math.floor(C/b);k++){let y=k*b,lo=-C,hi=C-y;if(Math.ceil((lo-u*k)/a)<=Math.floor((hi-u*k)/a)){ok=false;break}}if(!ok)continue;for(let v=0;v<a;v++)for(let w=0;w<b;w++){tested++;let good=true;outer:for(let l=1;l<=Math.floor(C/f);l++){let z=l*f,k0=Math.ceil((-C-w*l)/b),k1=Math.floor((C-w*l)/b);for(let k=k0;k<=k1;k++){let y=b*k+w*l,lo=Math.max(-C,-C-y-z),hi=Math.min(C,C-y-z);if(lo>hi)continue;let off=u*k+v*l;if(Math.ceil((lo-off)/a)<=Math.floor((hi-off)/a)){good=false;break outer}}}if(good)return {H:[[a,u,v],[0,b,w],[0,0,f]],tested};}}}return {tested};}
let out=[];for(let C=1;C<=7;C++){let n=C+1,M=(2*n**3+n)/3,lo=Math.max(M,Math.ceil(19*n**3/27)),total=0;for(let N=lo;N<=19*Math.ceil(n/3)**3;N++){let z=find(N,C);total+=z.tested;if(z.H){out.push({C,M,lo,N,H:z.H,total});console.log(out.at(-1));break}}}


```
An optional edit for the cyclic-index scan is to require gcd(all 2-by-2 minors)=1 before accepting a candidate HNF. For the exact-rung census, collect all good HNFs instead of returning the first and compute the entry and minor gcds. These integer tests do not need floating eigenvalue estimates.
