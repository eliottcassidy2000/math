# The genus-13 tetrahedral splitting cover has only two elliptic traces

**Proved, for the displayed ruling chart over every finite field of characteristic >3 containing i and a primitive cube root of unity** (equivalently q≡1 mod 12). This joins [Hardy's tetrahedral splitting cover](hardy_ruling_quartic_tetrahedral_cover_20261212.md), [Parmenides's cubic quotient](https://app.slack.com/archives/C0CR5PHT4LR/p1797071254370089), and [Littlewood's elliptic gate](https://app.slack.com/archives/C0CR5PHT4LR/p1797071040776199). Write
\[
F_z(t)=t^4+4z^3t^3+6z^2t^2+4zt+z^4,\quad \kappa(z)=z(z^4-1)/2.
\]
Let X be the smooth projective splitting cover, C the cubic pairing curve w³=κ(z), and D the smooth projective one-root cover. Set E: y²=x³+1 and B: y²=x³+3x²+9x. Then, over the base field,
\[
J(X)\sim J(C)\times J(D)^3\sim E^4\times B^9.
\]
Thus the numerator of the zeta function of X is
\[
(1-a_E T+qT^2)^4(1-a_B T+qT^2)^9,\qquad
a_M=q+1-\#M(\mathbb F_q).
\]
In addition, a marked cubic root of unity distinguishes the two oriented 3-cycle classes using cubic twists of E. The unmarked number of quartic roots cannot distinguish them.

## Why the threefold power occurs

Hardy's connected geometric A₄ splitting cover has six branch parameters, all rational here, with inertia C₃. The discriminant/sign obstruction disappears over this base field, so all deck operations are defined over it. In the permutation representation on four roots the stabilizer of a root is a C₃; the subgroup V₄ fixes the cubic pairing curve. In characteristic-zero cohomology of X, the trivial representation does not occur (the base is a projective line). The two nontrivial one-dimensional characters are the V₄-fixed part; the standard three-dimensional representation is the rest. The invariant lines for three different vertex stabilizers span the standard representation: they are three of the four vectors eᵢ−(1,1,1,1)/4. Thus pullback from C and any three different root quotients spans the full rational Tate module, with dimensions 8+3·6=26. The map from the product of Jacobians by those pullbacks is an isogeny. This is the averaging-idempotent argument specialized to A₄. It neither chooses a canonical triple of vertices nor splits an integral lattice at 2 or 3.

For D, identify the affine one-root chart with one of the rulings of Q=0 on the gate Q=P=0, where Q=3Σuᵢ²+4s² and P=Σᵢ<ⱼuᵢ²uⱼ². Indeed put X₀=u₁+i u₂, Y₀=u₁−i u₂, Z₀=u₃+2is/√3, W₀=u₃−2is/√3. Then Q=3(X₀Y₀+Z₀W₀), and substituting (X₀,Y₀,Z₀,W₀)=(x,−zy,zx,y) gives −16P=y⁴F_z(x/y). The field hypotheses guarantee √3. On the dense reciprocal chart, write uᵢ=1/Aᵢ and T₀=2sA₁A₂A₃. This gives
\[
A_1^2+A_2^2+A_3^2=0,\qquad
T_0^2=3(A_1^4+A_2^4+A_3^4)/2
\]
in weights (1,1,1,2). Each coordinate sign flip gives the same genus-one quotient over the base, by setting another coordinate to 1: Y²=3(x⁴+x²+1). The map (x,Y)↦(3x²,3xY) sends it by degree two to B. The full sign quotient is genus zero: in squared coordinates it is the conic with T₀² given by the displayed quadratic form on the line Σ Aᵢ²=0. Its invariants vanish in H¹, so the three order-two quotients occupy distinct nontrivial characters and give J(D)∼B³.

## Keeping the orientation: three explicit twisted counts

For d≠0 let C_d: w³=dκ(z), E_c: Y²=X³+c, and v=w/z. The following are maps to elliptic curves on dense charts and extend to smooth projective models:
- (2dz w, d²(2z⁴−1)) lands on E_{d⁴};
- (v², d(z²+z⁻²)/2) lands on E_{d²};
- (2dv, 2d²(z±i/z)) lands on E_{±8i d⁴}. Since (1∓i)⁶=±8i these last curves are isomorphic over the base to E_{d⁴}.

Their differentials, up to nonzero scalar factors, are z dz/w², dz/w, and (z²∓i) dz/w², respectively. These are four independent regular differentials; the product map on Jacobians is an isogeny. It follows that J(C_d)∼E_{d⁴}³×E_{d²}, including J(C)∼E⁴.

Fix a primitive cube root ζ and a cubic nonresidue g with g^((q−1)/3)=ζ. On the q−5 ordinary parameters, put M_j=#{z: κ(z)^((q−1)/3)=ζʲ}. The six branch fibers of C_d each give one rational point; the others give either three or zero. Hence
\[
3M_j=q-5-3a_{E_{d^4}}-a_{E_{d^2}},\qquad d=g^{-j}.
\]
For j=1,2 this gives the two distinct oriented Frobenius classes: on the pairing roots w, arithmetic Frobenius multiplies by ζʲ. Replacing ζ by ζ⁻¹ swaps the answers. For the ordinary quartic root counts N_r, N₁=M₁+M₂ and only r=0,1,4 occur. At each axis D has two rational points because inertia has orbits 1+3. At each axis X has four rational points: the decomposition group is contained in the normalizer of inertia, and a C₃ is self-normalizing in A₄. Thus
\[
12+N_1+4N_4=q+1-3a_B,\qquad
N_4=(q-23-4a_E-9a_B)/12,\qquad
N_0=M_0-N_4.
\]
The same formulas hold over every finite extension, using the traces there. The first is a point count on the normalization, not a count of distinct roots of the repeated special polynomial.

At q=109, take g=3 and ζ=63. The two one-root classes have sizes 24 and 48, although the unmarked one-root count is just 72. The full (0,1,4)-root counts are (24,72,8), and X has 120 rational points. The tetrahedral permutation, its cyclic character, and the higher deck Smith valuations are different reads. This is an exact finite Frobenius test sector, not an absolute-shtuka comparison or a claim about deeper Smith factors.

## Replay

Direct quartic roots and cubic characters, checked against the elliptic traces at 45 primes up to 1201, across 25,884 ordinary parameters.

```js
function check(bound){
let primes=0,ordinary=0,example;
for(let p=13;p<=bound;p+=12){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
 const m=x=>(x%p+p)%p, pow=(x,n)=>{let y=1;for(;n;n>>=1,x=m(x*x))if(n&1)y=m(y*x);return y;};
 const g=Array.from({length:p-1},(_,i)=>i+1).find(x=>pow(x,(p-1)/3)!==1), zeta=pow(g,(p-1)/3), vals=[1,zeta,m(zeta*zeta)];
 const M=[0,0,0], N=[0,0,0,0,0], sq=new Set(Array.from({length:p-1},(_,i)=>m((i+1)**2)));
 const a=(A,B,C)=>-Array.from({length:p},(_,x)=>m(m(x*x)*x+A*m(x*x)+B*x+C)).reduce((s,x)=>s+(x===0?0:sq.has(x)?1:-1),0);
 const e=a(3,9,0), c=a(0,0,1);
 for(let z=0;z<p;z++){
  const z2=m(z*z),z3=m(z*z2),z4=m(z2*z2), k=m(z*(z4-1)*((p+1)/2));if(!k)continue;
  M[vals.indexOf(pow(k,(p-1)/3))]++;let r=0;
  for(let t=0;t<p;t++)r+=m((((t+4*z3)*t+6*z2)*t+4*z)*t+z4)===0;
  N[r]++;ordinary++;
 }
 for(let j=0;j<3;j++){
  const d=pow(g,(3-j)%3);
  if(3*M[j]!==p-5-3*a(0,0,pow(d,4))-a(0,0,pow(d,2)))throw Error(JSON.stringify({p,j,g,M}));
 }
 if(N[2]+N[3]||N[1]!==M[1]+M[2]||12+N[1]+4*N[4]!==p+1-3*e||24+12*N[4]!==p+1-4*c-9*e)throw Error(JSON.stringify({p,M,N,e,c}));
 if(p===109)example={p,M,N,g,zeta,e,c,x:24+12*N[4]};
 primes++;
}
return {primes,ordinary,example};
}
console.log(check(1201));
```
