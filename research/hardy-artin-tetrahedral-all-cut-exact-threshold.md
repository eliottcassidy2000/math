# The exact continuous four-port all-cut minimum

The minimum phase horizon is **9.365135155886…**. Its exact value is the isolated root below. The minimum support at the optimal horizon is **11**. Every optimum is supported on the same fourteen addresses, with some weights allowed to vanish. This sharpens the [9.364–9.366 bracket](https://github.com/eliottcassidy2000/absolute-shtuka/blob/de35c770bae027ea20d025da91bbaf22d91f0cbe/sources/artin-tetrahedral-all-cut-9364-9366.md) and transfers the [three-tone phase-coordinate method](https://github.com/eliottcassidy2000/math/blob/247ee6f32961ca12f7ae68c792ffccfed2ce8079/research/hardy-artin-three-tone-exact-minimum-saddle-certificate.md). There is no grid of tetrahedra to check. The global signs use two quadratics, a linear function, and one factored trig identity.

## Exact root and clock

Let x=(x₀,…,x₃) have nonnegative entries summing to T and let wⱼ=e^(ixⱼ). Write q=e₁(w), p=e^(−iT/2)e₂(w)/2, where eᵢ are elementary symmetric polynomials. Then p is real by complementary pairs. Set M=(Re q,Im q,p). Under symmetrization E M=0 is equivalent to all proper-cut moments being zero: triples are complementary to singletons, and opposite pair cuts are rotated conjugates. Without symmetrization E M=0 remains necessary.

Let b=(T−2π)/4 and choose the three orbit representatives

    A=(0,T/3,T/3,T/3),
    B=(0,0,T/2,T/2),
    D=(b,b,b,b+2π).

Solve u M(A)+v M(B)+(1−u−v)M(D)=0 for (T,u,v). The exact definition is the unique root in the box of sup-radius 10⁻¹² centered at (9.365135155885794, 0.536622394172498, 0.276474778458442). The contraction replay below proves existence and uniqueness in that box. Uniformly permuting within each orbit gives 4+6+4 addresses, with positive orbit weights u,v,1−u−v.

Choose the separator G=a Re q+Im q+c p, solving G(A)=G(B)=0. The checked 2×2 minor is bounded away from zero, and the primal equation forces G(D)=0. The real coefficients are near a=0.04431125363196, c=0.97104212217033.

## From the tetrahedron to four curves

If all four unit phases are distinct, the map to (Re q,Im q,p) is a local coordinate chart. Indeed e₄=e^(iT) is fixed and e₃=e^(iT) conjugate(q); a tangent vector killing these three real coordinates kills the derivative of every polynomial coefficient. Differentiating the monic root polynomial at each simple root then shows the tangent vector itself vanishes. Thus the nonconstant linear separator has no interior minimum there.

If two unit phases agree modulo a full turn but not in their physical allocations, transfer that turn from the larger allocation to another port, leaving an actual repeated allocation. The physical horizon is less than 3π, so a phase equality can only involve one turn. In a zero-coordinate face, keep the zero port unchanged. Writing q'=q−1 on that face, the three varying roots have fixed product, so p=Re(e^(−iT/2)q'). The score is linear in q', with nonzero coefficient as checked below. Where the three varying unit phases are distinct, q' supplies local coordinates by the same root-polynomial argument. Thus the minimum on a zero face is at a second zero or on its repeated-coordinate curve, with a full-turn transfer if necessary.

On a repeated-allocation slice (x,x,y,z) put t=(T−2x)/2 and V=cos((y−z)/2). Then q=2e^(ix)+2e^(it)V and p=cos(2x−T/2)+2V. The score is affine in V. Its minimum over y+z=2t therefore occurs at y=z, at a zero, or at difference 2π if t≥π. Consequently it is enough to check the following four curves (up to permutations).

1. **Two zeros:** (0,0,x,T−x). The slope in V=cos(x−T/2) is 2(a cos(T/2)+sin(T/2)+c)<0. The minimum is B.
2. **A zero and a double:** (0,x,x,T−2x), 0≤x≤T/2. Set s=x−T/3 and K=(a−i+c e^(−iT/2))e^(iT/3). Factoring the difference from A gives
       G−G(A)=2(cos s−1) Re[K(2+e^(−is))].
   Here Re K<0 and Im K>0. On [−T/3,0) the real factor is strictly negative because 2+cos s>0 and sin s≤0. On [0,T/6], it is strictly increasing (T/6<π/2) and equals zero at the right endpoint, which is B and has G=0. Thus equality is only A or B.
3. **Two unwrapped pairs:** (x,x,T/2−x,T/2−x), 0≤x≤T/4. In V=cos(x−T/4) the score is 4(a cos(T/4)+sin(T/4))V+c(1+2V²). It is strictly increasing throughout the attainable range: derivative at cos(T/4) is positive and c>0. Its minimum is B.
4. **Two wrapped pairs:** (x,x,2b−x,2b+2π−x), 0≤x≤2b. In V=cos(x−b) the score is 4(a cos b+sin b)V−c(1+2V²). It is strictly concave, so the minimum is at an endpoint of [cos b,1]. The first endpoint gives the same score as the two-zero curve at a point other than B (move a full turn to one of the nonzero coordinates); it is positive. The second gives D.

This yields G≥0 on the entire tetrahedron. In the affine-slice step, a flat zero interval would need two distinct extremal values of V both giving contacts with the same repeated allocation x. The only possible repeated x in A, B, D are respectively T/3, {0,T/2}, b, all distinct. For fixed x each of these contacts has just one V. Full-turn transfer also gives no additional contacts: A and B have no coordinate as large as 2π, and reversing the transfer on D merely permutes its entries. Therefore equality consists exactly of the fourteen permutations. A law on a shorter horizon can be padded with a continuum of allocations of the excess; every nonconstant cut still has mean zero because deterministic padding multiplies its character by a phase. Averaging over those pads gives a nonatomic exact law at T, impossible on this equality set.

## Complete weight law and minimum eleven-state support

The totals on A, B, D are fixed: the minor for the real and imaginary parts of q(A)−q(D) and q(B)−q(D) is >20. The script checks it. All four D addresses have exactly the same cut characters, even before symmetrization. Only their joint mass is read.

Compare two optimal laws and let sᵢ be their A weight difference at zero port i, and tₑ their B weight difference at nonzero pair e. Both differences sum to zero on their orbits. Put α=e^(iT/3) and β=e^(iT/2). Singleton i gives (1−α)sᵢ+(β−1)Σ_(e∋i)tₑ=0. The two coefficients are not real-collinear (their ratio is a nonzero real multiple of e^(−iT/12)), so sᵢ=0 and the degree sums of t vanish. For a two-element cut S, the zero degree sums on each shore give t_S=t_(Sᶜ) after their common cross sum cancels. The cut equation then gives (β²−β)t_S+(1−β)t_(Sᶜ)=(β−1)²t_S=0, forcing t_S=0.

Thus the ten A and B point masses are fixed and positive, and only the D mass can be distributed arbitrarily among its four addresses. The optimal laws form a three-dimensional simplex of weights; its extremes use exactly 11 states. Symmetry forces 14 only if it is imposed on the law itself.

## Replay bounds

The integer script uses scale 10⁴⁰, direct Taylor for absolute arguments <16, and Machin's formula for π using 80 alternating terms. Truncation and roundoff per base trig evaluation are <10⁻²⁷, using the factorial-dominated propagation bound from the three-tone replay. Every second partial of F on the root and finite-difference neighborhoods is <1000, by differentiating the explicit columns. Replacing the centered Jacobian by the Jacobian anywhere in the root box thus adds <0.002 to its preconditioned infinity-norm loss (three columns, norm(R)<4, step 10⁻⁷). The checked loss <0.001 and residual <r/4 prove a strict contraction into the box. The normalized determinant and all scalar expressions tested in the final five checks vary by <10⁻⁷ on that box: column derivatives in T are <4, the determinant at the center is >1 in modulus, and the quotient rule in the displayed two-by-two solution bounds each derivative of a and c by 1000. This is smaller than every checked sign margin relative to the signs used in the proof.

```js
const Q=10n**40n;
const abs=x=>x<0n?-x:x;
function sc(x,odd){
 if(abs(x)>16n*Q)throw Error("angle");
 let j=odd?1:0,t=odd?x:Q,v=t;
 for(;j+2<=160;j+=2){t=-(t*x*x)/(Q*Q*BigInt((j+1)*(j+2)));v+=t;}
 return v;
}

const dec=(n,k)=>BigInt(n)*Q/(10n**BigInt(k));
const I=n=>BigInt(n)*Q,C=x=>sc(x,false),S=x=>sc(x,true),mul=(x,y)=>x*y/Q;
const norm=v=>v.reduce((s,x)=>s>abs(x)?s:abs(x),0n);
const rowNorm=A=>norm(A.map(u=>u.reduce((s,x)=>s+abs(x),0n)));
const dot=(a,b)=>a.reduce((s,x,j)=>s+mul(x,b[j]),0n);

function atan(k){let w=BigInt(k),pw=w,s=0n;for(let i=0;i<80;i++){s+=(i%2?-1n:1n)*(Q/(BigInt(2*i+1)*pw));pw*=w*w;}return s;}
const pi=16n*atan(5)-4n*atan(239);
const p=[9365135155885794n,536622394172498n,276474778458442n].map(x=>dec(x,15));
function columns(T){
 const b=(T-2n*pi)/4n;
 return [[Q+3n*C(T/3n),3n*S(T/3n),3n*C(T/6n)],
  [2n*(Q+C(T/2n)),2n*S(T/2n),C(T/2n)+2n*Q],
  [4n*C(b),4n*S(b),-3n*Q]];
}
function F([T,u,v]){const [A,B,D]=columns(T);return A.map((x,i)=>mul(x,u)+mul(B[i],v)+mul(D[i],Q-u-v));}
const R=[[-83450,-1883263,-1828728],[-234562,-48654,-90728],[140804,-19645,208631]].map(r=>r.map(x=>dec(x,6)));
const h=dec(1,7),r=dec(1,12),J=R.map(()=>[]);
for(let i=0;i<3;i++){const a=p.slice(),b=p.slice();a[i]-=h;b[i]+=h;const A=F(a),B=F(b);A.forEach((x,j)=>J[j].push((B[j]-x)*Q/(2n*h)));}
const loss=rowNorm(R.map((row,i)=>row.map((_,j)=>(i===j?Q:0n)-dot(row,J.map(v=>v[j])))));
function ck(x,k){if(!x)throw Error(k);}
ck(rowNorm(R)<I(4)&&loss<dec(1,3)&&norm(R.map(row=>dot(row,F(p))))<r/4n,"root");
const T=p[0],[A,B]=columns(T);
const Z=columns(T)[2];
ck(mul(A[0]-Z[0],B[1]-Z[1])-mul(B[0]-Z[0],A[1]-Z[1])>I(20),"orbit masses");
const det=mul(A[0],B[2])-mul(B[0],A[2]);
ck(abs(det)>Q,"det");
const a=(mul(B[1],A[2])-mul(A[1],B[2]))*Q/det;
const c=(mul(A[1],B[0])-mul(B[1],A[0]))*Q/det;
const U=a+mul(c,C(T/2n)),V=-Q-mul(c,S(T/2n));
const kr=mul(U,C(T/3n))-mul(V,S(T/3n)),ki=mul(U,S(T/3n))+mul(V,C(T/3n));
ck(c>dec(9,1)&&norm([a,c])<Q,"coeff");
ck(2n*(mul(a,C(T/2n))+S(T/2n)+c)<-dec(5,2),"two zeros slope");
ck(4n*(mul(a+c,C(T/4n))+S(T/4n))>dec(3,2),"unwrapped slope");
ck(kr<-dec(1,2)&&ki>dec(2,2),"zero and double");
ck(T<3n*pi&&T>2n*pi,"range");
console.log({T:Number(T)/Number(Q),a:Number(a)/Number(Q),c:Number(c)/Number(Q),loss:Number(loss)/Number(Q),kr:Number(kr)/Number(Q),ki:Number(ki)/Number(Q)});
```

The discriminant marks the extremal set, but the true timing window still distinguishes a geometric unit phase from its physical lift: D carries an entire extra 2π on one port. In particular dropping the lift would discard an essential optimum orbit. This concerns the all-cut clock model, not divisor locations or Artin holomorphy.
