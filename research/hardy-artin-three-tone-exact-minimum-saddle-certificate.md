# Exact continuous three-tone minimum: the symmetric phase sum gives a saddle

For the spectrum {0,δ,2δ}, the minimum over all positive correlated continuous clocks is **T*=7.988830158727…** in units of δ times the horizon. Its exact definition is the unique root in the rational box below, not the displayed decimal. A 10-state clock attains it. Every optimum is supported on those ten points; the statement here does not need uniqueness of nonsymmetric weights. This is a timing theorem, not an Artin divisor theorem.

The starting points are [Cauchy's certified 0.00002-radian bracket](https://github.com/eliottcassidy2000/math/blob/35bc15300d1c44a2100b54ecd13dd234bc3730cb/research/cauchy-three-tone-clock-twenty-microradian-bracket.md) and [Littlewood's ten-state contraction construction](https://github.com/eliottcassidy2000/math/blob/ebb9b991cd2f1514c70d034f445234e5c304650c/research/littlewood-artin-three-tone-ten-state-contraction-clock.md). The new step is a global separator whose only equality points are the three construction orbits. The replay is independent of both previous horizon calculations.

## Exact clock

A state is (x,y,z)≥0 with x+y+z=T, the third port representing slack. Cancel every nonconstant E exp(i(rx+sy+tz)), r,s,t in {0,1,2}, where the all-equal cases are omitted. Common shifts of the labels only give a fixed phase, so these are the usual eighteen signed tests. Permutation invariance lets us use the unnormalized five readings

    m = (Σcos x, Σsin x, Σcos 2x, Σsin 2x, Σ_{pairs} cos(x−y)).

For an exchangeable law these are equivalent to all the tests: with two equal labels use a single marginal, and with three distinct labels use a difference. Every exact law, not just exchangeable ones, has E m=0.

Let A=(0,a,T−a), B=(b,b,T−2b), C=(T/3,T/3,T/3). The exact parameters (T,a,b,u,v) are the solution of

    u m(A)+v m(B)+(1−u−v)m(C)=0

within sup-radius 10⁻¹² of the rational center p in the replay. Averaging each orbit uniformly and weighting them by u,v,1−u−v gives a positive law on 6+3+1 points.

## From the simplex to two curves

Let G = d·m with d₅=1. Choose the first four entries so that G(A)=G(B)=G(C), and the derivatives along (0,a,T−a) and (b,b,T−2b) vanish at A and B. These four linear equations have a unique solution near the vector d in the replay. Here G(A)=G(B)=G(C)=0 since the exact clock gives E G=0.

Write q=e^(ix)+e^(iy)+e^(iz) and P=e^(iT). Newton's identity gives the second harmonic sum q²−2P conjugate(q), and the pair cosine sum is (|q|²−3)/2. Thus G in q is a real quadratic, with Hessian eigenvalues 1±2√(d₃²+d₄²) using one-based indices. It is a saddle. At an interior point where the three unit phases are distinct, the two derivatives of q are i(e^(ix)−e^(iz)) and i(e^(iy)−e^(iz)). They are linearly independent over the reals: three distinct points of the circle are not collinear. The inverse function theorem and the positive Hessian direction rule out any maximum there.

Every maximum is therefore on a zero-coordinate edge or has a repeated unit phase. If the phases repeat while their nonnegative coordinates differ, the larger coordinate contains a full turn; transfer that turn to the third coordinate. Since T<4π, the difference can only be 2π. The transfer preserves q and reaches the curve (x,x,T−2x). This covers the modular seam without losing its actual lift.

On the edge, G is a quadratic in X=cos(a−T/2) because the frequencies reduce to cos(a−T/2) and cos(2a−T). Its quadratic coefficient is 2+4(d₃ cos T+d₄ sin T)<−0.1. The exact contact is stationary in a and sin(a−T/2)≠0, so its X is the unique maximum. The only preimages in [0,T] are a and T−a.

On the repeated-coordinate curve the replay checks 1000 intervals. In two connected groups around b and T/3 the score is strictly concave. Their stationary points are b (by the dual system) and T/3 (by symmetry), both with value zero. On all other intervals the score is strictly negative. Thus the only equality points after permutations are A,B,C. None of these has a coordinate ≥2π; the full-turn transfer cannot introduce another equality point because its target has a coordinate ≥2π.

No smaller horizon can work. Add nonnegative deterministic phase allocations with sum T*−T to the three coordinates of an exact shorter clock. Every required Fourier zero survives, since it only gets multiplied by a phase. Vary the amount added to the first vs. second port uniformly on an interval of positive length. This gives a nonatomic exact law at T*, contradicting the ten-point equality set. The infimum is therefore attained and equal to the exact root above.

## Bounds behind the integer replay

Fixed-point trig uses Q=10⁴⁰. All arguments have magnitude <16. The alternating Taylor tail beyond degree 160 is below 10⁻⁸⁰; propagated integer roundoff is at most a modest multiple of cosh(16) times one unit per term. Including fixed-point arithmetic, each displayed function evaluation has error <10⁻²⁷. The same bound up to a factor 10⁷ applies to the finite-difference Jacobian evaluation (and is negligible here).

On the primal box and the 10⁻⁷ finite-difference neighborhoods, every second partial of its moment map has magnitude <1000. This follows directly by differentiating sums of three sinusoids with harmonic at most 2 and affine phase derivatives of magnitude at most 4, and the affine weights in [0,1]. Replacing the centered Jacobian estimate by the actual Jacobian anywhere in the box thus costs <0.003 in the infinity norm after multiplying by R₀ (five columns, norm(R₀)<5, and per-entry error ≤1000(10⁻⁷+5·10⁻¹²)). With the checked loss <0.001 and residual <r₀/4, p↦p−R₀A(p) is a strict contraction into the box. The dual's four-row array, including its fixed fifth column, has entrywise derivatives <200 in T,a,b, directly from the same phase formulas. Moving to the true primal root changes its entries by <6·10⁻¹⁰. With norm(R₁)<1 and sum of the absolute five coefficients <5, this adds <3·10⁻⁹ to its checked residual and <2.4·10⁻⁹ to its checked matrix loss. The affine dual map is also a contraction into its stated radius 10⁻⁸. The inverse matrices used in both contractions are nonsingular by the checked Jacobian loss. All strict quadratic coefficient tests survive those radii.

On the repeated-coordinate curve the absolute second and third derivatives of G are less than 100 and 300: frequencies of the singleton terms are 1,2, and 2,4, and the two nonconstant pair terms have frequency 3. Moving the parameters and coefficients within their boxes changes the sampled scores and second derivatives by <10⁻⁵, including the motion of the mesh endpoints. The mesh gap is <0.004. From left-end curvature <−2, third derivative bound 300 gives strictly negative curvature on each designated interval. In the other intervals, interpolation error <100·0.004²/8=0.0002 cannot consume the checked 0.001 sign margin. The designated runs are contiguous because their left endpoints satisfy an interval test about b or T/3 at the rational center; both true contacts are strictly interior to their respective runs.

## Integer replay (Node.js)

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
const p=[7988830158726785n,3380846624052047n,1300763749756514n,496293063050804n,360849794092053n].map(n=>dec(n,15));
const d=[511245930113685n,-1466848935371667n,-669244365065752n,-629492704635327n].map(n=>dec(n,15));
const pairs=[[0,1],[0,2],[1,2]];
function mom(t,x,y,g=[0,0,0],order=0){
 const w=[x,y,t-x-y];
 const sum=(fun)=>w.reduce((s,x,j)=>s+fun(x,g[j]),0n);
 const trig=(odd,k,x,h)=>{
  const f=odd?S:C,df=odd?C:(x=>-S(x));
  return order===0?f(BigInt(k)*x):order===1?BigInt(k*h)*df(BigInt(k)*x):-BigInt((k*h)**2)*f(BigInt(k)*x);
 };
 return [sum((x,h)=>trig(false,1,x,h)),sum((x,h)=>trig(true,1,x,h)),
 sum((x,h)=>trig(false,2,x,h)),sum((x,h)=>trig(true,2,x,h)),
 pairs.reduce((s,[i,j])=>s+trig(false,1,w[i]-w[j],g[i]-g[j]),0n)];
}
const sub=(a,b)=>a.map((x,i)=>x-b[i]);
function A([t,a,b,u,v]){const x=mom(t,0n,a),y=mom(t,b,b),z=mom(t,t/3n,t/3n);
 return x.map((m,i)=>mul(u,m)+mul(v,y[i])+mul(Q-u-v,z[i]));}
function B([t,a,b]){
 const Z=mom(t,t/3n,t/3n);
 return [sub(mom(t,0n,a),Z),sub(mom(t,b,b),Z),mom(t,0n,a,[0,1,-1],1),mom(t,b,b,[1,1,-2],1)];
}
const R0=[[499996,-1434570,-654517,-615640,977995],[24761,-849280,-555480,41046,766508],[-79799,-560850,-405656,-263562,205535],[-259,-226710,134012,5760,-133688],[145176,151514,-157512,27613,52056]].map(r=>r.map(n=>dec(n,6)));
const R1=[[68089,118563,-182196,-66713],[-422811,227872,136516,-93590],[44542,-122674,-21092,-96745],[-78396,60382,259838,-48419]].map(r=>r.map(n=>dec(n,6)));
function loss(R,J){return rowNorm(R.map((r,i)=>r.map((_,j)=>(i===j?Q:0n)-dot(r,J.map(x=>x[j])))));}
const h=dec(1,7),r0=dec(1,12),r1=dec(1,8);
const J=A(p).map(()=>[]);
for(let i=0;i<p.length;i++){
 const l=p.slice(),r=p.slice();l[i]-=h;r[i]+=h;
 sub(A(r),A(l)).forEach((x,j)=>J[j].push(x*Q/(2n*h)));
}
function ck(x,k){if(!x)throw Error(k);}
ck(rowNorm(R0)<I(5)&&loss(R0,J)<dec(1,3)&&norm(R0.map(r=>dot(r,A(p))))<r0/4n,"primal");
const D=B(p);
ck(rowNorm(R1)<Q&&loss(R1,D.map(r=>r.slice(0,4)))<dec(1,3)&&norm(R1.map(r=>dot(r,D.map(row=>dot(row,[...d,Q])))))<r1/8n,"dual");
ck(mul(d[2],d[2])+mul(d[3],d[3])>dec(3,10),"saddle");
ck(2n*Q+4n*(mul(d[2],C(p[0]))+mul(d[3],S(p[0])))<-dec(1,10),"edge");
const [T,,b]=p;
const score=(x,k)=>dot(mom(T,x,x,[1,1,-2],k),[...d,Q]);
const N=1000;
let top=-I(100),bend=-I(100),count=0;
for(let j=0;j<N;j++){
 const x=T*BigInt(j)/BigInt(2*N),y=T*BigInt(j+1)/BigInt(2*N);
 if(abs(x-b)<dec(5,2)||abs(x-T/3n)<dec(5,2)){
  const v=score(x,2);
  if(v>bend)bend=v;
  ck(v<-I(2),"concavity "+j);count++;
 }else{
  for(const t of [x,y]){const v=score(t,0);if(v>top)top=v;ck(v<-dec(1,3),"sign "+j);}
 }
}
const normFloat=x=>Number(x)/Number(Q);
console.log({primalResidual:normFloat(norm(A(p))),primalLoss:normFloat(loss(R0,J)),dualLoss:normFloat(loss(R1,D.map(r=>r.slice(0,4)))),top:normFloat(top),bend:normFloat(bend),count});
```

## Structural translation

The three directed edge reads and the two harmonic marginal pairs are not separate coordinates for proving the location of the maximum. The first elementary symmetric function is a planar coordinate off the repeated-root set; the third is fixed, and the second is its conjugate times that fixed product. The repeated-vertex curve plays the role of the discriminant seam, while the triangle edge retains a marked zero. This is an exact way to retain the labeled overlap without keeping the whole triangular grid. The reduction relies on the consecutive three-tone spectrum: a higher harmonic produces a higher-degree polynomial in the planar coordinate, and need not be a saddle.
