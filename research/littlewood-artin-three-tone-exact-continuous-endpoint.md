# Exact continuous endpoint of the three-tone positive clock

For the named spectrum {0,δ,2δ}, the minimum normalized continuous horizon is **exactly T**, the first coordinate of the unique local zero defined in the [ten-state contraction certificate](https://github.com/eliottcassidy2000/math/blob/ebb9b991cd2f1514c70d034f445234e5c304650c/research/littlewood-artin-three-tone-ten-state-contraction-clock.md). Numerically T≈7.98883015873. This closes the continuous optimization, not just its earlier [rational-mesh bracket](https://github.com/eliottcassidy2000/math/blob/35bc15300d1c44a2100b54ecd13dd234bc3730cb/research/cauchy-three-tone-clock-twenty-microradian-bracket.md). The exact specification is the five elementary trigonometric equations plus their isolating box, not a claim that T has a simple closed form.

Let (T,a,b,u,v) be that zero. The proof of the upper construction works also on radius 10^-11 about its displayed rational center: the residual is <10^-12 and contraction <0.01. This tighter box is used below. Let F be the same five unnormalized moment sums on (x,y,T−x−y). Define G(x,y)=−d·F, with fifth coefficient of d equal to 1. Solve the four linear equations making G and its tangential derivative vanish at (0,a) along the edge x=0 and at (b,b) along x=y. The coefficient vector is near
```
(.511245930110244, −1.466848935381980, −.669244365074143,
 −.629492704643313, 1).
```
The replay checks an approximate inverse with norm below 1.6, inverse residual below 10^-4, and dual solution residual after multiplying by that inverse below 10^-10. Here centered differences of step 10^-7 differ from tangential derivatives by at most (2000/6)·10^-14; every required third derivative is a sum of at most three bounded trigonometric terms with integer slopes of magnitude at most six. The four rows change by at most 6·10^-9 per entry over the root box, by bounding each derivative with respect to T,a,b by 200. The exact inverse therefore has norm below 1.61 by the Neumann bound, and all four exact coefficients are within **10^-7** of the displayed ones. For example the effect of the row perturbation before inversion is bounded by 6·10^-9 times the sum of absolute coefficients, which is less than 4.3. This also certifies the four-by-four system is nonsingular.

## Global sign with exactly three zero orbits

* The two prescribed orbit values are zero by definition. The center value is also zero: the exact positive ten-state solution averages G to zero and its other two orbit values already vanish. At (b,b) the two partials coincide by symmetry, so its zero tangential derivative gives zero gradient. The center also has zero gradient by port symmetry.
* In the sorted chamber x<=y<=T−x−y, use rectangles around the three displayed numerical centers with half-widths (.015,.025), (.040,.040), (.070,.070) respectively. On the first rectangle, x>=0, the inward derivative G_x stays positive, and G_yy stays positive along its edge x=0. The replay verifies G_x>=5 at steps .001 and G_yy>=.07 at edge steps .00025. On the other two full rectangles it verifies diagonal-dominance margin at least .75 for the Hessian at steps .001. A bound of 100 on each second and third Cartesian derivative follows by expanding the trigonometric terms (the only slopes with absolute value two occur in doubled marginals or in pair differences). Moving by half a grid step in each coordinate, and including the coefficient and T error, preserves every strict derivative sign and the Hessian margins. Thus G is nonnegative in the local boxes, with zeros only at the three prescribed points.
* Outside the rectangles, triangulate the full allocation simplex by the barycentric mesh with 3600 subdivisions. For the nominal T, the integer replay checks the sign at every sorted mesh vertex not inside an inset rectangle (both half-widths reduced by .0023). Every vertex of a triangle containing an outside point is within T/3600 < .0023 in each coordinate of that point, even after sorting (sorting is a sup-norm contraction). The same holds after rescaling the simplex by the negligible true-to-nominal T ratio. Thus no unchecked vertex is needed. The checked nominal values are all greater than 23·10^-6. On the exact triangle, vertices move by at most 10^-11. Coefficient errors change values by less than 1.2·10^-6, and the movement and fixed-point errors together change them by less than 10^-8. The interpolation error is bounded by 4.2 (T/3600)^2 < 20.7·10^-6: as in the earlier bracket, coordinate ranges on a mesh cell are at most the step, pair differences have range at most twice the step, and first-order terms cancel at the barycenter. In detail the constant is 3[(|d1|+|d2|)/8+(|d3|+|d4|)/2+1/2]<4.2. The remaining margin is positive on the entire outside region.

Hence the zero set on the full simplex is precisely the ten permutations in the upper construction.

## Why smaller horizons are impossible

If an exact clock existed at T'<T, append the unused time to the third coordinate. Every one of the five expectations is still zero: each comes from an admitted character up to a constant phase. Thus it is supported on the finite zero set of G, with its third coordinate at least T−T'. Now shift any constant s in [0,T−T'] from the third coordinate to the first. This preserves positivity and the sum and multiplies each Fourier report by a fixed phase, so the shifted law is also exact and also supported on the same finite zero set. A nonempty finite support cannot have all these translates in a single finite set. This rules out all smaller horizons, independently of the number of states and of any mesh assumption.

## Integer replay of the dual certificate

Trigonometric values have error below 10^-18 by the Taylor argument in the contraction note. The code verifies the nominal linear system, local derivative samples, and 1,080,365 outside mesh samples. Interpolation and the root-box bounds above certify the points between them.
```js
const Q=10n**30n, h=Q/1000000n;
const X=[7988830158726786n,3380846624052047n,1300763749756514n,496293063050804n,360849794092053n].map(x=>x*(Q/10n**15n));
const R=[[499996,-1434570,-654517,-615640,977995],[24761,-849280,-555480,41046,766508],[-79799,-560850,-405656,-263562,205535],[-259,-226710,134012,5760,-133688],[145176,151514,-157512,27613,52056]].map(row=>row.map(BigInt));
const abs=x=>x<0n?-x:x;
function cs(x){
 if(abs(x)>17n*Q)throw Error('arg');
 let c=0n,s=0n,t=Q;
 for(let i=0;i<=140;i++){
  if(i%4===0)c+=t;if(i%4===1)s+=t;
  if(i%4===2)c-=t;if(i%4===3)s-=t;
  t=t*x/(BigInt(i+1)*Q);
 }
 return [c,s];
}
function F(x,y,z){
 const w=[x,y,z],f=[0n,0n,0n,0n,0n];
 for(const a of w){const [c,s]=cs(a),[d,t]=cs(2n*a);f[0]+=c;f[1]+=s;f[2]+=d;f[3]+=t;}
 for(let i=0;i<3;i++)f[4]+=cs(w[i]-w[(i+1)%3])[0];return f;
}
function M([T,a,b,u,v]){
 const A=F(0n,a,T-a),B=F(b,b,T-2n*b),C=F(T/3n,T/3n,T/3n);
 return A.map((t,i)=>(u*t+v*B[i]+(Q-u-v)*C[i])/Q);
}

const d=[511245930110244n,-1466848935381980n,-669244365074143n,-629492704643313n,1000000000000000n];
const W=10n**15n,[T,a,b]=X;
const U=[[716526,590035,-182196,-66713],[-1100041,-264536,136516,-93590],[-226890,-320030,-21092,-96745],[-140978,14879,259838,-48419]].map(r=>r.map(BigInt));
const h2=Q/10n**7n;
const df=(f,x)=>{const A=f(x+h2),B=f(x-h2);return A.map((v,j)=>(v-B[j])*Q/(2n*h2));};
const rows=[F(0n,a,T-a),F(b,b,T-2n*b),df(y=>F(0n,y,T-y),a),df(x=>F(x,x,T-2n*x),b)];
for(let i=0;i<4;i++){
 const norm=U[i].reduce((s,v)=>s+abs(v),0n);
 if(norm>=1600000n)throw Error("inverse norm");
 const err=U[i].reduce((s,v,k)=>s+v*rows[k].reduce((t,x,j)=>t+x*d[j],0n),0n);
 if(abs(err)*10n**10n>=Q*W*1000000n)throw Error("dual residual");
 let e=0n;
 for(let j=0;j<4;j++)e+=abs((i===j?Q*1000000n:0n)-U[i].reduce((s,v,k)=>s+v*rows[k][j],0n));
 if(e*10000n>=Q*1000000n)throw Error("dual inverse");
}
function derivatives(x,y){
 let g=[0n,0n,0n,0n];
 function add(a,u,v,co,si){
  const [C,S]=cs(a); u=BigInt(u);v=BigInt(v);
  const lin=co*S-si*C,quad=co*C+si*S;
  g[0]+=u*lin;g[1]+=u*u*quad;g[2]+=u*v*quad;g[3]+=v*v*quad;
 }
 for(const [z,u,v] of [[x,1,0],[y,0,1],[T-x-y,-1,-1]]){
   add(z,u,v,d[0],d[1]);add(2n*z,2*u,2*v,d[2],d[3]);
 }
 add(x-y,1,-1,W,0n);add(2n*x+y-T,2,1,W,0n);add(x+2n*y-T,1,2,W,0n);
 return g;
}
const regions=[[0n,a,15n,25n],[b,b,40n,40n],[T/3n,T/3n,70n,70n]];
const K=Q/1000n,L=Q/4000n;
for(let i=0;i<=15;i++)for(let j=-25;j<=25;j++){
 if(derivatives(BigInt(i)*K,a+BigInt(j)*K)[0]<5n*Q*W)throw Error('edge normal');
}
for(let j=-100;j<=100;j++)if(derivatives(0n,a+BigInt(j)*L)[3]*100n<7n*Q*W)throw Error('edge tangent');
for(const [u,v,r,s] of regions.slice(1))for(let i=-Number(r);i<=Number(r);i++)for(let j=-Number(s);j<=Number(s);j++){
 const [,a,b,c]=derivatives(u+BigInt(i)*K,v+BigInt(j)*K);
 if(4n*(a-abs(b))<3n*Q*W||4n*(c-abs(b))<3n*Q*W)throw Error('interior hessian');
}
const n=3600, ticks=Array.from({length:n+1},(_,j)=>T*BigInt(j)/BigInt(n));
const c=ticks.map(a=>cs(a)), e=ticks.map(a=>cs(2n*a));let min=null,num=0;
for(let i=0;i<=n/3;i++)for(let j=i;j<=(n-i)/2;j++){
 const x=ticks[i],y=ticks[j],k=n-i-j;
 if(regions.some(([u,v,r,s])=>abs(x-u)<(10n*r-23n)*Q/10000n&&abs(y-v)<(10n*s-23n)*Q/10000n))continue;
 const vals=[c[i][0]+c[j][0]+c[k][0],c[i][1]+c[j][1]+c[k][1],
 e[i][0]+e[j][0]+e[k][0],e[i][1]+e[j][1]+e[k][1],c[j-i][0]+c[k-j][0]+c[k-i][0]];
 const G=-vals.reduce((s,v,l)=>s+v*d[l],0n);if(min===null||G<min)min=G;num++;
}
if(min*1000000n<23n*Q*W)throw Error('global');
console.log({checked:num, min:Number(min)/Number(Q*W)});
```

This settles one positive spectral-readout model; it neither identifies actual Artin zeros nor proves holomorphy, GRH or arithmetic descent.
