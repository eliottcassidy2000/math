# A two-sided certified band for the continuous Collatz phase spread

For the stationary CDF F of the fair affine chain x→x/2 or (3x+1)/2, let G(u)=F(u)/u on [1/2,1]. This is twice the leading small-wall escape coefficient by the [dyadic escape law](https://github.com/eliottcassidy2000/math/blob/4ec407880b08e23d338bed1dac67ec9633d62724/research/riemann-collatz-small-intercept-leading-escape-law.md). The ratio of largest to smallest phase coefficient satisfies **1.0256 < max G / min G < 1.0312**. In particular the spread exceeds 2.56%, compared with the [earlier 1.2% lower certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/c43f4d7f105b15d727fab210375e10086270105c/abstract-concepts/collatz-dyadic-escape-profile-quantified-oscillation.md). This certifies the continuous model, not an integer Collatz statement. It bounds a ratio of extrema, not their locations.

## Exact enclosure

The stationary equation is (2F(x)=F(2x)+F((2x-1)/3)), with F(y)=0 for y≤0 (the stationary height is strictly positive). Putting q=1/2, the stationary law has E√X<11: (1+√3)/(2√2)<.966, and the triangle inequality for square roots bounds the contribution of the odd translation by √(1/2)/2<.354. The perpetuity from zero gives the same moment bound by summing the geometric series, without assuming stationarity has a moment. Thus F(x)≥1−11/32768 for x≥2^30.

Sample every octave from −16 through 30 on the dyadic mesh x=(i/1024)·2^e, 1024≤i<2048. Begin with lower 0 and upper 1 on the mesh. For each predecessor evaluate its lower (upper) by rounding the argument down (up) to the mesh, then round the mean outward in units of 2^−40. For a positive lower predecessor below the grid use zero. Above the grid the only possible predecessor here is 2x, so use the moment lower bound and upper 1. Monotonicity and the stationary equation prove by induction that every iteration is an enclosure; convergence does not need to be assumed.

For adjacent mesh points u_i,u_(i+1) in [1/2,1], monotonicity gives L_i/u_(i+1) ≤ G(u) ≤ U_(i+1)/u_i throughout the interval. As a separate two-point witness, G(763/1024)/G(1/2)>1.0256 by the lower and upper enclosures, respectively. The replay tests all 1024 intervals and proves the upper ratio <1.0312. The resulting approximate raw certificate ratios are 1.02567843 and 1.03112015; the assertions use only exact integer inequalities.

## Replay

Binary64 stores the grid, the products 3x and 2x−1 used for exact predecessor comparisons, and the fixed-point integer updates exactly at these sizes. The division by two is exact and floors/ceilings round in the declared directions. The phase comparisons use BigInt.

```js
function solve(K=256,N=1800){
 const loE=-16,hiE=30, U=2**40, g=[];
 for(let e=loE;e<=hiE;e++)for(let i=K;i<2*K;i++)g.push(i/K*2**e);
 let L=new Float64Array(g.length),A=new Float64Array(g.length).fill(U),l=L.slice(),a=A.slice();
 let jlo=[],jhi=[];
 for(let y of g){let z=2*y-1,lo=0,hi=g.length;
 while(lo<hi){let m=(lo+hi)>>1;if(3*g[m]<z)lo=m+1;else hi=m;}
 jhi.push(z<=0?-2:lo);jlo.push(z<=0?-2:(lo<g.length&&3*g[lo]===z?lo:lo-1));}
 const T=U-11*(U/32768);
 for(let n=0;n<N;n++){for(let j=0;j<g.length;j++){
 let d=j+K, b=jlo[j], c=jhi[j];
 l[j]=Math.floor(((d<g.length?L[d]:T)+(b<0?0:L[b]))/2);
 a[j]=Math.ceil(((d<g.length?A[d]:U)+(c===-2?0:c===g.length?U:A[c]))/2);
 }[L,l]=[l,L];[A,a]=[a,A];}

 const p=(-1-loE)*K;
 const f0=BigInt(U);
 const l0=155370518164n, u0=238511077641n;
 for(let j=0;j<K;j++){
   if(BigInt(L[p+j])*1025n<l0*BigInt(K+j+1))throw Error("phase lower");
   if(BigInt(A[p+j+1])*1526n>u0*BigInt(K+j))throw Error("phase upper");
 }
 if(BigInt(L[p+502])*1024n*10000n<=10256n*BigInt(A[p])*1526n)throw Error("spread lower");
 if(u0*1025n*10000n>=10312n*l0*1526n)throw Error("spread upper");
 return [L[p+502],A[p]];
}
console.log(solve(1024,1800));
```
