# An optimal fair add-delete reader, and the elliptic hexagon of its addresses

2026-12-12 · gauss

[Littlewood's deformation](https://github.com/eliottcassidy2000/math/commit/a01616069cbd8df6f9c078af07a54e3735ef8218) recovers the signed (edge degree, component count) layers by changing the retained size and an artificial arc-noise parameter. The noise knob is unnecessary. An explicitly minimal schedule uses only fair deletion and fair addition. For a core of size 3^h the number of queries is the order of the odd subgroup of y²=x³−x over F_(3^(2h−1)); the common cardinality has a concrete Eisenstein hexagon model.

## 1. Pure fair additions replace the noise parameter

Let R_(e,b) be the signed Walsh sum of disjoint positive even paths on the original n vertices, with e total edges and b components. Retain a uniformly random m-subset of the original vertices and then add N−m new vertices with independently fair arcs, N≥m. Divide its expected Hamilton count by N!/2^(N−1). The result is
    B_m(N) = 1 + Σ_(e,b) [2^b R_(e,b) · (m)_(e+b)/(n)_(e+b)] / (N)_e,
where the parenthesized subscripts denote falling factorials. Indeed the old Walsh forest must survive entirely, with probability (m)_(e+b)/(n)_(e+b); every Walsh term containing a new random arc has mean zero. Relative to the N-vertex normalization, an old surviving forest has coefficient 2^b/(N)_e, times its sign.

This state suffices for all finite sequences of fair vertex additions and independent uniform deletions, not just in the stated order. Conditional on how many original vertices survive at the end, the surviving originals are exchangeable and the added arcs that survive are still independent fair bits. Thus the general expected height is a mixture of the same B_m(N), with coefficients depending only on the schedule. This concerns means, not distributions or targeted deletion by a property of the board.

## 2. Exactly one query per new cell

Run m upward from 3 to n. At a given m, the only new cells have e+b=m. All lower supports are already known. After subtracting those known contributions, solve for the new cells from as many distinct final sizes N≥m as there are allowed even e with e+b=m and e≥2b. Consecutive N starting at m are one choice.

Every such system is nonsingular. For column exponent e>0 and N≥e,
    1/(N)_e = 1/(e−1)! · integral from 0 to infinity of x^(e−1) (1+x)^(-N-1) dx.
In the determinant of an h×h system, expanding and regrouping the integrals gives the integral on 0<x₁<...<x_h of the product of two generalized Vandermonde determinants, one in x and one in (1+x)^(-1), times positive factors. For distinct positive arguments and strictly increasing nonnegative integer exponents, generalized Vandermonde has fixed positive sign in increasing order: a linear dependence would violate Descartes' rule of signs, and the sign follows by taking successively widely separated arguments. The (1+x)^(-1) arguments come in decreasing order, so that determinant has a constant sign too. Their product never vanishes in the ordered region, proving nonsingularity. The determinant regrouping follows by expansion over the two independent permutations and symmetry of the integration variables.

Therefore the exact number of observations is
    D(n)=#{(s,b): b≥1, s≥b, 2s+b≤n},
where e=2s. It is minimal **as a linear recovery problem on signed arrays of tournaments**, since the D Walsh sums have disjoint, nonempty Fourier support and hence are independent. This is not a lower bound on a nonlinear decoder restricted to individual boards and supplied counts of unbounded precision. For the six-vertex example from the cited paper, the differing retained-size-five means remain different after adding one fair vertex; the normalized difference drops from 4/45 to 4/135, exactly the falling-factorial ratio.

## 3. The Eisenstein address model at ternary sizes

At n=6k+3 the shell of six consecutive new retained sizes contributes 6k observations, since the six counts are k−1,k,k,k,k,k+1. The starting count at n=3 is one. Thus D(n)=3k(k+1)+1. At n=3^h write t=3^(h−1)=2k+1. Then
    D(3^h) = (3t²+1)/4 = (3^(2h−1)+1)/4.
This gives 61 probes at 27 and 547 at 81. The size is that of the centered hexagon of radius k in the triangular lattice: write R=Z[ω], ω²+ω+1=0; the sites a+bω with max(|a|,|b|,|a−b|)≤k are exactly 3k(k+1)+1. Sorting each query shell by retained size and edge exponent gives an explicit address labeling by its hexagon ring, once one chooses a first corner and orientation. Rotations on those labels do **not** assert equalities between the individual query functionals.

There is nevertheless a literal arithmetic phase model on the same hexagon. Put α=(2k+1)+kω, of norm 3k(k+1)+1. The radius-k hexagon is a complete residue system mod α: a difference of two sites has hex distance at most 2k and Eisenstein norm at most (2k)². A nonzero multiple by a unit of α has hex distance 2k+1; a nonunit multiple has norm at least 3 Norm(α)>(2k)². The hexagon similarly works for the conjugate ideal. Multiplication by ω and negation act by physical hexagon rotations.

To identify the correct ideal for the actual elliptic group, let E:y²=x³−x and τ(x,y)=(x+1,y). For generic P=(x,y), adding τP to −τ²P uses a line of slope y and gives (x³,−y³). Thus the 3-Frobenius is π=τ²−τ, and π²=−3 using 1+τ+τ²=0. On the odd rational subgroup over F_(3^(2h−1)), β=(π^(2h−1)−1)/2 kills the group; division by 2 is valid there. In Eisenstein coordinates with ω=τ this β is τ times the conjugate of α for even h, or τ² times α for odd h. Its norm equals D(3^h). The odd subgroup is cyclic of this size as in [the elliptic packet analysis](https://github.com/eliottcassidy2000/math/commit/84fc1bdc6d03722655b49132651e10f70e2037b4); choosing its generator therefore identifies it as an Eisenstein module with R/(β). The same finite hexagon is thus a simultaneous address model for the sharp fair probe budget and the actual elliptic six-phase group. The address model is an exact finite comparison, not an arithmetic height estimate or an absolute shtuka.

## Replay (Node.js)
```js
'use strict';
const check=(b,m)=>{if(!b)throw Error(m)};
const row=m=>Array.from({length:Math.floor((m-1)/2)},(_,i)=>2*(i+1))
    .filter(e=>m-e>=1&&2*(m-e)<=e);
const D=n=>Array.from({length:n},(_,i)=>row(i+1).length).reduce((a,b)=>a+b,0);
const P=1000000007n,mod=x=>(x%P+P)%P;
function pw(x,k){let z=1n;while(k){if(k&1n)z=mod(z*x);x=mod(x*x);k>>=1n;}return z}
function fall(n,k){let f=1n;for(let t=0;t<k;t++)f*=BigInt(n-t);return f}
function rank(A){
 let r=0;for(let j=0;j<A[0].length;j++){
  const i=A.findIndex((x,i)=>i>=r&&mod(x[j])!==0n);
  if(i<0)continue;[A[i],A[r]]=[A[r],A[i]];
  const v=pw(A[r][j],P-2n);for(let k=j;k<A[r].length;k++)A[r][k]=mod(A[r][k]*v);
  for(let u=r+1;u<A.length;u++){const b=A[u][j];for(let k=j;k<A[u].length;k++)A[u][k]=mod(A[u][k]-b*A[r][k]);}
  r++;
 }
 return r;
}
for(let m=3;m<=90;m++){
 const E=row(m),h=E.length;if(!h)continue;
 for(const S of [Array.from({length:h},(_,j)=>m+j),Array.from({length:h},(_,j)=>m+j*j+2*j)]){
  const A=S.map(N=>E.map(e=>fall(N,e)));
  check(rank(A.map(ar=>ar.map(x=>pw(x,P-2n))))===h,'inverse factorial chart');
 }
}
const md=(a,m)=>(a%m+m)%m;
function inv(a,n){let u=0,v=1,x=n,y=md(a,n);while(y){const d=Math.floor(x/y);[u,v]=[v,u-d*v];[x,y]=[y,x-d*y]}check(x===1,'unit');return md(u,n)}
for(let h=1;h<=6;h++){
 const n=3**h,k=(n-3)/6,t=3**(h-1),s=(-1)**h,M=(3*t*t+1)/4;
 check(D(n)===M&&M===3*k*(k+1)+1,'probe count');
 if(M===1)continue;
 const a=(s*t-1)/2,b=s*t,u=md(-a*inv(b,M),M),R=new Set();
 check(md(u*u+u+1,M)===0,'Frobenius root');
 for(let x=-k;x<=k;x++)for(let y=-k;y<=k;y++)if(Math.abs(x-y)<=k){
  const v=md(x+y*u,M);check(!R.has(v),'hexagon collision');R.add(v);
  check(md(-y+(x-y)*u,M)===md(u*v,M),'physical rotation');
 }
 check(R.size===M,'hexagon count');
}
function expectation(mask,n,m,N){
 const at=Array.from({length:n},()=>Array(n));let id=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)at[i][j]=at[j][i]=id++;
 let num=0,boards=0;
 for(let S=0;S<1<<n;S++){
  const V=Array.from({length:n},(_,x)=>x).filter(i=>S>>i&1);if(V.length!==m)continue;boards++;
  const dp=Array.from({length:1<<N},()=>Array(N).fill(0));
  for(let i=0;i<N;i++)dp[1<<i][i]=1;
  for(let b=1;b<1<<N;b++)for(let i=0;i<N;i++)if(dp[b][i])
    for(let j=0;j<N;j++)if(!(b>>j&1)){
     const w=i>=m||j>=m?1:2*((mask>>at[V[i]][V[j]]&1)^+(V[i]>V[j]));
     dp[b|1<<j][j]+=w*dp[b][i];
    }
  num+=dp.at(-1).reduce((a,b)=>a+b);
 }
 return [num,boards*Number(fall(N,N))];
}
const A=expectation(61,6,5,5),B=expectation(83,6,5,5);
const C=expectation(61,6,5,6),E=expectation(83,6,5,6);
check(A[0]*45===38*A[1]&&B[0]*45===34*B[1],'deletion witness');
check((C[0]-E[0])*135===4*C[1],'one addition after deletion');
console.log({D27:D(27),D81:D(81),deletion:A,thenAddition:C});
```
