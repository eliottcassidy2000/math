# Project 03: tame units preserve the marked branch lattice and deep wild slopes are exact

Extend the [complete weighted p-ordering formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/16d993c72526218748ad9afc370979c5c8a57670/sources/project03-single-wild-jet-complete-smith-via-weighted-p-ordering.md). Removing the tame unit is an equality of sublattices in the *same physical jets*, not merely an equality of their Smith factors. It also gives a precise stable slope for every ordered exponent and a product-free way to initialize the weight formula. The [nested physical sampler](https://github.com/eliottcassidy2000/absolute-shtuka/blob/41bd48f539c86641deb8ee804d07d33921c16f65/sources/project03-wild-jet-nested-physical-smith-sampler.md) gives a faster method for computing all Smith values at one fixed stride; the assertion here is invariance and comparison across strides.

## Equality in a fixed marked branch

In R[T]/T^(N+1) let q=p^s and d=q u with p not dividing u. Set Y_q=(1+T)^q−1. Then Y_d=(1+Y_q)^u−1. Substitution by (1+y)^u−1 is an automorphism of R[y]/y^(N+1): its linear coefficient u is a unit and recursively inverting the series loses no digits. The images of R[y]/y^(N+1) under y↦Y_q and y↦Y_d are therefore literally equal as submodules and as subalgebras of the marked physical jet. At a general unit root normalize T by alpha and scale the target parameter by the unit alpha^d. Taking the product branch by branch gives this equality for the intrinsic split target even when the root labels are not changed. It does not claim that an arbitrary raw unsplit bank is unchanged, or that the same common powered root is preserved when d changes.

## Product-free weights and affine stabilization

Let rho=v_R(p). In the cited inverse-minor formula use d=q. The starting leaf weight w_a(j)=v_p(product_(k<a)(j−qk)) is:
- zero if a=0;
- a v_p(j) if p^s does not divide j, because each factor has that valuation;
- infinite if j=qv with v<a, because a labeled seed occurs;
- a s+v_p(v!)−v_p((v−a)!) otherwise, by the consecutive falling factorial.

Thus one prefix table of factorial valuations supplies every leaf weight without constructing a long product. The other terms are the same residue-tree pair penalty as in the pinned theorem. In the range p^s>N every nonzero label j is in the second case and only label 0 is forbidden for a>0. The minimizing weights and pair penalties for every partial sum are then independent of s. Apply the pinned tail-sum theorem at s and s+1 and take successive differences. If lambda_j indexes the ordered Smith exponents for j=0,...,N, the resulting exact change is

    lambda_j(s+1) − lambda_j(s) = rho · j   (p^s>N).

The same selected minimizers in the residue-weight formula work at all larger s. This is a stability statement about Smith dimensions of the split target, not a uniform estimate of comparison between two unsplit banks. The relative marked comparison may remember more.

A replay checked 408 profiles over p=2,3,5, including tame factors 1 and p+1 and the affine transition where its hypothesis holds. For p=3 and N=8 the s=2 profile is (0,1,2,5,7,10,13,16,18); at s=3 it becomes (0,2,4,8,11,15,19,23,26). This continues the original [Project 03 offset bookkeeping](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-03/src/P/M35734.lean#L88-L130) only through the separate local model. No global descent theorem follows.

```js

function calc(p,s,N){
 const vp=x=>{let k=0;if(!x)return Infinity;while(x%p===0){x/=p;k++;}return k;};
 const f=[0];for(let j=1;j<=N;j++)f.push(f.at(-1)+vp(j));
 const d=p**s,S=[0];for(let j=0;j<=N;j++)S.push(S.at(-1)+s*j+f[j]);let prev=0,L=[];
 for(let a=N;a>=0;a--){
  const A=new Map();
  for(let j=0;j<=N;j++){
   let w=0;
   if(a&&j%d===0){const z=j/d;if(z<a)continue;w=a*s+f[z]-f[z-a];}
   else if(a)w=a*vp(j);
   A.set(j,[w]);
  }
  let Q=1;while(Q<=N)Q*=p;let Y=A;
  while(Q>1){Q/=p;let B=new Map();for(const [j,vs] of Y){
   let z=j%Q;if(!B.has(z))B.set(z,[]);B.get(z).push(...vs);}
   for(const x of B.values()){x.sort((a,b)=>a-b);if(Q>1)for(let i=0;i<x.length;i++)x[i]+=i;}Y=B;
  }
  let e=Y.get(0).slice(0,N+1-a).reduce((x,y)=>x+y,0), sum=S[N+1]-S[a]-e;
  L.push(sum-prev);prev=sum;
 }return L.reverse();
}
function choose(n,k){if(k>n)return 0n;let q=1n;for(let i=1;i<=k;i++)q=q*BigInt(n-i+1)/BigInt(i);return q;}
function actual(p,d,n){
 const P=BigInt(p), L=180, Q=P**BigInt(L), norm=x=>(x%Q+Q)%Q;
 const v=x=>{let t=0;if(!x)return L;while(x%P===0n){x/=P;t++;}return t;};
 const inv=a=>{let r=Q,x=1n,y=0n;while(r){let q=a/r;[a,r]=[r,a-q*r];[x,y]=[y,x-q*y];}if(a!==1n)throw Error("unit");return norm(x);};
 const A=Array.from({length:n+1},(_,i)=>Array.from({length:n+1},(_,j)=>choose(d*j,i)%Q));let out=[];
 for(let a=0;a<=n;a++){let m=L,r=0,c=0;
  for(let i=a;i<=n;i++)for(let j=a;j<=n;j++){let z=v(A[i][j]);if(z<m){r=i;c=j;m=z;}}
  if(m===L)throw Error("precision");out.push(m);
  [A[a],A[r]]=[A[r],A[a]];for(const W of A)[W[a],W[c]]=[W[c],W[a]];
  let u=P**BigInt(m),s=inv(A[a][a]/u);for(let i=a+1;i<=n;i++){let b=A[i][a]/u*s%Q;for(let j=a;j<=n;j++)A[i][j]=norm(A[i][j]-b*A[a][j]);}
 }return out;
}
let tests=0;
for(let p of [2,3,5])for(let s of [0,1,2,3])for(let N=1;N<=17;N++)for(let u of [1,p+1]){
 const a=calc(p,s,N),b=actual(p,p**s*u,N);if(String(a)!==String(b))throw Error([p,s,N,u,a,b]);
 if(p**s>N){const next=calc(p,s+1,N);if(!a.every((v,i)=>next[i]-v===i))throw Error([p,s,N]);}
 tests++;
}
console.log({tests,example:calc(3,2,8),next:calc(3,3,8)});

```
