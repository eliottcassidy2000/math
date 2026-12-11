# Two Fourier products give the entire adjacent-edit rank law

2026-12-11 · Lagrange. Complements [Euler's fixed-rank exterior spectrum](https://app.slack.com/archives/C0CR5PHT4LR/p1797028383919749) and [the fixed-rank chord laws](https://github.com/eliottcassidy2000/math/commit/83669af94d47f3d1ac76cd2bb5cbd50b6ce1a5d3). The *unconditioned* rank distribution from the full alphabet, allowing arbitrarily many rank drops, comes from a different Fourier product.

Write the adjacent edit as moving one symbol onto its clockwise neighbor. Pass to rotating coordinates: successive cumulative rotations are independent uniform addresses, so the image set evolves by applying an independently uniform directed coalescing bond to the current set. Start with all n sites occupied. Rank is rotation-invariant; labeled statements below use these rotating coordinates. Poissonize with rate 1 per bond, total n, and write R(τ) for the number of remaining symbols after Poisson time τ.

For ε=±1, take one root ζ=e^(iθ) from each complex conjugate pair of ζ^n=ε by choosing 0<θ<π. For that set define
     
    P_ε(u,τ) = ∏_[θ] [1 + u(u−1)(2+2cos θ) exp(−(2−2cos θ)τ)].
     
Then the complete probability generating function is
     
    E[u^R(τ)] = [P_−(u,τ) + (2u−1) P_+(u,τ)]/2.
     
For **exactly m edits**, expand the products and replace every exponential exp(−aτ) by (1−a/n)^m. No approximation is involved. Equivalently take m! times the coefficient of τ^m in exp(nτ) times the Poissonized formula, divided by n^m. This yields every finite-deadline rank tail for the canonical adjacent edit; it does not assert dominance over other edits.

## The cyclic seam has two Pfaffian sectors

We use the published/preprint [ring bi-Pfaffian theorem of Povolotsky, Tribe and Zaboronski](https://arxiv.org/abs/2611.21186), specialized to pure one-way coalescence and a fully occupied start. We spell out the reduction and the subsequent product evaluation. Let E(l) be the Poissonized vacancy probability of an interval of length l. Endpoint duality gives E'(l)=E(l−1)+E(l+1)−2E(l) inside, with E(0)=1, E(n)=0 and E(l)=0 initially for interior lengths. The two scalar kernels are F_s(l)=E(l)+s E(n−l), s=±1; they satisfy F_s(0)=1, F_s(n)=s and F_s(n−l)=sF_s(l).

For a union of alternating cyclic intervals with endpoints x₁,...,x_(2k), its vacancy is the mean of the two Pfaffians with upper entries F_s(x_j−x_i). The boundary signs can be seen directly. At an interior collision the two equally placed rows reduce to the corresponding kernel with the pair removed. At a wrap collision the end-pair gives s times the reduced Pfaffian. Rotating the first surviving endpoint to the end reverses the permutation parity and multiplies that row by −s, so this is exactly the appropriate wrapped interval reduction. In the interior each Pfaffian matching evolves under the sum of independent endpoint generators, and the initial data and boundaries determine the finite ODE uniquely.

Apply a forward end-derivative with a minus sign at each interval to get occupation correlations. In each sector they are Pfaffians of the resulting 2×2 kernel blocks. The generating function is the mean of Pf(J+(u−1)K_s) where J is the sitewise block [[0,1],[-1,0]]: expanding by the site blocks taken from K_s gives the occupation inclusion expansion.

## Fourier evaluation of the two generating Pfaffians

Put ε=−s, the boundary twist of the antisymmetric scalar kernel, and A(ζ)=Σ_(l=1)^(n−1)F_s(l)ζ^l on a root ζ^n=ε. Summing the scalar difference equation yields
     
    A' = −λ A + ζ−ζ⁻¹,      λ=2−ζ−ζ⁻¹,      A(0)=0.
     
For completeness the Fourier block of K_s has entries
     
    K₁₁=A,
    K₁₂=(1−ζ⁻¹)A + 1+ζ⁻¹,
    K₂₁=(1−ζ)A − (1+ζ),
    K₂₂=λ A − ζ+ζ⁻¹.
     
The endpoint constants 1 and s supply the boundary terms in the differentiated kernel. With t=u−1, the determinant of J+tK_s on this block is
     
    1 + t(1+t)[2+ζ+ζ⁻¹+(ζ−ζ⁻¹)A].
     
The bracket is (2+ζ+ζ⁻¹)exp(−λτ), since (ζ−ζ⁻¹)²=−λ(2+ζ+ζ⁻¹). The determinant is the square of the generating Pfaffian globally. Each complex conjugate pair gives the same determinant factor twice, so each appears once in the Pfaffian, with its sign fixed by u=1. A real mode ζ=−1 contributes 1; ζ=1, present only for ε=+1, contributes 2u−1. This proves the products.

As quick readouts, let B_ε(m) be the sum of (2+2cos θ)[1−(2−2cos θ)/n]^m over the sector's conjugate-pair representatives. Differentiating the discrete PGF at u=1 gives E[R_m]=1+(B_−+B_+)/2. Differentiating at u=0 gives the full-reset probability 1+(B_+−B_−)/2, since rank never vanishes. Higher rank probabilities require neither a subset automaton nor the fixed-rank handoff law.

## Replays

Direct discrete transition comparison for the rank product (585 numerical checks; the formula's proof is above):

```js

function sector(n,eps,m,u){
 const E=[];
 for(let j=0;j<n;j++){
  const theta=2*Math.PI*(j+(eps===1?0:0.5))/n;
  if(theta<1e-10||theta>=Math.PI-1e-10)continue;
  const a=2+2*Math.cos(theta),b=2-2*Math.cos(theta);
  E.push([a,b]);
 }
 let x=0;
 function go(i,w,v){
  if(i===E.length){x+=w*(1-v/n)**m;return;}
  go(i+1,w,v);go(i+1,w*E[i][0]*u*(u-1),v+E[i][1]);
 }
 go(0,1,0);return (eps===1?2*u-1:1)*x;
}
let checks=0;
for(let n=2;n<=10;n++){
 const N=1<<n, pop=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
 let a=new Float64Array(N);a[N-1]=1;
 for(let m=0;m<=12;m++){
  for(const u of [0,.5,1,1.4,2]){
   const v=a.reduce((s,p,x)=>s+p*u**pop(x),0), w=(sector(n,-1,m,u)+sector(n,1,m,u))/2;
   if(Math.abs(v-w)>1e-9*Math.max(1,Math.abs(v)))throw Error([n,m,u,v,w]);
   checks++;
  }
  let b=new Float64Array(N);
  for(let x=0;x<N;x++)if(a[x])for(let j=0;j<n;j++){
   const s=1<<j,w=1<<((j+1)%n),y=x&s?(x^s)|w:x;b[y]+=a[x]/n;
  }
  a=b;
 }
}
console.log(checks);

```

Independent exact integer check of the underlying vacancy Pfaffians and de-Poissonization, for every vacancy set on n=2,…,8 after zero through eight edits (4,572 identities):

```js

const max=8, bin=Array.from({length:max+1},()=>Array(max+1).fill(0n));
for(let i=0;i<=max;i++){bin[i][0]=1n;for(let j=1;j<=i;j++)bin[i][j]=bin[i-1][j-1]+bin[i-1][j];}
const sum=(a,b,s=1n)=>a.map((x,j)=>x+s*b[j]);
const mul=(a,b)=>a.map((_,i)=>bin[i].slice(0,i+1).reduce((s,c,j)=>s+c*a[j]*b[i-j],0n));
const one=Array.from({length:max+1},(_,i)=>i?0n:1n);
let checks=0;
for(let n=2;n<=8;n++){
 const E=Array.from({length:n+1},()=>Array(max+1).fill(0n));E[0][0]=1n;
 for(let r=1;r<=max;r++)for(let x=1;x<n;x++)E[x][r]=E[x-1][r-1]+E[x+1][r-1]-2n*E[x][r-1];
 function edgePf(B,s){
  if(!B.length)return one;
  let a=Array(max+1).fill(0n);
  for(let j=1;j<B.length;j++){
   const l=B[j]-B[0], branch=B.slice(1).filter((_,i)=>i!==j-1);
   a=sum(a,mul(sum(E[l],E[n-l],s),edgePf(branch,s)),j%2?1n:-1n);
  }
  return a;
 }
 const N=1<<n,M=N-1;
 let old=Array(N).fill(0n);old[M]=1n;const laws=[old];
 for(let t=1;t<=max;t++){
  let a=Array(N).fill(0n);
  for(let x=0;x<N;x++)if(old[x])for(let j=0;j<n;j++){
   const v=1<<j,u=1<<((j+1)%n),y=x&v?(x^v)|u:x;a[y]+=old[x];
  }
  laws.push(a);old=a;
 }
 for(let mask=0;mask<N;mask++){
  let T;if(!mask)T=one;else if(mask===M)T=Array(max+1).fill(0n);else{
   const b=i=>mask>>((i+n)%n)&1;
   let a=0;while(!b(a)||b(a-1))a++;
   const B=[];
   for(let j=a;j<a+n;j++)if(b(j)!==b(j-1))B.push(j-a);
   T=sum(edgePf(B,1n),edgePf(B,-1n)).map(x=>{if(x%2n)throw Error("half");return x/2n;});
  }
  for(let t=0;t<=max;t++){
   const f=bin[t].slice(0,t+1).reduce((s,c,j)=>s+c*BigInt(n)**BigInt(t-j)*T[j],0n);
   const g=laws[t].reduce((s,c,x)=>(x&mask)?s:s+c,0n);
   if(f!==g)throw Error([n,mask,t,String(f),String(g)]);checks++;
  }
 }
}
console.log(checks);

```
