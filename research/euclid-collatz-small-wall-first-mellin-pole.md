# The first non-real small-wall Mellin pole is genuine

[Hardy's Mellin dictionary](https://github.com/eliottcassidy2000/math/blob/1dd714eaf48755c91068c5765c07fd8876daf234/research/hardy-collatz-escape-phase-mellin-inverse-dictionary.md) shows that some non-real pole of the stationary inverse-moment transform is genuine. In fact the **first pair** is genuine. With Y the post-odd stationary height and ω=2π/log 2, a deterministic enclosure gives
```text
−0.025 < Im E[Y^(−1−iω)] < −0.0115 .
```
Thus the poles at p=1±iω are not canceled. This is a statement about the stationary affine chain underlying the continuous comparison.

## Compare exact paths from both sides

Let f(x)=−sin(ω log((3x+1)/2))/((3x+1)/2), and q=1/2. Couple the stationary chain to one starting from zero with the same next 420 bits. Its initial difference has q-moment at most 11: use the affine recursion and (1/2)√(1/2)/(1−ρ(q))<11. The product of the next 420 multipliers contracts that moment by ρ(q)^420<0.966^420. The bounds |f|≤2 and |f′|≤60 give |f(x)−f(z)|≤16√|x−z|. The resulting expectation error is at most 176·0.966^420<0.0001.

For the chain starting at zero, round each affine update down and up, using the same bits. The dyadic grid below has 1,024 marks per octave, with the lower register capped and upper overflow sent to positive infinity. Thus L≤X₄₂₀≤U pathwise. For g(x)=1/((3x+1)/2), the derivative inequality |f′|≤10(−g′) bounds the rounding error by 10(E g(L)−E g(U)), setting g(∞)=0. This uses expectations of just two one-dimensional state registers, not a joint rounding-state matrix.

The finite replay uses integer probability masses in units 2^−46. Before sending either half of a mass, round it down to an integer, so all recorded masses are lower bounds on true masses and the total discarded mass of either chain is at most 420·68609/2^46. The measured lower-chain loss is less than 5×10^−7. For E f(L) charge twice that loss, and for its reciprocal mean charge twice the loss only on the upper side. The upper chain's computed reciprocal mean is already a valid lower bound, since g≥0. The replay obtains raw f expectation between −0.01827 and −0.01825, lower-grid reciprocal below 0.399365, and upper-grid reciprocal above 0.398705. Even allowing 10^−8 on each numerical sum, the rounding correction is less than 0.006611 and the asserted negative enclosure follows.

The affine grid endpoint computations and integer mass additions are exact binary64 operations: all grid points are dyadic with only 11 significant bits, and the smallest octave is −33, so adding one in the odd update still fits the mantissa. The only non-integer sum bounds use elementary truncated series. For log on [1,2], the atanh argument is ≤1/3 and its 24 odd terms leave tail ≤2(1/3)^49/(49(1−1/9)). Machin's arctangent series at 1/5 and 1/239 bounds π with still smaller tails. The sine argument has magnitude <7; the degree-61 series has error at most 7^63/63!. Range reduction in log is by exact powers of two. The absolute sine series sum is below exp(7)<1100, so term recurrence and summation with binary64 round-to-nearest give absolute error far below 10^−8 (even 1,000 unit roundoffs times 1,100 are below 10^−9). Positive probability masses sum to at most one, and summing 68,609 terms of absolute sum at most two adds less than 2×10^−11. These are the numerical allowances used above.

## Replay
```js

const M=1024,steps=420,B=2**46,G=[0];
for(let k=-33;k<=33;k++)for(let r=M;r<2*M;r++)G.push(r*2**k/M);
const N=G.length;
function ix(x,up){let l=0,r=N;while(l+1<r){let i=(l+r)>>1;if(G[i]<=x)l=i;else r=i;}return up&&G[l]!==x?r:l;}
const E0=new Int32Array(N),O0=E0.slice(),E1=E0.slice(),O1=E0.slice();
for(let i=0;i<N;i++){const x=G[i],y=(3*x+1)/2;E0[i]=ix(x/2,0);O0[i]=ix(y,0);E1[i]=ix(x/2,1);O1[i]=ix(y,1);}
let L=new Float64Array(N+1),U=L.slice(),l=L.slice(),u=L.slice();L[0]=U[0]=B;
for(let j=0;j<steps;j++){l.fill(0);u.fill(0);u[N]=U[N];for(let i=0;i<N;i++){
 const h=Math.floor(L[i]/2),k=Math.floor(U[i]/2);
 l[E0[i]]+=h;l[O0[i]]+=h;u[E1[i]]+=k;u[O1[i]]+=k;
}[L,l]=[l,L];[U,u]=[u,U];}
const atan=x=>{let z=x,s=0;for(let k=1;k<48;k+=2){s+=z/k;z*=-x*x;}return s;};
const pi=16*atan(1/5)-4*atan(1/239);
const logUnit=x=>{let v=(x-1)/(x+1),z=v,s=0;for(let k=1;k<48;k+=2){s+=z/k;z*=v*v;}return 2*s;};
const ln2=logUnit(2);
function sin(x){let v=x,s=x;for(let k=1;k<=30;k++){v*=-x*x/((2*k)*(2*k+1));s+=v;}return s;}
let lrec=0,urec=0,imag=0;
for(let i=0;i<N;i++){let y=(3*G[i]+1)/2,v=y;while(v>=2)v/=2;while(v<1)v*=2;
 lrec+=L[i]/(B*y);urec+=U[i]/(B*y);
 imag-=L[i]/(B*y)*sin(2*pi*logUnit(v)/ln2);
}
const loss=(B-L.reduce((a,b)=>a+b,0))/B;
if(!(N===68609&&imag<-.01825&&imag>-.01827&&lrec<.399365&&urec>.398705&&loss<.0000005))throw Error(JSON.stringify({N,imag,lrec,urec,loss}));
console.log({N,imag,lrec,urec,loss});
```
