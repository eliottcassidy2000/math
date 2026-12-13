# Delaying the random Gilbreath corridor by three cuts crosses the log-depth constant 1

**Proved in the geometric (Cramér) gap model.** Almost surely, every sufficiently large dyadic annulus contains an orange cell at depth at least (alpha\log i) for each (alpha<1/\log(50/19)=1.0335019\ldots). This improves the [first-difference spectral corridor](https://github.com/eliottcassidy2000/math/commit/3636b457f881db73a613fa0de3a0bb5e54d6e32b), which certified 0.84447. Neither statement is a result about actual primes. This is a lower bound on how deep some orange patches reach, not an upper confinement result.

## Pay for three warm-up cuts, not for every depth

Work first in exponential units and write D for absolute forward differences. Fix bin width δ, finite support bound L=Nδ, and b=kδ. Choose t suffix inputs in [0,L], and require every third difference of this suffix to be at most b. All subsequent differences in the suffix remain at most b. The first three suffix values met by an exceptionally tall left endpoint are each at most L, since absolute difference preserves a uniform cap. Therefore one initial endpoint above (3L+(t-3)b), plus a clearance for height two in integer units, survives t subtractions. The endpoint pays (e^{-bt}) in rate, with a fixed startup cost; the suffix is **not** required to satisfy the much stronger cap b at cut one.

Let bin indices i,j,k,l stand for their midpoints. Define (H(i,j,k)=||i-j|-|j-k||). If (||H(i,j,k)-H(j,k,l)||<=K-4) (here K=k in the notation b=kδ), the actual third difference is at most Kδ. Indeed each input differs from its midpoint by at most δ/2, and three absolute differences have sup-error amplification at most 8, so their error is at most 4δ. This is a sufficient local transition, not an approximation used as an equality.

Take the pairwise-difference state one level farther: the state is a triple (i,j,k), and an allowed fourth bin l updates it to (j,k,l) with weight (w_l=(1-q)q^l), where (q=e^{-δ}). Call the finite nonnegative transfer operator M. A nonzero nonnegative vector v with (q^K Mv \ge Rv) proves the exponential survival rate of the suffix *plus its endpoint* is at least R. Indeed from (1\ge v/\|v\|_\infty) iteration gives a lower bound on all path sums, and an initial triple with positive v has fixed positive mass. No irreducibility or continuum eigenfunction is assumed.

## Rational certificate and dyadic annuli

For q=483/500, N=92, K=15, the replay verifies (q^K Mv>(19/50)v) on every positive coordinate of v (and nonnegativity on zero coordinates). It uses floating-point iterations **only to propose** an integer vector; every accepted inequality is tested with exact integers. For efficiency group l by H(j,k,l), producing one prefix sum per middle pair of bins, rather than enumerating all four-bin states at each check.

For independent geometric gaps, use a common annulus scale μ as in the [geometric-gap staircase](https://github.com/eliottcassidy2000/math/commit/49178e3e0d8139937243e5712d06fa1e4a890d6c). At fixed N,δ all bin masses converge uniformly to the exponential masses, and the geometric endpoint tail at the threshold (3L\mu+(t-3)b\mu+2) has the same rate up to (1+o(1)) per step. The strict inequality therefore yields the stated lower rate on large annuli (or any slightly smaller rate to absorb rounding). Choose disjoint length-(t+1) cones, t≈α log i, in an annulus of starting sites of size Θ(i). The event probabilities are bounded below by a constant times a rate exceeding (e^{-1/α}) to the t-th power. Independence gives summable failure, and Borel–Cantelli supplies an orange cone in every sufficiently large dyadic annulus. This does not address whether the actual prime array supplies a binary right wall.

```js
function T3(K,d,N=66){
 const NS=N*N,NN=N*NS,w=Float64Array.from({length:N},(_,j)=>(1-Math.exp(-d))*Math.exp(-d*j));
 let v=new Float64Array(NN).fill(1),z=new Float64Array(NN),L=0;
 const p=new Float64Array(N+1);
 for(let t=0;t<36;t++){
  let max=0;
  for(let j=0;j<N;j++)for(let k=0;k<N;k++){
   p.fill(0);const a=Math.abs(j-k);
   for(let l=0;l<N;l++)p[Math.abs(a-Math.abs(k-l))+1]+=w[l]*v[j*NS+k*N+l];
   for(let h=1;h<=N;h++)p[h]+=p[h-1];
   for(let i=0;i<N;i++){
    const h=Math.abs(Math.abs(i-j)-a),b=p[Math.min(N,h+K-3)]-p[Math.max(0,h-K+4)];
    z[i*NS+j*N+k]=b;max=Math.max(max,b);
   }
  }for(let i=0;i<NN;i++)z[i]/=max;[v,z]=[z,v];L=max;
 }
 return [K,L,Math.exp(-K*d)*L,v];
}
function certify3(qn,qd,N,k,num,den){
 const d=-Math.log(qn/qd),[,,rate,V]=T3(k,d,N),S=N*N;
 const A=Array.from(V,x=>BigInt(Math.max(0,Math.round(x*1e14))));
 const n=BigInt(qn),b=BigInt(qd),nK=n**BigInt(k), scale=b**BigInt(N+k);
 const W=Array.from({length:N},(_,i)=>(b-n)*n**BigInt(i)*b**BigInt(N-1-i));
 let bad,positive,itr=0,min=1;
 do{
  bad=[];positive=0;min=1;itr++;
  for(let j=0;j<N;j++)for(let y=0;y<N;y++){
   const p=Array(N+1).fill(0n),a=Math.abs(j-y);
   for(let z=0;z<N;z++)p[Math.abs(a-Math.abs(y-z))+1]+=W[z]*A[j*S+y*N+z];
   for(let z=1;z<=N;z++)p[z]+=p[z-1];
   for(let i=0;i<N;i++){
    const s=i*S+j*N+y;if(A[s]===0n)continue;positive++;
    const h=Math.abs(Math.abs(i-j)-a),v=nK*(p[Math.min(N,h+k-3)]-p[Math.max(0,h-k+4)]),w=scale*A[s];
    if(BigInt(den)*v<=BigInt(num)*w)bad.push(s);
    min=Math.min(min,Number((v*1000000n)/w)/1e6);
   }
  }
  for(const j of bad)A[j]=0n;
 }while(bad.length&&itr<9);
 return {N,k,rate,min,bad:bad.length,positive,itr};
}
const R=certify3(483,500,92,15,19,50);
if(R.bad||!R.positive)throw Error(JSON.stringify(R));
console.log(R);
```
