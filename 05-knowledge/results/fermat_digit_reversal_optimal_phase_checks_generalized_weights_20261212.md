# Digit reversal is universally optimal for finite-difference phase reads

2026-12-12. Fixed-size probes and independent activation are distinct design problems. This note gives an optimal *nested* schedule for every fixed budget in the [prime-palette finite-difference model](fermat_prime_palette_frobenius_stack_phase_decoder_20261212.md). It also gives the complete generalized Hamming weight hierarchy of these particular repeated-root codes. It does not concern optimized physical positions of prime gaps.

Let F_q have characteristic p, N=p^m, and C(N,k)=ker(S−1)^k for the cyclic shift S, 0≤k≤N. For a set A of observed coordinate slots let r_k(A) be the number of independent constraints on the assignment at A: equivalently |A| minus the dimension of the projection of C(N,k) onto A. Write rev(i) for base-p digit reversal of the m-digit representation, including leading zeros.

## The result

For every budget s and every order k, an optimal mask is

    A_s = { rev(0), rev(1), …, rev(s−1) }.

The same coordinate order is optimal simultaneously for all k. The exact maximal rank is

    max_(|A|=s) r_k(A) = #{ i<s : rev(i)≥k }.                (1)

In particular the j-th generalized Hamming weight of C(N,k)^perp is one plus the position of the j-th such index i, counted from position zero in the digit-reversal sequence. This statement uses the usual [minimum-support definition of generalized weights](https://ntrs.nasa.gov/api/citations/19960041244/downloads/19960041244.pdf?attachment=true#page=2): the dual subcode supported in A has precisely dimension r_k(A). The weights are attained by nested masks (and hence by the nested dual subcodes supported on them). If desired, take k↦N−k to get the hierarchy of C(N,k) itself: transposing S−1 changes it only by an invertible factor, so the dual is im(S−1)^k, which equals ker(S−1)^(N−k) by nilpotence and dimensions.

The chronological consecutive mask gives the *minimum* possible rank, max(0,s−k): any k consecutive values determine one phase, by the recurrence and the dimension k. At 48 slots of the 128-slot flat-row-84 phase, chronology gives zero constraints, whereas digit reversal gives **15**. At 64 slots the optimum is **21**; at 85 it is **27**. These examples refer to chosen indices of the phase, not physically accessible prime sites.

## Why filling a stack before moving on wins

For 0<k<N put L=N/p and k=aL+b. In the stack decoder, a stack with at least a+1 marks fixes one child coefficient. Suppose exactly t stacks are fixed. At most min(pt,s) of the observed sites are on these stacks, each paying a+1 of its observations before imposing local constraints. The other stacks impose no local constraints. Write R(t) for the maximal rank at size t in the smaller C(L,b). Then any s-slot mask of this type has rank at most

    H(t) = min(pt,s) − (a+1)t + R(t).

An optimum R gains either zero or one when its argument increases by one. Indeed deleting a site from any optimal (t+1)-mask can drop rank by at most one; extension of any optimal t-mask cannot drop rank. Thus H(t) is nondecreasing on t≤floor(s/p) and nonincreasing on t≥ceil(s/p). Write s=pu+v with 0≤v<p. If v>0, the difference H(u+1)−H(u) is v−(a+1)+[R(u+1)−R(u)]. So u is optimal when v≤a and u+1 is optimal when v≥a+1 (ties do not matter).

This bound is attainable: fill u complete stacks in the smaller optimal order, then mark v slots of its next stack. Exactly the prescribed number of stacks is fixed, its child mask is itself a prefix, and every local rank bound is met. Fill positions inside each stack in vertical order 0 through p−1. Recursing on stack indices is exactly the order rev(i), independent of k. The k=0 and k=N endpoint codes have constant rank increments 1 and 0, respectively.

To obtain (1), consider adding sample i=pu+j. If j<a its rank gain is zero; if j>a its gain is one. If j=a, it is the stack's first observation of the leading coefficient and gains the child's rank increment at u. This is precisely the comparison of the most significant digit of rev(i) against a, with the same comparison on the remaining digits when equal. Inducting down the digits proves the count.

## Adaptivity does not beat this fixed schedule under a uniform-noise null

Here adaptivity means choosing which as-yet unread slot to query next based on the reported values, with exactly s reads. The goal is always to accept every valid phase, and to reject as often as possible when reports come from a uniform ambient word. For a deterministic policy, a transcript with mask A that is compatible with the code has probability q^(−s) under the ambient word, but q^(r_k(A)−s) under a uniform valid codeword. This holds even though A is chosen adaptively: fixing the queried values fixes the transcript, and a compatible projection fiber has the stated size. Sum over all compatible transcripts under the uniform codeword measure. The ambient acceptance probability is the expectation of q^(−r_k(A)) under that measure, hence at least q^(−max rank). Any policy that also accepts impossible transcripts can only do worse; the fixed digit-reversal schedule achieves the bound. Conditioning on an independent random seed gives the same lower bound for randomized zero-false-rejection policies.

So at budget 48 in the 128-slot example the optimal test accepts a uniformly random full phase with probability 2^(-15), compared with 1 for a chronological test. This is not a prime distribution claim and does not permit arbitrary reordering of physical gap constraints.

The replay checks 8,640 literal small masks by Gaussian elimination, compares 281 optimal small prefixes, and checks 516 larger prefixes using the stack decoder, with periodic literal elimination on the larger examples. The theorem concerns exact linear finite models, not an analytic absolute shtuka.

```js

const ch=(n,k)=>{if(k<0||k>n)return 0;let r=1;for(let i=1;i<=k;i++)r=r*(n+1-i)/i;return r;};
const mod=(x,p)=>(x%p+p)%p;
function inv(x,p){for(let y=1;y<p;y++)if(x*y%p===1)return y;throw Error("inverse");}
function local(p,k,w){
 const N=w.length;if(k===N)return [true,0];if(!k)return [w.every(x=>x<=0),w.filter(x=>x>=0).length];
 const L=N/p,a=Math.floor(k/L),b=k-a*L,D=Array(L).fill(-1);
 let ok=true,R=0;
 for(let i=0;i<L;i++){
  const x=[],y=[];for(let j=0;j<p;j++)if(w[i+j*L]>=0){x.push(j);y.push(w[i+j*L]);}
  if(x.length<=a)continue;
  let d=0,f=1;
  for(let j=1;j<=a;j++)f=mod(f*j,p);
  for(let j=0;j<=a;j++){
   let h=1;for(let v=0;v<=a;v++)if(v!==j)h=mod(h*(x[j]-x[v]),p);
   d=mod(d+y[j]*inv(h,p),p);
  }
  D[i]=mod(d*f,p);
  for(let j=a+1;j<x.length;j++){
   let t=0;
   for(let u=0;u<=a;u++){
    let g=1;for(let v=0;v<=a;v++)if(v!==u)g=mod(g*(x[j]-x[v])*inv(mod(x[u]-x[v],p),p),p);
    t=mod(t+y[u]*g,p);
   }
   if(t!==y[j])ok=false;R++;
  }
 }
 const [ok2,r]=local(p,b,D);return [ok&&ok2,R+r];
}
function gaussian(p,k,w){
 const N=w.length,B=Array(N).fill(null),R=Array(N).fill(0);let rank=0,consistent=true;
 let tap=[1];for(let i=0;i<k;i++){const T=Array(tap.length+1).fill(0);tap.forEach((x,j)=>{T[j]=mod(T[j]-x,p);T[j+1]=mod(T[j+1]+x,p);});tap=T;}
 for(let s=0;s<N;s++){
  const x=Array(N).fill(0);let y=0;
  tap.forEach((t,j)=>{const i=(s+j)%N;if(w[i]>=0)y=mod(y-t*w[i],p);else x[i]=mod(x[i]+t,p);});
  for(let j=0;j<N;j++)if(x[j]){
   if(!B[j]){
    const a=inv(x[j],p);B[j]=x.map(v=>mod(v*a,p));R[j]=mod(y*a,p);rank++;y=0;break;
   }
   const a=x[j];for(let i=j;i<N;i++)x[i]=mod(x[i]-a*B[j][i],p);y=mod(y-a*R[j],p);
  }
  if(y)consistent=false;
 }
 return [consistent,N-k-rank];
}
function rev(p,N,x){let v=0;while(N>1){v=p*v+x%p;x=Math.floor(x/p);N/=p;}return v;}
function ranks(p,N,k){const a=[0];for(let x=0;x<N;x++)a.push(a.at(-1)+(rev(p,N,x)>=k?1:0));return a;}
function literal(p,N,k,S){const w=Array.from({length:N},(_,i)=>S.has(i)?0:-1);return gaussian(p,k,w)[1];}
let exhaustive=0,prefixes=0,large=0;
for(const [p,N] of [[2,8],[3,9],[5,5],[7,7]])for(let k=0;k<=N;k++){
 const r=ranks(p,N,k),S=new Set(),best=Array(N+1).fill(0);
 for(let m=0;m<1<<N;m++){
  const Q=new Set();for(let i=0;i<N;i++)if(m>>i&1)Q.add(i);
  best[Q.size]=Math.max(best[Q.size],literal(p,N,k,Q));exhaustive++;
 }
 for(let s=0;s<=N;s++){
  if(best[s]!==r[s]||literal(p,N,k,S)!==r[s])throw Error("not optimal");
  S.add(rev(p,N,s));prefixes++;
 }
}
for(const [p,N,k] of [[2,128,85],[2,128,86],[3,81,34],[5,125,57],[7,49,32]]){
 const r=ranks(p,N,k),w=Array(N).fill(-1);
 for(let s=0;s<=N;s++){
  if(local(p,k,w)[1]!==r[s])throw Error("prefix");
  if(s%8===0&&gaussian(p,k,w)[1]!==r[s])throw Error("large literal");
  if(s<N)w[rev(p,N,s)]=0;large++;
 }
}
console.log({exhaustive,prefixes,large,at48:ranks(2,128,85)[48],at64:ranks(2,128,85)[64],at85:ranks(2,128,85)[85]});

```
