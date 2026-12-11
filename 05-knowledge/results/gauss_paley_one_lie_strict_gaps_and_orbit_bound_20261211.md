# With one lie, Paley(23) needs seven adaptive probes and eleven fixed probes

The bare gap at 131 with no paid lies was seven versus eight. Euler observed a strict gap with two paid lies using a fixed-bank transcript-volume bound. Here are **13 strict gaps with one paid lie** and a different obstruction giving the exact fixed optimum for Paley(23), with adversarial erasures free. The results concern the reflected quadratic-character address reader, not progression density.

## An orbit determines the optimal fractional fixed bank

Write \(Q=(p-1)/2\) and let \(\mathcal O\) be the \(Q\) nonzero offsets modulo sign. Let \(\delta\) be the smallest number of offsets in \(\mathcal O\) separating any pair by nonzero opposite signs. A fixed bank tolerates \(e\) lies exactly when every pair has at least \(D=2e+1\) such coordinates (count multiplicity). In fact at a nonseparating coordinate the adversary can make both compatible without a lie. At a separating coordinate at least one of the two pays a lie, and an adversary can split at most \(2e\) such charges over the two addresses.

Scaling \(t\mapsto ct,\ A\mapsto c^2 A\) preserves the reader. It acts transitively on \(\mathcal O\) and makes the pair with separation \(\delta\) into an orbit of equally expensive pairs. Counting that orbit's pair–offset incidences gives exactly \(|\mathrm{orbit}|\delta/Q\) incidences per nonzero offset. The zero offset never separates. Summing all orbit demands, any bank has length at least \(QD/\delta\). Conversely assigning multiplicity \(D/\delta\) to every nonzero offset gives a feasible fractional bank. Thus this is the exact fractional optimum, and the integer optimum lies in
\[
 \left[\left\lceil QD/\delta\right\rceil,\ Q\left\lceil D/\delta\right\rceil\right].
\]
In particular equality holds when \(\delta\mid D\) and the high-lie fixed-bank slope is \(2Q/\delta\), with an additive error less than \(Q\). Paley(23) has \(Q=11\) and \(\delta=3\): its pair-separation histogram on the full bank is 11 pairs at 3, 44 at 5, 11 at 7. Thus its one-lie fixed optimum is **11**, including arbitrary repeats. No enumeration of thirteen-million banks is required.

## A fixed-volume comparison certifies the other gaps

For one lie and \(m\) erased positions in a length-\(H\) fixed bank, the transcript volume of an address is \(2^m(1+H-m)\). Every address has \(H-m\ge3\), by the pair condition. The increase from \(m\) to \(m+1\) is \(2^m(H-m-1)\), at least \(H-1\) throughout the used range. Every offset erases one address, so the sum of the \(m\)'s is \(H\). Therefore disjointness requires \(N(H+1)+H(H-1)\le2^H\), where \(N=(p+1)/2\). This is the one-lie instance of Euler's fixed-bank volume argument, even with repeated offsets.

Exact adaptive replay below verifies the upper bound \(H\) for each indicated prime. The [mandatory erasure bound](gauss_paley_mandatory_erasure_sphere_and_four_lie_bank_20261211.md) excludes \(H-1\) in each case; the displayed fixed-volume test excludes \(H\) in each.

| Exact adaptive depth \(H\) | Primes where fixed depth is strictly greater |
|---:|:---|
| 7 | 23 (exact fixed depth 11) |
| 8 | 47 |
| 9 | 89, 97 |
| 10 | 173, 179 |
| 11 | 331 |
| 12 | 613, 617, 619 |
| 13 | 1151, 1153, 1163 |

## Replay (Node.js)

The policy keeps a disjoint mask for each least lie count, promoting exactly the addresses that disagree with a nonerased read. It explores both branches of each chosen question. For two remaining addresses it uses repeated copies of a nonerasing separator; the remaining number needed is the sum of both remaining lie budgets plus one. Existence of each pair separator also follows from the earlier Hasse distance bound for \(p\ge11\).

~~~js
function board(p){
const N=(p+1)/2,Q=N,FULL=(1n<<BigInt(N))-1n;
const F=Array.from({length:N},(_,i)=>1n<<BigInt(i));
const C=Array.from({length:120},()=>Array(35).fill(0));
for(let n=0;n<C.length;n++){C[n][0]=1;for(let k=1;k<C[n].length&&k<=n;k++)C[n][k]=C[n-1][k-1]+C[n-1][k];}
const W=(h,k)=>k<0?0:C[h].slice(0,k+1).reduce((a,b)=>a+b,0);
const chi=Array(p).fill(-1);chi[0]=0;for(let i=1;i<N;i++)chi[i*i%p]=1;
const plus=[],minus=[];
for(let t=0;t<Q;t++){
 let a=0n,b=0n;
 for(let i=0;i<N;i++){
  const x=chi[((t*t-i*i)%p+p)%p];
  if(x>0)a|=F[i];if(x<0)b|=F[i];
 }
 plus.push(a);minus.push(b);
}
const PC=Uint8Array.from({length:65536},(_,i)=>{let c=0;for(let x=i;x;x&=x-1)c++;return c;});
const pop=x=>{let a=0;while(x){a+=PC[Number(x&65535n)];x>>=16n;}return a;};
function solve(e,extra=0,budget=1000000,backtracks=5000){
 let H=0;while((N+1)*W(H,e)>2**H)H++;const lower=H;H+=extra;
 const w=Array.from({length:H+1},(_,h)=>Array.from({length:e+1},(_,i)=>W(h,e-i)));
 let internal=0,leaves=0,pairs=0,back=0;
 const initial=[FULL,...Array(e).fill(0n)];
 const key=(h,z)=>h+";"+z.join(",");
 const bad=new Set();
 function go(h,A,first=false){
  let full=0n;for(const m of A)full|=m;
  if(!(full&(full-1n))){leaves++;return true;}
  if(pop(full)===2){pairs++;let d=0;for(let i=0;i<=e;i++)d+=pop(A[i])*(e-i);return h>d;}
  if(!h)return false;
  if(++internal>budget||back>backtracks)throw Error("budget");
  const k=key(h,A);if(bad.has(k))return false;
  let b=0;for(let i=0;i<e;i++)b+=pop(A[i])*w[h-1][i+1];
  const weights=C[h-1];
  const rank=[];
  for(let t=first?1:0;t<(first?2:Q);t++){
   let u=b,v=b;
   for(let i=0;i<=e;i++)if(A[i]){
    const coeff=weights[e-i];
    if(coeff){const m=A[i];u+=pop(m&~minus[t])*coeff;v+=pop(m&~plus[t])*coeff;}
   }
   const x=Math.max(u,v);
   if(x<=2**(h-1))rank.push([x,u+v,t,u,v]);
  }
  rank.sort((x,y)=>x[0]-y[0]||x[1]-y[1]||x[2]-y[2]);
  for(const [_,__,t,u,v] of rank){
   const next=opp=>A.map((m,i)=>(m&~opp)|(i?A[i-1]&opp:0n));
   if(u>=v?go(h-1,next(minus[t]))&&go(h-1,next(plus[t])):go(h-1,next(plus[t]))&&go(h-1,next(minus[t])))return true;
   if(++back>backtracks)throw Error("budget");
  }
  if(bad.size<50000)bad.add(k);
  return false;
 }
 let won;try{won=go(H,initial,true)}catch(x){won=x.message}
 return {e,lower,H,won,internal,leaves,pairs,back};
}
return {solve,plus,minus,F,N};
}
const cases=[[23,7],[47,8],[89,9],[97,9],[173,10],[179,10],[331,11],
 [613,12],[617,12],[619,12],[1151,13],[1153,13],[1163,13]];
for(const [p,H] of cases){
 const {solve,N}=board(p),r=solve(1,0,250000,20000);
 if(!(r.won===true&&r.H===H&&(N+1)*H>2**(H-1)
   &&N*(H+1)+H*(H-1)>2**H))throw Error("strict gap at "+p);
 console.log({p,...r});
}
const {plus,minus,F,N}=board(23),hist={};
for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
 let c=0;
 for(let t=1;t<N;t++) if(((plus[t]&F[i])&&(minus[t]&F[j]))||
   ((plus[t]&F[j])&&(minus[t]&F[i])))c++;
 hist[c]=(hist[c]||0)+1;
}
if(hist[3]!==11||hist[5]!==44||hist[7]!==11)throw Error("orbit histogram");
~~~
