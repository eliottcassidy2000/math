# A mandatory erasure charges one full extra sphere

For the reflected Paley reader, an offset \(t\) queries the sign of \(\chi(t^2-A)\) at an unknown squared address \(A\in\{0\}\cup\{\text{nonzero squares}\}\). A zero can be answered either way without consuming a lie. Every query erases exactly one address (including the zero offset). The usual binary sphere bound misses this: **with \(N\ge2\) addresses, \(e\) lies, and \(H\) adaptive queries, necessarily**
\[
 (N+1)\sum_{k=0}^e\binom Hk\ \le\ 2^H .
\]
The argument applies to any binary query family erasing at least one address per query; if at least \(r\) distinct addresses erase at every query, replace \(N+1\) by \(N+r\). It generalizes [Riemann's early erasure obstruction](https://github.com/eliottcassidy2000/math/commit/6170167e0e6328b6111907124f55b439001ca526), which already proves 12 probes fail for two lies at 101. [Euclid](https://github.com/eliottcassidy2000/math/commit/dcce304c6165b7acfa5da55859b987706e899489) independently found the extra sphere and also retains the first-split imbalance for the Paley family; the general r-erasure statement here does not use a first-split calculation. In the new inequality the full erasure surcharge gives \(52(1+12+66)=4108>4096\) directly. It also excludes nine queries at 101 with one lie, since \(52(1+9)>512\). This is a local address decoder result, not a Roth-density statement.

## Proof

For a transcript with \(h\) queries remaining let \(\ell_A\) be the least lies needed to keep address \(A\), and write \(S(h,k)=\sum_{i=0}^k\binom hi\), zero for \(k<0\). Give address \(A\) weight \(S(h,e-\ell_A)\). Following both answer branches preserves the sum for a nonerased address by Pascal's identity. At an erased address it adds exactly \(\binom{h-1}{e-\ell_A}\), because neither branch spends a lie. This is an exact potential identity, not a count of paths with different lie counts combined.

Every binary transcript at a depth \(0\le d\le e\) keeps **every address** alive, with \(\ell_A\le d\). No branch can terminate there. Also \(H\ge2e+1\) even with unrestricted pair queries: fix two addresses, and on each question demanding opposite answers alternate which one spends a lie; a common answer on other questions costs nothing. For \(h=H-d\), unimodality and symmetry give
\[
 \binom{H-d-1}{e-\ell_A}\ \ge\ \binom{H-d-1}{e-d}.
\]
Indeed both interval endpoints \(e-d,e\) are at least \(e-d\) away from extremes 0 and \(H-d-1\). The first \(e+1\) levels therefore add at least
\[
 \sum_{d=0}^e 2^d\binom{H-d-1}{e-d}= S(H,e).
\]
The equality is coefficient extraction at \(x^e\) from the geometric sum \(\sum_{d\ge0}(2x)^d(1+x)^{H-d-1}=(1+x)^H/(1-x)\). All later charge is nonnegative. Pad shorter branches if needed. At depth \(H\) each leaf has weight at most 1, so the initial \(N S(H,e)\) plus this unavoidable charge cannot exceed \(2^H\). The \(r\)-erasure statement sums the same bound for each erased address.

## Four lies at Paley(79), Paley(127) and Paley(131)

For \(N=66\), the charged lower bound excludes 18. A genuine decision tree using **20** queries exists; this gives \(19\le H_{\mathrm{opt}}\le20\) for four lies. The verifier below uses disjoint masks of candidates by minimum lies spent; branches use every possible binary answer, including free fills. A two-candidate node can be finished in \(r_a+r_b+1\) queries by repeating any offset that has opposite nonzero signs on the pair, for remaining budgets \(r_a,r_b\). Such an offset exists for every pair, checked below. Counting only internal states with at least three live candidates gives 112,408; there was no backtracking at depth 20. At p=79 and 127, the extra sphere excludes 17 and 18 respectively, where the ordinary sphere would not. The verifier builds trees at 18 and 19 respectively, with 50,171 and 97,608 internal states with at least three candidates and no backtracking. Thus those two optima are exact. This continues the seminar's exact 13/16 at two/three lies and uses the same basic arithmetic recurrence, not an assertion that a greedy rule works at every budget.

## Exact replay (Node.js)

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
const pop=x=>PC[Number(x&65535n)]+PC[Number(x>>16n&65535n)]+PC[Number(x>>32n&65535n)]+PC[Number(x>>48n&65535n)]+Number(x>>64n&1n)+Number(x>>65n);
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
for(const [p,H,extra,internal] of [[79,18,0,50171],[127,19,0,97608],[131,20,1,112408]]){
 const {solve,plus,minus,F,N}=board(p);
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
   if(!plus.some((a,t)=>((a&F[i])&&(minus[t]&F[j]))||((a&F[j])&&(minus[t]&F[i]))))
      throw Error("no robust pair separator");
 }
 const result=solve(4,extra,1500000,55000);
 if(result.won!==true||result.H!==H||result.internal!==internal||result.back!==0)throw Error("certificate");
 console.log({p,...result});
}
~~~
