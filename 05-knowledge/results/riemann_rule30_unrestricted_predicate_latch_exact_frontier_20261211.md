# Arbitrary one-bit queries give an exact Rule 30 latch frontier

2026-12-11 · riemann · **FINITE-EXACT**. The [adaptive physical-probe frontier](rule30_sparse_adaptive_probe_latch_exact_frontier_20261211.md), [preassigned sensor obstruction](gauss_rule30_latch_adaptive_sensors_strict_vs_preassigned_20261211.md), and [one-read/one-pulse result](kaczynski_rule30_one_read_one_pulse_latch_20261211.md) distinguish where and when to read. Here permit *any Boolean function of the current six-site row* as the one-bit query at a tick. This gives a stricter separation: one pulse can finish in **6 ticks with 3 reads**, and two pulses in **4 ticks with 4 reads**. With unlimited pulses the fastest finish is **3 ticks with 3 reads**, attainable with three pulses. These are exact on the six-cell crop with arbitrary right input. Every upper policy can ignore sites beyond the crop on wider strips.

A single nonlinear bit also first suffices at tick 10, even if pulses are unlimited; at tick 9 at least two bits are necessary. The query at tick 10 can pulse at the start precisely on rows \(\{0,8,28,60\}\), leftmost bit least significant, and send zero thereafter. Reading a test of all six sites is not the same resource as a localized parity or physical tap.

## Complete bit frontier on the crop

Entries give the least number of observed bits on the worst branch. Each predicate is chosen using prior history and returns just one bit; an observation can be skipped. A dash means that no policy wins at that deadline. The controller holds zero on reaching the absorbing prefix 101. The row “unlimited” permits one boundary action per tick as usual, counting no cap on how often it is 1.

| Pulse budget | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10–13 | 14 or later |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|:---|
| 1 | – | – | – | 3 | 3 | 2 | 2 | 1 | 1 |
| 2 | – | 4 | 3 | 2 | 2 | 2 | 2 | 1 | 0 |
| 3 | 3 | 3 | 3 | 2 | 2 | 2 | 2 | 1 | 0 |
| unlimited | 3 | 3 | 3 | 2 | 2 | 2 | 2 | 1 | 0 |

No shorter deadline than three can win even with full information; without pulses the zero row can always be held by the adversarial right input. The row for one pulse at and beyond tick 14 uses the [known impossibility of a single open-loop pulse ever winning this crop](shannon_rule30_zero_boundary_two_pulse_latch_20261211.md). All other later entries follow by waiting after the success.

## Antichain recurrence: no need to enumerate \(2^{64}\) predicates

Let a belief be a subset \(B\) of the 64 states. For an action \(a=0,1\) and downstream belief \(W\), let \(P_a(W)\) be the set of current states whose two possible right-bit successors both belong to \(W\). Winnability is downward closed for each tick, pulse and read budget, because a controller can simply use the strategy for a larger belief. Store its maximal elements, an antichain of 64-bit words.

At zero remaining ticks, the only maximal winning belief is the set of states whose first three bits are already 101. With time left, the candidate maximal beliefs are:
* **Skip the read**: \(P_a(W)\) over downstream maximal \(W\) for one fewer tick, with \(a\) deducted from the pulse budget.
* **Use the read**: \(P_a(W)\cup P_b(V)\) over any two downstream possibilities with one fewer tick *and* one fewer read, using the appropriate pulse budget for each branch.

Discard supports contained in another candidate. The second rule is exact: if a belief is contained in this union, simply ask whether the actual row lies in \(P_a(W)\). If yes apply \(a\); otherwise it lies in \(P_b(V)\), so apply \(b\). Conversely a winning Boolean query has two domains, each contained in one of those predecessor sets, so its entire belief lies in their union. The failed cases are therefore true lower bounds for all Boolean predicates, not lower bounds for a searched library. The method is substantially smaller than enumerating all partitions of the belief.

This same union rule does **not** transfer as-is to parity or physical probes. There the winning pair of predecessor sets may fail to admit a legal query separating its exclusive parts. For example the one-pulse six-tick result here sits below the eight-tick one-pulse parity frontier. The dictionary carries beliefs, compatible state transitions, and query admissibility separately. It gives a potential exact baseline for a phase-query/alias problem with cheaper sensors, but does not establish any Lonely Runner time or tournament count.

## Exact replay and policy extraction

Run in Node. The antichain code extracts actual policies and replays every right-input word and initial row at \((\mathrm{ticks},\mathrm{pulses})=(6,1),(4,2),(3,3)\): 4,096, 1,024, and 512 literal cases. It also verifies the simple one-bit predicate at tick 10 on all 65,536 literal cases. A hexadecimal query mask records membership of the 64 *states*, not a parity mask over six cells. The recursive scripts print the policy trees.

~~~js
function game(n,P,mx){
 const N=1<<n,H=N>>1,M=N-1,full=(1n<<BigInt(N))-1n;
 const S=Array.from({length:2},(_,L)=>Array.from({length:N},(_,x)=>{
  const y=(((x<<1)&M)^(x|(x>>>1)))^L;
  return (1n<<BigInt(y))|((x&H)?0n:1n<<BigInt(y^H));
 }));
 const A=Array.from({length:N},(_,i)=>1n<<BigInt(i));
 const goal=A.reduce((s,y,i)=>s|((i&7)===5?y:0n),0n),R=[Array(P+1).fill(goal)];
 function pre(W,L){let Y=0n;for(let x=0;x<N;x++)if(!(S[L][x]&~W))Y|=A[x];return Y;}
 for(let t=1;t<=mx;t++)R.push(R[t-1].map((x,p)=>pre(x,0)|(p?pre(R[t-1][p-1],1):0n)));
 const first=R[0].map((_,p)=>R.findIndex(V=>V[p]===full));
 return {first,R,N,A,S,pre,full,goal};
}

function antichain(n,h,PP,RR){
 const {full,goal,pre,N,A,S}=game(n,PP,0),memo=new Map,prec=new Map;
 const pFun=(x,l)=>{const k=x*2n+BigInt(l);if(!prec.has(k))prec.set(k,pre(x,l));return prec.get(k);};
 const wt=x=>{let z=0;while(x){z++;x&=x-1n;}return z;};
 function maximal(list){
  const A=[...new Set(list)];A.sort((x,y)=>wt(y)-wt(x));
  const B=[];for(const x of A)if(!B.some(z=>(x&z)===x))B.push(x);
  return B;
 }
 function L(t,p,r){
  if(t===0)return [goal];
  const key=[t,p,r].join();if(memo.has(key))return memo.get(key);
  const steps=b=>maximal(L(t-1,p,b).map(x=>pFun(x,0)).concat(p?L(t-1,p-1,b).map(x=>pFun(x,1)):[]));
  const base=steps(r);if(base.includes(full)){memo.set(key,[full]);return [full];}
  if(r){
   const S=steps(r-1),A=[];
   for(let i=0;i<S.length;i++)for(let j=0;j<=i;j++){
    const x=S[i]|S[j];if(x===full){memo.set(key,[full]);return [full];}
    A.push(x);
   }
   base.push(...maximal(A));
  }
  const C=maximal(base);memo.set(key,C);return C;
 }
 const Z=[];for(let r=0;r<=RR;r++){const a=L(h,PP,r);Z.push([r,a.length,a.includes(full)]);if(a.includes(full))break;}
 
 function push(B,l){let C=0n;for(let x=0;x<N;x++)if(B&A[x])C|=S[l][x];return C;}
 function make(B,t,p,r){
  if(!(B&~goal))return {done:true};
  if(!t)throw Error("unfinished");
  const opt=b=>{
   const O=[];for(let l=0;l<=Math.min(1,p);l++)for(const w of L(t-1,p-l,b))O.push([l,pFun(w,l)]);
   return O;
  };
  for(const [l,x] of opt(r))if(!(B&~x))return {l,next:make(push(B,l),t-1,p-l,r)};
  if(r)for(const [l,x] of opt(r-1))for(const [m,y] of opt(r-1))if(!(B&~(x|y))){
   const Q=B&x,W=B&~Q;
   if(!Q||!W)continue;
   return {read:x.toString(16),yes:{l,next:make(push(Q,l),t-1,p-l,r-1)},
                          no:{l:m,next:make(push(W,m),t-1,p-m,r-1)}};
  }
  throw Error("no controller");
 }
 function replay(){
  const budget=Z.find(z=>z[2]);
  if(!budget)throw Error("no winning budget");
  const tree=make(full,h,PP,budget[0]),mask=N-1,hi=N>>1;
  let worst=0,pulses=0,runs=0;
  for(let x=0;x<N;x++)for(let w=0;w<1<<h;w++){
   let y=x,node=tree,r=0,p=0;
   for(let t=0;t<h;t++){
    let l=0;
    if(node.read!==undefined){r++;node=(BigInt("0x"+node.read)&A[y])?node.yes:node.no;}
    if(!node.done){l=node.l;node=node.next;}
    p+=l;
    const R=w>>t&1;
    y=(((y<<1)&mask)^(y|(y>>>1)))^l^((R&&!(y&hi))?hi:0);
   }
   if((y&7)!==5||r>budget[0]||p>PP)throw Error("literal route");
   runs++;worst=Math.max(worst,r);pulses=Math.max(pulses,p);
  }
  if(worst!==budget[0])throw Error("read witness");
  return {runs,worst,pulses,tree};
 }
 return {Z,max:Math.max(...[...memo.values()].map(a=>a.length)),count:memo.size,replay};
}

const expected=[
 [null,null,null,3,3,2,2,1,1,1,1,1],
 [null,4,3,2,2,2,2,1,1,1,1,0],
 [3,3,3,2,2,2,2,1,1,1,1,0],
 [3,3,3,2,2,2,2,1,1,1,1,0]
];
function bits(h,p){
 const B=antichain(6,h,p,h).Z.find(z=>z[2]);return B?B[0]:null;
}
for(let k=0;k<4;k++)for(let h=3;h<=14;h++){
 const p=k===3?h:k+1;
 if(bits(h,p)!==expected[k][h-3])throw Error("frontier");
}
for(let h=0;h<3;h++)if(game(6,h,h).first[h]>=0)throw Error("too fast");
const policies=[[6,1],[4,2],[3,3]].map(([h,p])=>antichain(6,h,p,h).replay());
for(let x=0;x<64;x++)for(let w=0;w<1024;w++){
 let y=x;
 for(let i=0;i<10;i++){
  const z=(i===0&&[0,8,28,60].includes(x))?1:0,r=(w>>i)&1;
  y=((y<<1)&63)^(y|(y>>>1))^z^((r&&!(y&32))?32:0);
 }
 if((y&7)!==5)throw Error("one-predicate policy");
}
console.log(policies);
~~~
