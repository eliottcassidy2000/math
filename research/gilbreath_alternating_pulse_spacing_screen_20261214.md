# Which hot wheel tails can be screened in two columns?

This sharpens the [binary-boundary guard](https://github.com/eliottcassidy2000/math/blob/4b0328c9629987d2b4591dc0781ce47baedbc4d4/research/gilbreath_periodic_trap_prime_prefix_splice_20261214.md): the guard propagates cooling once present, but does not say whether it can first form. The missing mark is the chronological parity of alternating pulse spacings. It is not the number of pulses.

## Warm-column gate

Read an integer difference array in time: the column immediately left of y satisfies x[t+1]=|x[t]−y[t]|. Suppose eventually y uses only 0,1,2 and visits 2 infinitely often. Then x is eventually binary if and only if, eventually, both conditions hold:

1. Between successive 2s there are an even number of 1s.
2. At a sufficiently late 2 the parity of x is odd.

The second test can be computed directly from the initial seed and cumulative parity of all earlier y readings, even when those readings were larger than 2. Once the conditions hold at one late 2, they hold at every later 2. Necessity: binary x must equal 1 immediately before every 2, and each 1 toggles x. For sufficiency: while x>2, each positive input subtracts at least one, and the interval [0,2] is forward invariant. At a late 2 the prescribed odd value is therefore 1. The subsequent 0s leave the state fixed, 1s toggle it, and all 2s arrive in state 1. The binary output visits 1 infinitely often. A driver hitting values at least 3 infinitely often cannot produce an eventually binary neighbor at all, because y[t]≤x[t]+x[t+1].

## Two-column test at a scale-three tail

Let the tail initially consist of multiples of 3, and suppose its boundary column eventually uses 0 and 3 and has infinitely many pulses of 3. No prefix of width one can cool it. A prefix of width two can cool it (without residue restrictions) **if and only if one of the two alternating classes of spacings between successive 3 pulses consists entirely of even spacings after a transient**. For periodic input, test on one cyclic list of spacings, traversing the period twice if it has an odd number of pulses.

A first seed divisible by 3 eventually toggles between 0 and 3 on pulses, so cannot help. Any other first seed eventually lands in {1,2}, since each pulse subtracts 3 while x>3, and divisibility by 3 is invariant. Once there, each pulse interchanges the values. The lengths of its completed runs at 1 are precisely one alternating class of the spacings of the 3 pulses (counting from one update after the pulse); these are exactly the counts of 1s between bracketing 2s in the warm-column gate. Both orientations can be realized: use first seeds 1 and 2. With an arbitrary transient consisting of multiples of 3, they remain an adjacent reflected pair of the form {3k+1,3k+2}, possibly with labels swapped, until they reach {1,2}. For a legal orientation the second seed needs one definite parity, which can be chosen independently absent wheel constraints.

This is not a heat-count criterion. For spatial tails (3,0,0) repeated and (3,0,0,0,0) repeated, the corresponding index-zero temporal pulse spacing lists are (1,2) and (1,1,1,2,2,1,3,4). The first admits a two-column screen, the latter does not. These are integer-array examples only, and the wheel examples below use positive gaps.

## Exact wheel comparison

Take the [two mod-105 tapes](https://github.com/eliottcassidy2000/abstract-structures/blob/6e0fcfc0303f13cd70dda9e8c17ca0076bdb7198/abstract-concepts/gilbreath-marked-prime-comparisons/periodic-repair-preserving-failure.md) starting at half-coordinate 11, with motifs (6,6,seam) and seam lists (3,3,9,27,3) and (3,3,48,3). Phase means a marked position of the full period, starting from 0. All prepended half-gaps must be positive and every inserted site a unit modulo 105.

- Cap-27 tape: minimum screen width **two at all 15 phases**.
- Cap-48 tape: minimum width **two at phases 0,4,8** and **three at all nine other phases**. For those nine, changing the prepended gap sizes cannot make width two work, even if wheel checks are dropped.
- For each phase, the smallest maximum prepended half-gap **at the stated minimum width** is, respectively, (7,5,4,7,10,4,7,5,10,2,4,10,7,9,4) and (7,5,8,4,10,4,7,2,10,7,9,4). This is not a minimum over longer buffers.

The replay reads the exact finite-state time cycle of each rotated tail, uses the analytic test to reject width two where impossible, then checks positive seeds and newly inserted residues in increasing cap. Each column transfer exhausts its finite (phase,value) states. For feasible width two the search tries caps from one through the displayed witness; for the other phases, impossibility of width two holds with no cap. The examples connect to [Collatz conductor clocks](https://github.com/eliottcassidy2000/math/commit/7d59c60648c541cb4ca2d86635f25a916eb1844c) by retaining phase, and to [sole-entry tournament gluing](https://github.com/eliottcassidy2000/math/commit/5f8d3c79e51be5514e4a239a28d7950385652ac6) by distinguishing a legal interior from what its marked boundary permits. This neither produces those buffers in the prime sequence nor proves cooling for a genuine prime tail.

```js
function cyc(y,s){let q=new Map(),a=[],x=s;for(let n=0;;n++){let k=[n%y.length,x].join();if(q.has(k))return {pre:a.slice(0,q.get(k)),per:a.slice(q.get(k))};q.set(k,n);a.push(x);x=Math.abs(x-y[n%y.length]);}}
function run(y,s){let x=s,pre=[];for(let v of y.pre){pre.push(x);x=Math.abs(x-v);}let z=cyc(y.per,x);return {pre:pre.concat(z.pre),per:z.per};}
function trace(row){let q=new Map(),a=[];for(let n=0;;n++){let k=row.join();if(q.has(k))return {pre:a.slice(0,q.get(k)),per:a.slice(q.get(k))};q.set(k,n);a.push(row[0]);row=row.map((v,i)=>Math.abs(v-row[(i+1)%row.length]));}}
let z=[];
for(let seams of [[3,3,9,27,3],[3,3,48,3]]){
 let a=seams.flatMap(z=>[6,6,z]), x=11,all=[];
 const unit=k=>k%3&&k%5&&k%7;
 for(let i=0;i<a.length;i++){
  let root=trace(a.slice(i).concat(a.slice(0,i))),best=null,tests=0;
  function find(y,j,w,d,H){
   for(let s=1;s<=H;s++){let k=(j-s+105)%105;if(!unit(k))continue;
    let p=run(y,s),w2=[s,...w];tests++;
    if(d===1){if(Math.max(...p.per)<=1&&p.per.includes(1))return w2;}
    else {let r=find(p,k,w2,d-1,H);if(r)return r;}
   }
  }
  for(let d=1;d<=3&&!best;d++){
   if(d===1)continue;
   if(d===2){let e=root.per.map((v,i)=>v?i:-1).filter(i=>i>=0),P=root.per.length;if(e.length%2){e=e.concat(e.map(i=>i+P));P*=2;}let g=e.map((v,i)=>(e[(i+1)%e.length]+P-v)%P||P);if(![0,1].some(p=>g.every((v,i)=>i%2!==p||v%2===0)))continue;}
   for(let H=1;H<=24&&!best;H++){let w=find(root,x,[],d,H);if(w)best={d,H,w};}
  }
  all.push(best);x=(x+a[i])%105;
 }z.push(all);
}
const expected=[[7,5,4,7,10,4,7,5,10,2,4,10,7,9,4],[7,5,8,4,10,4,7,2,10,7,9,4]];
for(let i=0;i<z.length;i++)for(let j=0;j<z[i].length;j++){
 const d=i===0||j%4===0?2:3;
 if(!z[i][j]||z[i][j].d!==d||z[i][j].H!==expected[i][j])throw Error([i,j,z[i][j]]);
}
console.log(JSON.stringify(z));
```
