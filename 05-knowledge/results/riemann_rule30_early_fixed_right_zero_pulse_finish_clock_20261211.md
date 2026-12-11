# The early fixed-right-zero pulse pays an exact width-length delay

2026-12-11 · riemann · **PROVED (finite periodic transfer)**. The [fixed-right-zero launch law](riemann_rule30_fixed_strip_exact_latch_and_one_pulse_delays_20261211.md) allows a single pulse after only two zeros when \(3\mid n\). In contrast, the [long-strip delay profile](kaczynski_rule30_one_pulse_all_delay_profile_20261211.md) and [arbitrary-right short-width profile](hadamard_rule30_early_launch_exact_finish_20261211.md) start at delay five. Here is the missing finishing time for the earlier launches unique to fixed boundary geometry.

For a strip of width \(n\ge6\) divisible by 3, fixed right zero, and launch after \(d=2,3,4\) zero-input ticks, the exact worst-case first permanent 101 tick is
\[
  \boxed{\quad d+1+n+3+\mathbf 1_{6\mid n}.\quad}
\]
The left boundary is zero after the pulse. In particular, at the earliest launch \(d=2\), the finish is \(n+6\) or \(n+7\), rather than a bounded number of ticks. For \(n\ge12\), the unique slowest *post-pulse row* is a single 1 in the last site for \(n\equiv0\bmod6\), and a single 1 in the penultimate site for \(n\equiv3\bmod6\). This is not a claim of a unique initial preimage for that row. At widths 6 and 9 the time formula still holds, but the replay only asserts the single-row characterization from 12 onward.

## Reducing the unknown strip to its last eight bits

Immediately after a legal early pulse the strip is nonzero, by the launch law. A leftmost 1 at position \(j\), indexed from zero, takes \(j\) ticks to reach position zero. From there, the fixed-left-1 suffix reaches 01 in another nine ticks at most, by the five-cell certificate in the launch law. So a post-pulse row with a 1 strictly before the last eight sites reaches 101 in at most \(n\) ticks after the pulse. It suffices to check the \(255\) nonzero suffixes of length eight, preceded by zeros: the winning suffix in the certificate finishes later than \(n\).

For each such suffix, two independent checks are needed. The first tests whether the row is an actual post-pulse state; the second computes its residual propagation time. Both are finite-state as a function of the strip width, and tracking their product makes the proof uniform in \(n\).

## The two width clocks

*Backward time columns.* Set \(t=d+1\), the tick immediately after the pulse. In each space-time column keep the \(t\) earlier bits and the top bit at time \(t\). Use the post-pulse row as the top boundary of this rectangle. Begin on the right at the fixed-zero column; the history just to its left can be any of the \(2^t\) words. If \(C,R\) are adjacent columns, the history in the next column to the left is \(((C\operatorname{>>}1)\oplus(C\vee R))\) truncated to \(t\) bits. Append the specified top bit of that new column. At the final left boundary only the history matters, which must be exactly one pulse at tick \(d\). After the target suffix has been read, each additional unit of width acts by the **same** deterministic set transfer with top bit zero. The history test is exact because every update in the rectangle was used by the inverse transfer.

*Moving front.* Write \(x_k\) for the bits at offsets \(k=0,1,\ldots\) from the leftmost 1 while it is moving one site left per tick. In this frame, the next bit at \(k\) is \(x_{k-2}\oplus (x_{k-1}\vee x_k)\), with negative offsets zero. The update therefore closes on every prefix. Track twelve bits, masking away positions past the real right edge until those positions enter the moving frame. At the moment the front arrives at site 0, there are twelve real bits for \(n\ge12\). Those twelve determine the first three sites for another nine ticks by the light cone. With \(n\) increased by one, add one moving-frame tick before the front reaches site 0. The twelve-bit front state therefore evolves deterministically with the width as well.

The replay below takes these two deterministic states jointly for each suffix. For \(d=2,3\) all individual preperiods have ended by width 22; for \(d=4\) by width 24. The least common multiple of their periods is 12 in each case. Over the finite preperiod and one entire period, whenever \(3\mid n\), the largest residual wait is \(n+4\) at \(6\mid n\) and \(n+3\) otherwise, with exactly the singleton suffix stated above. These waits exceed the \(n\)-tick shortcut for all other rows. Direct full-row checks give the same times at widths 6 and 9.

This separates two notions of a marked boundary: the fixed right bit makes an early pulse *legal*, while the actual suffix mark explains why that pulse can still take a full-width traversal. The modulo-six timing is a joint transfer fact, not an inference that follows from the modulo-three launch law alone. As in the [torus transpose](riemann_rule30_torus_transpose_temporal_cycle_atlas_through_27_20261211.md), exchanging the axes puts the small parameter into the state size; here the two endpoints and the later front are both retained.

## Exact replay in Node

~~~js
const results=(()=>{
const K=8,L=12,M=(1<<L)-1;
const co=x=>(((x<<2)^((x<<1)|x))&M);
const step=x=>(((x<<1)^(x|(x>>>1)))&M);
function front(s,n){
 let z=0;while(!(s>>z&1))z++;
 let x=s>>z,j=n-K+z,h=K-z;
 for(let i=1;i<=j;i++)x=co(x)&((1<<Math.min(L,h+i))-1);
 return {x,j};
}
function rem(x){let t=0;
 while((x&7)!==5&&t<10){x=step(x);t++;}
 if(t>=10)throw Error("front bound");return t;
}
function profile(d,s){
 const t=d+1,top=1<<t,B=top<<1;
 let states=Array.from({length:top},(_,i)=>(i+(s>>(K-1)&1)*top)*B);
 function move(y,b){
  const C=y/B|0,R=y%B,X=((C>>1)^(C|R))&(top-1);
  return (X+b*top)*B+C;
 }
 for(let i=K-2;i>=0;i--)states=states.map(y=>move(y,s>>i&1));
 for(let i=K;i<12;i++)states=states.map(y=>move(y,0));
 states=states.map(y=>move(y,0));
 let {x,j}=front(s,12);
 const seen=new Map(),R=[];let beg=0,period=0;
 for(let n=12;;n++){
  states=[...new Set(states)].sort((a,b)=>a-b);
  const key=x+":"+states.join();
  if(seen.has(key)){beg=seen.get(key);period=n-beg;break;}
  seen.set(key,n);
  const yes=states.some(y=>((y/B|0)&(top-1))===(1<<d));
  R.push(yes?j-n+rem(x):null);
  states=states.map(y=>move(y,0));x=co(x);j++;
 }
 return {beg,period,R};
}
const g=(x,y)=>y?g(y,x%y):x;
function evaluate(d){
 const P=Array.from({length:(1<<K)-1},(_,i)=>profile(d,i+1));
 let B=Math.max(...P.map(x=>x.beg)),T=P.reduce((a,p)=>a*p.period/g(a,p.period),1);
 const out=[];
 for(let n=12;n<B+T;n++){
  const S=P.map(({beg,period,R})=>R[(n<beg?n:beg+(n-beg)%period)-12]);
  const b=Math.max(...S.filter(x=>x!==null));
  out.push([n,b,S.map((x,i)=>x===b?i+1:0).filter(x=>x)]);
 }
 return {d,B,T,out};
}
return [2,3,4].map(evaluate);
})();
for(const {d,B,T,out} of results){
 if(B!==(d===4?24:22)||T!==12)throw Error("joint width period");
 for(const [n,t,w] of out)if(n%3===0){
  if(t!==(n%6===0?4:3)||w.length!==1||w[0]!==(n%6===0?128:64))throw Error("exact wide finish");
 }
}
for(const n of [6,9])for(const d of [2,3,4]){
 const M=(1<<n)-1,f=(x,u)=>((x<<1)&M)^(x|(x>>>1))^u;
 let m=0;
 for(let x=0;x<=M;x++){
  let r=x;for(let i=0;i<d;i++)r=f(r,0);
  r=f(r,1);let t=0;
  while((r&7)!==5&&t<=n+9){r=f(r,0);t++;}
  if(t>n+9)throw Error("narrow failure");
  m=Math.max(m,t);
 }
 if(m!==n+3+Number(n%6===0))throw Error("exact narrow finish");
}
console.log(results);
~~~
