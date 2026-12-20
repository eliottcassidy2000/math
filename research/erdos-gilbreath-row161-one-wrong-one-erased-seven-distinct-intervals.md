# Row 161: seven distinct attempts for one wrong report and one erasure

The actual finite row-161 seed uses the standard bands, parities, start 3, inherited ten-test wheel and 2,097,152 half-gaps. Each instrument asks if a named interval subtotal agrees with its reference modulo 3. Accept all permitted transcripts on the actual tape and none on a tape with a wrong row. Other correct-row tapes may be left uncertified.

**Seven adaptive attempts are sharp if no interval is repeated.** Allowing repeats, six suffice and are necessary: retry the erased attempt in [the five-attempt one-error strategy](https://github.com/eliottcassidy2000/math/blob/f8971ab35ed3d265f9a390dbb02bc0499306c9f1/research/erdos-gilbreath-row161-five-adaptive-noisy-intervals.md), and erase the first attempt for the lower bound. This is also a special case of [Littlewood's general reread budget](https://github.com/eliottcassidy2000/math/blob/5a73d0fa2b8f6f511f4583960aee5822bc60ea20/research/littlewood-gilbreath-two-million-adaptive-any-interval-faults.md).

## Actual lower-bound cube

Start from [Shannon's four pure witnesses](https://github.com/eliottcassidy2000/math/blob/ed8c50d4ba527e20570aa857e9fcb5ec776bf41f/research/shannon-gilbreath-two-million-optimal-two-interval-bit-certificate.md). The edits may be combined independently since each closes before the next. Actual gaps become:
```
1094423,1094424  (9,4)    -> (7,6)
1319932,1319935  (5,3)    -> (3,5)
1319942,1319943  (12,105) -> (14,103)
1319944,1319945  (12,18)  -> (14,16)
```
The displaced primes 17051977; 20831137,20831143,20831173; 20831327; 20831561 all pass the wheel. The displacements are -2,-2,+2,+2 respectively on cut sets A={1094424}, E={1319933,1319934,1319935}, C={1319943}, B={1319945}. All 15 nonempty combinations give a wrong row. Replay: generate consecutive primes by trial division around (cut,prime)=(1094424,17051981) and (1319933,20831141) to a margin of 161 gaps around the edited sites and fold 161 times. With A the cell 1094274 changes from 0 to 2. With E alone, 1319782 changes from 0 to 2. Without A but with C or B, 1319814 changes from 0 to a positive even value.

Every interval compares a pair among these four labels and a permanent zero label for any outside cut. Constant queries can be simulated truthfully at no cost. Give the observer unlimited repeats of any comparison involving E or zero, making the lower bound stronger. Only A-C, A-B, C-B cannot repeat, since both cuts are physical singletons. The actual 16-tape cube rules out six even in this enlarged comparison menu.

## Upper bound

Use A,E,F,G,C,B at 1094424,1319933,1319934,1319935,1319943,1319945. The first four independently range over {0,-2}, the last two over {0,+2} in an enlarged model. A,C,B and any one of E,F,G fixed at zero suffice by [the alternate clean banks](https://github.com/eliottcassidy2000/abstract-structures/blob/3ac14e9d3572a23585f0889fc668ca9de42b5e13/abstract-concepts/gilbreath-two-million-two-intervals-mixed-erasure.md). Over all 64 enlarged assignments, the decision tree accepts actual and excludes every assignment outside this sufficient condition. Take the first successful choice at each node of the recursion to synthesize the tree.

S and T hold possibilities with zero and one wrong answer respectively. A received answer with mask a replaces them by S intersect a and (T intersect a) union (S minus a). Erasure leaves both sets unchanged, uses the interval, and spends the erasure. Once the actual and forbidden possibilities do not coexist, decide accordingly. Zero mask for cut displacements is the actual tape in this reduced view. Self-contained decision replay:
```js
function solve(n,s,edges,bad,once,H) {
 const all=(1n<<BigInt(1<<n))-1n;
 const col=edges.map(([i,j])=>{
  let m=0n;
  for(let b=0;b<1<<n;b++) if(s[i]*(b>>i&1)!==s[j]*(b>>j&1)) m|=1n<<BigInt(b);
  return m;
 });
 const memo=new Map();
 function win(S,T,Q,h,e) {
  if(!((S|T)&1n)||!((S|T)&bad))return true;
  if(!h)return false;
  const k=[S,T,Q,h,e].join();
  if(memo.has(k))return memo.get(k);
  const v=edges.some((_,q)=>{
   const z=1<<q;if(Q&z)return false;
   const R=once[q]?Q|z:Q;
   return (!e||win(S,T,R,h-1,0))&&[col[q],~col[q]].every(a=>win(S&a,(T&a)|(S&~a),R,h-1,e));
  });
  memo.set(k,v);return v;
 }
 return win(all,0n,0,H,1);
}
const pairs=k=>Array.from({length:k},(_,i)=>Array.from({length:k-i-1},(_,j)=>[i,i+1+j])).flat();
const low=pairs(5),high=pairs(6);
if(solve(4,[-1,-1,1,1,0],low,65534n,low.map(([i,j])=>i!==1&&j!==1&&j!==4),6))
 throw Error("lower bound");
let bad=0n;
for(let b=0;b<64;b++)if((b&49)||(b&14)===14)bad|=1n<<BigInt(b);
if(!solve(6,[-1,-1,-1,-1,1,1],high,bad,high.map(()=>true),7))throw Error("upper bound");
```

This is a finite seed certificate, not an infinite Gilbreath bound.
