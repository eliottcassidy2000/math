# Twenty-two marks: five physical continuations recover every initial mask

The [22-time cover tensor](https://github.com/eliottcassidy2000/math/blob/87a62b8a5c3437f896d2df51fb3d32de36bcfbfa/research/lonely-runner-twenty-two-time-cover-tensor-and-recursion.md) has 302 attainable initial masks, only 12 of which are distinguishable by one physical continuation. With continuations of *at most* d further physical speeds, the exact numbers of distinguishable masks are

|d|0|1|2|3|4|5|
|--|--:|--:|--:|--:|--:|--:|
|classes|2|12|45|100|254|302|

There are exactly 124 unordered pairs whose minimum distinguishing depth is five. Even the empty mask and the singleton of the first marked time require five *further* speeds to distinguish. All 302 attain their masks on open intervals, so distinct physical speeds can be used even if the same mask is wanted more than once. This is exact for the finite board, not for the full conjecture.

## The marked omission test

Let T be the board and S the family of attainable one-speed masks. For a site b define Q_b(U) as the minimum number of physical masks avoiding b whose union covers U; set it to infinity if none exists. The minimum continuation depth separating A and B is

    min( min_{b in A\B} Q_b(T\A),  min_{b in B\A} Q_b(T\B) ).

Indeed, an extension that completes A but not B must omit some site b of A outside B while hitting all sites outside A. The reverse direction is identical. Thus no need to list all d-speed unions. For each b remove masks containing b, discard every remaining mask contained in another, and compute exact unweighted set cover on the residual board. For an uncovered site i, branch over masks containing it. Each call strictly shrinks the uncovered set. This gives a finite distinguishing depth and a particular continuation, not just an equivalence count.

The fixed-point nuance is that the one-step quotient of 12 is **not** a congruence under further physical union. The finite 5-step quotient is already equality, and the decreasing residual-board size, not the ability of a program to name itself, proves termination. In arithmetic tensor terms the missing site is a named boundary index; summing over it before testing the continuation loses the witness. Compare the [shared-clock CRT tensor](https://github.com/eliottcassidy2000/math/blob/91d23283f55941c4bd1692f51fe33b231e7ad4ea/research/lonely-runner-shared-clock-tensor-sharp-common-key.md), where removing the shared residue index can similarly make incompatible data look compatible.

## Replay

Generate the 302 masks S with the exact rational breakpoints in the cited board, then run this dependency-free JavaScript with S (numeric 22-bit masks). It compares all 45,451 distinct pairs.

```js
function audit(S) {
  const A = [...S].sort((a,b) => a-b), T = (1<<22)-1;
  if (A.length !== 302 || new Set(A).size !== 302) throw Error("mask list");
  const Q = Array.from({length:22}, (_,b) => {
    const src = A.filter(a => !(a & (1<<b)));
    const big = src.filter(a => !src.some(c => a!==c && (a&c)===a));
    const I = Array.from({length:22},(_,i)=>big.filter(a=>a&(1<<i)));
    const order = [...I.keys()].sort((a,b)=>I[a].length-I[b].length);
    const memo = new Map([[0,0]]);
    function cover(U) {
      if (memo.has(U)) return memo.get(U);
      const i = order.find(i=>U&(1<<i));
      let out = 99;
      for(const a of I[i]) out = Math.min(out,1+cover(U&~a));
      memo.set(U,out); return out;
    }
    return A.map(a=>cover(T^a));
  });
  function dist(i,j) {
    let ans = 99;
    for(let b=0;b<22;b++) if((A[i]^A[j])&(1<<b))
      ans=Math.min(ans,Q[b][A[i]&(1<<b)?i:j]);
    return ans;
  }
  const cls=Array(6).fill(0); let far=0;
  for(let i=0;i<A.length;i++) {
    const previous=A.slice(0,i).map((_,j)=>dist(i,j));
    for(let d=0;d<=5;d++) if(previous.every(v=>v<=d)) cls[d]++;
    far+=previous.filter(v=>v===5).length;
  }
  if (String(cls)!=="2,12,45,100,254,302" || far!==124 ||
      A[0]!==0 || A[1]!==1 || dist(0,1)!==5) throw Error("depth audit");
  return {cls,far};
}
```
