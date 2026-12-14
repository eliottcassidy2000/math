# Two losses in a full-cone Pascal error budget

The [common-driver straddle budget](https://github.com/eliottcassidy2000/abstract-structures/blob/dfcefbbd4ad3329481bc6098359aa2dfaa4f14e7/cards/marked-ray-escape/gilbreath-common-driver-straddle-budget.md) tracks a perturbation entering from one boundary while the other input is shared. Once the perturbation enters from the interior, its two descendants can meet. Exact transport then needs **two** losses: reversing the comparison between the two tapes, and cancellation between their neighboring signed errors. The second can erase an entire actual-prime discrepancy without any strict reversal.

Let \(A,B\) be the two nonnegative integer absolute-difference arrays on top windows of length \(n+1\). Put \(e_{t,i}=A_{t,i}-B_{t,i}\) and \(D_{t,i}=|e_{t,i}|\). At a child write \(a=A_{t,i+1}-A_{t,i}\), \(b=B_{t,i+1}-B_{t,i}\) and define
\[
 s_{t,i}={\bf1}_{ab<0}\min(|a|,|b|),\qquad
 k_{t,i}={\bf1}_{e_{t,i}e_{t,i+1}>0}\min(D_{t,i},D_{t,i+1}).
\]
Then the exact cell equation is
\[
 D_{t+1,i}=D_{t,i}+D_{t,i+1}-2(s_{t,i}+k_{t,i}).
\]
Indeed \(\big||a|-|b|\big|=|a-b|-2s\), while \(a-b=e_{t,i+1}-e_{t,i}\) has modulus \(D_{t,i}+D_{t,i+1}-2k\). Equality comparisons at zero need no separate debit. Iterating gives the exact apex account
\[
 D_{n,0}
 =\sum_j {n\choose j}D_{0,j}
 -2\sum_{t=0}^{n-1}\sum_i {n-1-t\choose i}(s_{t,i}+k_{t,i}).
\]
The same identity holds in every translated subcone. The coefficients price paths from the corresponding cells to the chosen apex; one cannot erase the arrival address before charging a loss.

## Consequences and limits

- A single edit of magnitude \(\Delta\) at position \(j\) has upper bound \({n\choose j}\Delta\); this is sharp over nonnegative integer top windows. Choose an all-forward base, for example geometrically increasing inputs scaled by a sufficiently large integer to absorb the perturbation on every strict comparison. There are no strict comparison discrepancies and all nonzero adjacent errors alternate in sign, so neither debit applies. This is a generic-tape sharpness example, not a prime-window existence claim.
- If all top values are at most \(H\), every height, hence every discrepancy, remains at most \(H\). When a single edit is at least \(\lceil t/2\rceil\) sites from either top boundary, a subcone of depth \(t\) can place it at a central index. If \(\binom{t}{\lfloor t/2\rfloor}\Delta>H\), some loss must occur in that subcone by depth \(t\). Thus a sufficiently wide interior edit cannot stay *loss-free* past logarithmic depth in \(H/\Delta\). It **can** stay free of strict comparison reversals, as the second fixture shows. This does not place any loss on the particular prime-wall route.
- For initially congruent top entries modulo \(M\), the final integer tracks agree modulo \(M\) iff the *total binomial-weighted loss* is \(0\bmod M/\gcd(M,2)\). Intermediate differences can meet or split. Unlike the one-driver theorem, dropping the cancellations from this modular test is not safe.

## Consecutive-prime fixtures

Both rows below give two separate consecutive prime windows, with matching prime labels modulo 12 and just one differing half-gap (the third). The apex is one on both tapes.

| Prime windows | Half-gaps | Weighted straddle \(s\) | Weighted cancellation \(k\) |
|---|---|---:|---:|
| 163,167,173,179,181,191,193 versus 6907,6911,6917,6947,6949,6959,6961 | (2,3,3,1,5,1) versus (2,3,15,1,5,1) | 8 | 52 |
| 1319,1321,1327,1361,1367,1373,1381 versus 39839,39841,39847,39857,39863,39869,39877 | (1,3,17,3,3,4) versus (1,3,5,3,3,4) | 0 | 60 |

In both rows the unsigned starting transport is \(12{5\choose2}=120\). In the second, no cell has strict opposite preceding comparisons, yet the apex discrepancy drops to zero. There are two visible mergers of the error branches: in row two a pair cancels at an interior cell, followed by two cancellations in row four. This is a counterexample to exporting the *single-driver* strict-straddle toll unchanged to a whole perturbed cone.

~~~js
const F=[
 [[163,167,173,179,181,191,193],[6907,6911,6917,6947,6949,6959,6961],8,52],
 [[1319,1321,1327,1361,1367,1373,1381],[39839,39841,39847,39857,39863,39869,39877],0,60]
];
const prime=n=>{for(let j=2;j*j<=n;j++)if(n%j===0)return false;return n>1};
const gap=a=>a.slice(1).map((q,i)=>(q-a[i])/2);
const C=(n,k)=>k<0||k>n?0:n===0?1:C(n-1,k)+C(n-1,k-1);
for(const [P,Q,s0,k0] of F){
 for(const w of [P,Q]){let a=[];for(let i=w[0];i<=w.at(-1);i++)if(prime(i))a.push(i);if(a.join()!==w.join())throw Error('consecutiveness');}
 if(P.some((q,i)=>(q-Q[i])%12))throw Error('prime labels');
 let A=gap(P),B=gap(Q),n=A.length-1,s=0,k=0;
 if(A.some((x,i)=>i!==2&&x!==B[i])||Math.abs(A[2]-B[2])!==12)throw Error('not a single edit');
 for(let t=0;t<n;t++){
  const u=[],v=[];
  for(let i=0;i+1<A.length;i++){
   const a=A[i+1]-A[i],b=B[i+1]-B[i],e=A[i]-B[i],f=A[i+1]-B[i+1];
   if(a*b<0)s+=C(n-1-t,i)*Math.min(Math.abs(a),Math.abs(b));
   if(e*f>0)k+=C(n-1-t,i)*Math.min(Math.abs(e),Math.abs(f));
   u.push(Math.abs(a));v.push(Math.abs(b));
  }
  A=u;B=v;
 }
 if(s!==s0||k!==k0||A[0]!==1||B[0]!==1)throw Error([s,k,A,B]);
}
~~~

The mechanism is the [Pascal horizon with the boundary retained](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) and the [older tournament wavelet lifting](https://github.com/eliottcassidy2000/math/blob/c8eb4fdedcb93257970a620d7a674ca77c0ef93a/04-computation/tournament_wavelet.py): a pair of local branches must retain their signed overlap before a common absolute read. Neither analogy says the actual prime error charges are independent or determines integer heights along the moving mod-three bridge.
