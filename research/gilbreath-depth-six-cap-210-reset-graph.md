# The first Gilbreath saturation reset still has a finite wheel bound

With every gap at most 210 and the starting prime above 23, a run of consecutive positive-range saturated depth-six windows has at most 77 windows. Here saturation means that the sixth absolute difference of seven consecutive gaps equals their positive range. The bound is unconditional and does not assert a prime realization. The [previous wheel](https://github.com/eliottcassidy2000/math/blob/42e8c6f1597a2528898eb792d2fdfddb0704e773/research/littlewood-gilbreath-depth-six-wheel-profile-below-210.md) assumed gap cap strictly below 210 so that a uniform overlap, and hence a change of alphabet, was impossible.

## From an overlap to a doublet

If a length-(d+1) window attains its range A>0 at depth d, all entries equal its minimum or maximum. Indeed one of the depth-(d-1) parents must attain A, the other must be zero. By induction the first parent's inputs are binary; the other parent's single new endpoint, after subtracting the minimum, is transformed at every step along its boundary by either x→x or x→A−x. To yield zero it must also be binary. This includes the d=1 base case. On a two-height window, after scaling to bits, the depth-six rule therefore reads the XOR at positions 0,2,4,6 and requires it to equal one.

Adjacent seven-gap windows share six gaps. Whenever two heights occur in the overlap, the alphabet stays fixed. With a constant overlap there are seven prime sites in arithmetic progression. Parity and the moduli 3, 5, 7 force its positive common gap to be divisible by 210, hence exactly c=210 at the cap. A string of seven c's is prohibited by positive range. At a six-c block, the first new gap is b≠c if there is one. The next window forces the second new gap to be b too: it contains c and b, and the XOR reads three c positions and the new position. Each successive window then forces c until six c's have been rebuilt. Formally, with c at indices 0 through 5 and b at 6 and 7, for i=8,…,13 the window ending at i contains a b and a c among its predecessors, and exactly one of its three earlier XOR positions is b. The same proof works backward. A complete bridge between successive full six-c blocks is therefore exactly b,b, and its three prime sites modulo 3 force 3|b, hence 6|b. This is the renewal step with the actual prime locations retained, rather than only the local two-height labels.

## Acyclic residue graph

A state is the residue vector r of the prime at the start of a six-c block. The seven residues r+210j, 0≤j≤6, must all avoid zero at each wheel prime. For a doublet b in {6,12,…,204}, the next state is r'=r+1260+2b, and the intermediate site r+1260+b must also avoid zero. These conditions exactly encode wheel admissibility for a complete bridge. No residue at 3 is needed: all these gaps are multiples of 3. Reversal gives the equivalent left tail test. A truncated tail of length 2 through 7 consists of b,b followed by up to five c's and hence also has b divisible by 6. A length-one tail is conservatively allowed without a sieve test.

| Largest wheel prime | States removed (all) | Labeled bridges | Max bridges | Gap bound with tails |
| ---: | ---: | ---: | ---: | ---: |
| 13 | 576 | 976 | 45 | 380 |
| 17 | 5,760 | 5,344 | 17 | 155 |
| 19 | 69,120 | 34,624 | 9 | 90 |
| 23 | 1,105,920 | 333,824 | 8 | 83 |

Every bridge contributes eight gaps, the initial block contributes six, and a longest-path calculation adds the endpoint tail budgets. Kahn's algorithm visits every state, proving no cycle in any of the displayed graphs. The last column is an upper bound incorporating the two tails; it is not a primality claim. A tape without any six-c block cannot switch alphabet. In that case use the previous wheel's period-eight enumeration, including 210 as the larger gap: the same maximum 27 survives using primes 3,5,7,11,13,17,19, witnessed by the same masks 29 and 197 on (60,150). For a run with w windows the tape has w+6 gaps, giving the 77-window bound.

## Replay

```js
function solve(P){
let S=[[]];for(const p of P)S=S.flatMap(s=>Array.from({length:p-1},(_,i)=>i+1).filter(r=>Array.from({length:7},(_,j)=>(r+210*j)%p).every(Boolean)).map(r=>[...s,r]));
const key=s=>s.reduce((v,r,i)=>v*P[i]+r,0);
const idx=new Map(S.map((s,i)=>[key(s),i]));
const head=new Int32Array(S.length), adj=S.map(r=>{let a=[];for(let b=6;b<210;b+=6){if(P.some((p,i)=>(r[i]+1260+b)%p===0))continue;const j=idx.get(key(r.map((v,i)=>(v+1260+2*b)%P[i])));if(j!==undefined){a.push(j);head[j]++;}}return a;});
function arm(r,sgn){let best=1;for(let b=6;b<210;b+=6){let s=0,l=0;for(let i=0;i<7;i++){s+=i<2?b:210;if(P.some((p,j)=>(r[j]+sgn*s)%p===0))break;l++;}best=Math.max(best,l);if(best===7)break;}return best;}
const queue=[],D=new Int32Array(S.length),A=Int32Array.from(S,r=>arm(r,-1));head.forEach((h,i)=>{if(!h)queue.push(i)});
let max=0,length=0;for(let k=0;k<queue.length;k++){const i=queue[k];max=Math.max(max,D[i]);length=Math.max(length,6+A[i]+arm(S[i].map((r,j)=>(r+1260)%P[j]),1));
for(const j of adj[i]){D[j]=Math.max(D[j],D[i]+1);A[j]=Math.max(A[j],A[i]+8);if(--head[j]===0)queue.push(j);}}
return [S.length,adj.reduce((a,row)=>a+row.length,0),queue.length,max,length];
}
const P=[5,7,11,13,17,19,23];
const expected=[
[576,976,576,45,380],
[5760,5344,5760,17,155],
[69120,34624,69120,9,90],
[1105920,333824,1105920,8,83]
];
for(let i=4;i<=7;i++){
 if(JSON.stringify(solve(P.slice(0,i)))!==JSON.stringify(expected[i-4])) throw Error("reset graph mismatch");
}
```

For the no-block case the preceding paper's replay suffices: use v≤210 and W=[3,5,7,11,13,17,19], and verify no prefix of length 28 and only the two indicated length-27 survivors. These checks concern local saturation, not the Gilbreath leading column.
