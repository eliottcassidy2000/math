# Sharp noisy fixed-bank costs for a dyadic binary ascent budget

The [seven-toll finite prime-prefix bank](https://github.com/eliottcassidy2000/math/blob/f90ce1b946d75d4cef34d0bc7eae1f2c9484e7f2/research/weil-gilbreath-six-toll-bank-binary-read-fault-budgets.md) compresses to a six-dimensional code. The [fixed-edge binary-tail budget](https://github.com/eliottcassidy2000/math/blob/646de6cffa1efb3b6191d9b80cc608b85eb7618b/research/gilbreath-dyadic-edge-ascent-parity-read-lower-bound.md) behaves differently: even a one-bit decision forces the same distance as full trace recovery in a *fixed linear* bank.

Let L≥4 be a power of two. Fix the two equal edge endpoints and test any nontrivial ascent threshold. Put n=L−1; the n interior base row bits are independent and the two exterior bits are fixed. The exact fixed-bank costs are:
- One known erasure: n+1 parity checks.
- One wrong report: n+r checks, with r the least integer satisfying 2^r≥n+r+1.
- One wrong report with each check touching at most two free physical bits: 3L/2 checks.

At L=16 these costs are 16, 20 and 24. The adaptive **noiseless** result from the preceding note is 15; no adaptive one-error optimality is claimed here.

**Why the one-bit question forces full code distance.** Its accepting set has odd size. For every nonzero displacement u in the free-bit vector space, translation by u is a fixed-point-free involution, so it cannot preserve that set. Some two inputs differing by u have opposite answers. In a fixed parity bank their output displacement is Au regardless of those inputs. A single erasure or error makes those answers indistinguishable if that weight is below two or three respectively. Thus every nonzero u, not just a collection of named paths, incurs the full distance requirement. Conversely full distance allows reconstruction and hence evaluation.

**Unrestricted banks.** The erasure bound follows by rank after losing one row, and the n coordinate checks plus their XOR attain it. For one wrong report use disjoint radius-one Hamming balls, obtaining 2^n(1+m)≤2^m for m checks. To attain equality of the length bound (not necessarily of this inequality), use an r-row parity-check matrix with m distinct nonzero columns including the r coordinate vectors. Its kernel has dimension n and distance at least three. It can be encoded systematically.

**Two-bit banks.** Add a grounded vertex to the n free bits; queries of one or two bits are its incident edges or edges between free vertices. Constant queries are useless. Report differences are exactly cuts. Every nontrivial cut must have size three or more, so every vertex has degree at least three, including ground (use the shift flipping all free bits). The lower bound is 3L/2. Use a cycle on L vertices plus its antipodal perfect matching, and ground any vertex. A cut crossing exactly two cycle edges is a single proper nonempty interval, which cannot be invariant under the antipodal map. It crosses at least one matching edge. Every other nontrivial cut crosses at least four cycle edges. This construction includes the L=4 tetrahedron and for L=8 is the Wagner graph, not the cube.

This is a finite, synthetic, fixed-edge lower bound. It does not say a prime prefix requires the same checks, nor replace the optimization over multiple incoming paths.

## Replay

Enumerates every nonzero free-bit difference at L=4,8,16 for the two one-error constructions; expected results (L, erasure, unrestricted, pairwise): (4,4,6,6), (8,8,11,12), (16,16,20,24), with 32,901 differences checked.

```javascript
const wt = x => { let k=0; while(x){x&=x-1;k++;} return k; };
let tested=0;
for(const L of [4,8,16]) {
  const n=L-1;
  let r=1; while((1<<r)<n+r+1)r++;
  const labels=[];
  for(let a=1;labels.length<n;a++)if(wt(a)>1)labels.push(a);
  let unrestricted=Infinity, pairs=Infinity;
  for(let x=1;x<(1<<n);x++){
    let s=0; const g=i=>i===n?0:((x>>i)&1);
    for(let i=0;i<n;i++)if(g(i))s^=labels[i];
    unrestricted=Math.min(unrestricted,wt(x)+wt(s));
    let d=0;
    for(let i=0;i<L;i++)d+=g(i)^g((i+1)%L);
    for(let i=0;i<L/2;i++)d+=g(i)^g(i+L/2);
    pairs=Math.min(pairs,d);tested++;
  }
  if(unrestricted!==3||pairs!==3)throw Error("distance");
  console.log(L,n+1,n+r,3*L/2);
}
console.log("checked",tested,"nonzero differences");
```
