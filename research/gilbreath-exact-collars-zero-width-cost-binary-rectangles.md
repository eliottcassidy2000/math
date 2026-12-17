# Exact collars can remove all width cost from a Gilbreath rectangle

[Fermat's opposite-boundary certificate](https://github.com/eliottcassidy2000/math/blob/73e333dfe59b7d69af69f7e95e91a308bcc6aaed/research/fermat-gilbreath-whole-rectangle-height-cooling-opposite-boundary.md) removes one height across the entire prospective width at once. [Euler's chain](https://github.com/eliottcassidy2000/math/blob/a994ad472065ba9869e4b461d10c6b1b7056615d/research/gilbreath-chained-opposite-boundary-prime-certificate-through-1499977.md) rolls the whole certified edge at a new anchor. A different move is to roll only a narrow exact collar, preserving the original alignment and selecting the remaining width *after* this exact transfer.

Let w be the old edge of length L; let A_j be the apex of the first j future half-gaps alone. The aligned rectangle's column j is the exact fold of column j-1 driven from the top value A_j: with z=A_j, read the preceding column from beginning to end, replacing each entry x by z=|z-x|. For a collar of c columns run just these c folds, checking each of their Lth entries is binary. Retain the actual cth column, including all of its L entries, as the drive for the residual rectangle. Its initial states are precisely A_(c+1),...,A_D from the ORIGINAL future tape: do not restart the opposite-boundary triangle at the collar exit. This follows immediately by the recurrence on the same aligned rectangle.

Now apply Fermat's staircase with width D-c (and cap from the new drive and the residual initial states). The especially favorable case is when both boundaries are already binary. Then every cell of the residual rectangle is binary by induction, for any width for which the opposite boundary is checked. It costs no further width-dependent work on the old edge. Compare O(cL+D²) direct proof work after the anchor rather than O(DL+D²) literal updates. Neither certifies the unseen tail.

## Real rectangles, all at the same chosen test width

| Anchor | Width by uncollared staircase | Exact collar | Binary residual checked through | Total certifiable appends at test width |
|---:|---:|---:|---:|---:|
| 99,991 | 1,368 | 8 | 294,757 | 16,000 |
| 199,999 | 1,198 | 32 | 401,773 | 16,000 |
| 299,993 | 4,331 | 8 | 506,101 | 16,000 |

At 99,991 the only opposite-boundary heights above one in the entire batch were 6,2,2,3,4 at positions 1,2,3,4,6 (one-based). The maximum raw gap was 86. The collar exits at 100,109; every remaining shifted left-boundary entry and every remaining opposite apex is binary. Independent literal recurrence checked every prime-2 wall from the initial wall through 294,757. Euler's independently checked chain includes the entire 299,993 batch. The sizes above are finite checkpoints, not first failure limits.

The analogy with [marked bit cuts and exact trailing intervals](https://github.com/eliottcassidy2000/abstract-structures/blob/c5308e11d656d79945137718756458e0bda2810f/abstract-concepts/marked-bits-versus-complete-low-residue-cooling.md) is boundary conditioning: reading the exact upstream trace can eliminate an uncertainty cost on all remaining columns. Here the new arithmetic question is whether the opposite boundary eventually enters {0,1} at some actual anchor with a binary collar exit, or how often such entrances recur. This provides no such unbounded statement.

```js
const N=510000, C=new Uint8Array(N+1), P=[];
for(let i=2;i<=N;i++) if(!C[i]){
  P.push(i);
  if(i*i<=N) for(let j=i*i;j<=N;j+=i) C[j]=1;
}
function push(a,L,h){
  let v=a[0]; a[0]=h;
  for(let i=1;i<=L;i++){ const x=a[i]; a[i]=Math.abs(a[i-1]-v); v=x; }
}
const D=16000, A=new Int32Array(P.length); A[0]=1;
let i=2,L=1,W=1;
for(const [start,c,end] of [[99991,8,294757],
                           [199999,32,401773],
                           [299993,8,506101]]){
  while(P[i]<start){
    ++i; push(A,L,(P[i]-P[i-1])/2);
    W=Math.abs(W-2*A[L++]); if(W!==1)throw Error('old wall');
  }
  if(P[i]!==start || P[i+D]!==end)throw Error('endpoint');
  const w=A.slice(0,L), B=new Int32Array(D);
  for(let j=1;j<=D;j++){
    push(B,j-1,(P[i+j]-P[i+j-1])/2);
    let z=B[j-1];
    if(j<=c){
      for(let k=0;k<L;k++)w[k]=z=Math.abs(w[k]-z);
      if(z>1)throw Error('collar wall');
    }else if(z>1)throw Error('opposite boundary');
  }
  if(w.some(x=>x>1))throw Error('left boundary');
}
```
