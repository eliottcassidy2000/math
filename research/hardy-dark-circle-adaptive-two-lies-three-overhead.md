# Two lies cost at most three above the truthful lower bound

Use the [two differently ordered cycles and their cross matching](https://github.com/eliottcassidy2000/math/blob/3c371fccb092240b5559036420aa762950537c00/research/dark-circle-adaptive-two-error-constant-overhead.md) as the fixed first batch of extra comparisons after a clean anchor. Keep the candidate's **remaining lie allowance**, not merely the list of candidate words. The resulting no-reread adaptive bound is
```
ceil(3r/2) ≤ D(r) ≤ ceil(3r/2)+3,   for all r≥14.
```
The additive constant is optimal *after this specific first batch*. It is not claimed optimal over all adaptive protocols.

The cited graph has only singleton cuts of size three and adjacent-pair cuts of size four. It has no triangles or quadrangles: its internal cycles each have length at least seven, and a mixed 4-cycle would require a pair adjacent in both cyclic orders, excluded by the stride choice.

## Even r: at most three more reads

Enumerate possible bit words at distance at most two from the first-batch transcript. A zero-distance candidate is unique. Otherwise:

* **A candidate at distance one.** Its erroneous edge uv is known and the only other candidates flip u or v. Both alternatives are at distance two, not one. Relative to the first candidate, their flip indicators are (0,0), (1,0), (0,1), with remaining lie budgets respectively 1,0,0. Read each indicator once by comparing its vertex to a known common label via a fresh pair. Report 00 forces the first candidate; 11 is impossible. Report 10 or 01 leaves two candidates, both with no lie remaining, and a fresh repeat of that indicator to a *different reference label* decides. The physical pair itself is never repeated.

* **All candidates at distance two.** No lie remains. Fix one candidate with erroneous edges E. Any alternative flips an adjacent pair whose 4-cut contains both edges in E. If E is disjoint, that pair must be a cross edge between the two endpoint sets. There is at most one such cross edge: two sharing an endpoint form a triangle with one edge of E, while two disjoint ones form a quadrangle with E. If E is incident at u, the flipped pair must be u plus its unique third neighbor, or the two outer endpoints of E. The latter would force a triangle. Thus at most one alternative survives. The complement of the cubic graph is connected; an extra pair crossing the two candidates' disagreement cut is therefore available and fresh.

To see that three extra reads are sometimes needed after this batch, take a one-error initial transcript. Both distance-two alternatives exist (flip either endpoint of its erroneous edge). The edge uv is already used, so a fresh question is either constant across the three candidates or tests one indicator. If the first test says zero, the base candidate and the other alternative remain; the base still has one lie. One remaining question cannot distinguish them against that lie.

## Odd r: at most five extra reads after the even batch

Run the same first batch on r−1 labels. At initial distance zero the even part is known, and five fresh comparisons from the last label majority-decode it. In the distance-one branch, if the first two indicator reads give 00, at most one lie remains, so three probes of the last label suffice. For 10 or 01, use the third resolving probe; then all lies are spent and one comparison fixes the last label. The distance-two branch likewise needs at most one resolving probe and one final comparison. Hence the worst overhead above 3(r−1)/2 is five, which is exactly three above ceil(3r/2). Five extra probes are necessary in the zero-distance branch of this fixed first batch by the binary two-error distance bound on the unseen last bit.

This uses the clean-anchor side-bit model and exact answers with up to two corruptions. It does not address arbitrary small numerical errors or faults on the anchor itself.

## Replay

Enumerates 24,928 initial fault patterns for the cubic banks at every even r from 14 through 50. By XOR translation of all transcripts one may take the true word to be zero; the only candidate difference words come from the small cuts already proved.
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const W=(n)=>{let k=n/2,s=2;while(gcd(k,s)!==1)s++;
const E=[];for(let i=0;i<k;i++)E.push([i,(i+1)%k],[k+i,k+(i+s)%k],[i,k+i]);return E;};
let checks=0,cases=Array(3).fill(0);
for(let r=14;r<=50;r+=2){
 const E=W(r),S=[[],...Array.from({length:r},(_,i)=>[i]),...E];
 const tags=S.map(A=>{let x=0n;for(let j=0;j<E.length;j++){
 if(+A.includes(E[j][0])!==+A.includes(E[j][1]))x|=1n<<BigInt(j);
 }return x;});
 let a=[0n];for(let i=0;i<E.length;i++){const b=1n<<BigInt(i);a.push(b);for(let j=0;j<i;j++)a.push(b|(1n<<BigInt(j)));}
 function pop(x){let n=0;while(x&&n<3){x&=x-1n;n++;}return n;}
 for(const z of a){
  const q=tags.map(x=>pop(x^z)).filter(d=>d<=2),v=Math.min(...q);
  if(v===0&&q.length!==1||v===1&&q.join().split(",").sort().join()!=="1,2,2"||v===2&&q.length>2)
  throw Error(JSON.stringify({r,q,z:z.toString()}));
  cases[v]++;checks++;
 }
}
console.log({checks,cases});
```
