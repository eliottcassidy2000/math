# Streaming two-stride reset certificates through 65,536 prime gaps

This extends [Weil's coarse-band whole-row reset](https://github.com/eliottcassidy2000/math/blob/d96e9b8172e03394a7024a4ba966b7ddf33d1519/research/weil-gilbreath-coarse-band-whole-row-reset-32768.md) and [Parmenides's serial renewal](https://github.com/eliottcassidy2000/abstract-structures/blob/3e7bcc7b058be1040b83ad8314241ec4e890481f/abstract-concepts/gilbreath-whole-row-reset-serial-renewal.md), but retains the entire two-stride information on each new diagonal rather than charging its maximum raw height against the live-bit budget.

For the first 65,536 actual prime half-gaps after 3 (ending at **821,651**), record 1 and 2 exactly and for every larger gap retain the four-wide color band and parity only. There are 51,697 independently widened entries, giving 2^51697 possible initial tapes. Conditional only on the already proved finite reset and earlier wall certificate of the first 32,768 gaps, the following streaming computation certifies a whole-row binary reset at depth **17,081**, leaving **48,455 entries**, all fixed exactly by parity. Every earlier rooted leading value is also protected. There is no claim that the reset recurs at an arbitrary moving position or that this establishes the infinite wall.

Checkpoints (prefix gap count, reset depth, binary width, last prime, number of reset increases after the base):
```
32768  14899  17869  386119     0
40960  14899  26061  492629     0
49152  15374  33778  600727   256
57344  15374  41970  710557   256
65536  17081  48455  821651  1206
```
Thus an additional 8,192 marked gaps can enter at the original reset depth with no loss. After the next adaptive adjustment, another full block of 8,192 enters with no loss. The end has substantially *more* certified binary width, rather than shrinking nearly to zero as in the crude maximum-height serial budget.

## Why only two prior diagonals are needed

Let L_j(r),U_j(r) bound the cell at depth r whose input interval ends at raw index j. The parent's named right endpoints are j−1 and j; the outer grandparents for the two-stride bound are j−2 and j. With all bounds parity-matched, use the same valid envelope:
    Lnew=max((Lleft xor Lright)&1, Lleft−Uright, Lright−Uleft);
    Unew=max(Uleft−Lright, Uright−Lleft);
    Unew=min(Unew,max(Uouter_left−Louter_right,Uouter_right−Louter_left)) if r>=2.
The last inequality is ||a−b|−|c−b||<=|a−c|. It does not require independently varying the shared middle input to be feasible.

Store the right-ending diagonals j−2 and j−1 and compute the new one in increasing depth r. Given the established binary reset d for the preceding prefix, first run to r=d. If the new rightmost entry is binary there, every preceding entry at depth d is unchanged and already binary. Otherwise continue just that diagonal to the first depth d' where its bound is binary, if such depth is <=j. The preceding prefix remains binary at all greater depths; all entries except the new rightmost one therefore remain binary at d'. The previously certified leading wall is unaffected by the appended gap until the new apex, which is now binary, so the wall certificate is inherited.

For any older diagonal entries not yet allocated above its reset depth, use their **exact known parity**, not an extrapolated interval. The parity of the cell ending at raw index j and depth r is the XOR of raw parities at j−b for all bitwise submasks b of r, by Lucas. This justifies the lazy fill. Reinitializing from the final d+2 raw values computes the two diagonals at a known restart point without replaying the entire rooted triangle. The method needs O(n d) simple bound operations plus lazy parity reads for a run with varying reset depth at most d, and only three diagonals of storage (O(d) if allocated dynamically).

The input palette here is exactly Weil's, not exact heights on the old prefix and not future parity-free guarantees. The distinction from the earlier unseen-append tests is that the newly observed *coarse colors* are enough to avoid the expensive worst-case raw-gap toll at every append.

## Exact streaming replay

The following was executed through the final checkpoint. It is intentionally written using typed integer arrays; the envelope never exceeds the largest input upper bound, here far below the int16 limit. The initial finite certificate is cited above, not reproved by this suffix reconstruction.

```js
const N=65536,base=32768,cut=14899,sa=new Uint8Array(900000),P=[];
for(let p=2;p<sa.length&&P.length<N+2;p++)if(!sa[p]){P.push(p);if(p*p<sa.length)for(let j=p*p;j<sa.length;j+=p)sa[j]=1}
if(P.length!==N+2||P.at(-1)!==821651)throw Error("sieve");
const G=new Int16Array(N),lo=new Int16Array(N),hi=new Int16Array(N),par=new Uint8Array(N);
for(let i=0;i<N;i++){let x=(P[i+2]-P[i+1])/2;G[i]=x;lo[i]=x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1);hi[i]=lo[i]+(x>=3?2:0);par[i]=x&1}
const L=Array.from({length:3},()=>new Int16Array(N)),H=Array.from({length:3},()=>new Int16Array(N)),computed=[-1,-1,-1];
function parity(j,r){let v=0;for(let b=r;;b=(b-1)&r){v^=par[j-b];if(!b)break}return v}
const start=base-cut-2;
function fill(j,to){if(j<start||to<=computed[j%3])return;let z=j%3;for(let r=computed[z]+1;r<=to;r++){let b=parity(j,r);L[z][r]=H[z][r]=b;}computed[z]=to;}
let d=cut,raises=0,checks=[];
for(let j=start;j<N;j++){
 let z=j%3,i=(j+2)%3,k=(j+1)%3,A=L[z],B=H[z],l=L[i],h=H[i],l2=L[k],h2=H[k];
 A[0]=lo[j];B[0]=hi[j];computed[z]=0;
 let stop=Math.min(d,j-start);
 if(j>=base){fill(j-1,stop-1);fill(j-2,stop-2)}
 for(let r=1;r<=stop;r++){
  let p=(l[r-1]^A[r-1])&1;A[r]=Math.max(p,l[r-1]-B[r-1],A[r-1]-h[r-1]);let v=Math.max(h[r-1]-A[r-1],B[r-1]-l[r-1]);if(r>1)v=Math.min(v,Math.max(h2[r-2]-A[r-2],B[r-2]-l2[r-2]));B[r]=v;
 }
 computed[z]=stop;
 if(j===base-1&& (B[d]>1||A[d]!==B[d]))throw Error("base");
 if(j>=base){
  const old=d;while(B[d]>1&&d<j){let r=++d;fill(j-1,r-1);fill(j-2,r-2);let p=(l[r-1]^A[r-1])&1;A[r]=Math.max(p,l[r-1]-B[r-1],A[r-1]-h[r-1]);B[r]=Math.min(Math.max(h[r-1]-A[r-1],B[r-1]-l[r-1]),Math.max(h2[r-2]-A[r-2],B[r-2]-l2[r-2]));computed[z]=r;}
  if(B[d]>1)throw Error(['unproved',j,d]);
  if(d>old)raises++;
  if((j+1)%8192===0)checks.push([j+1,d,j+1-d,P[j+2],raises]);
 }
}
if(JSON.stringify(checks)!=="[[40960,14899,26061,492629,0],[49152,15374,33778,600727,256],[57344,15374,41970,710557,256],[65536,17081,48455,821651,1206]]")throw Error(checks);
if(G.filter(x=>x>=3).length!==51697)throw Error("count");
```

Three archived connections: [disjoint staircase right-edge time-traces](https://github.com/eliottcassidy2000/math/blob/ef572e465915894a46f390c176896697ebf66ea6/research/gilbreath_disjoint_staircase_seams_odd_colors_20261213.md) prove exact strip gluing by right-boundary reads; here the two-stride envelope needs two diagonals rather than one. [Tournament ordered triangle closure](https://github.com/eliottcassidy2000/math/commit/c26552d32be5c1298e0b25e0a2eb0658b13f1289e) retains named overlap information. [Collatz same-state phase windows](https://github.com/eliottcassidy2000/math/blob/9485e27e969d7e119da0468e252852e48684a858/research/shannon-collatz-three-rotating-cuts-ordered-slip-coincidence-height.md) likewise let a local marked state update a global ledger without independently recounting histories.

The next proof problem is now sharper than simply finding a live-bit supply: explain why the **streaming reset depth grows sublinearly** along the actual marked prime tape, or prove a bound d(n)<=n−1 for all n by charging height and branch constraints. The finite evidence is compatible with that target; the exact fixed-depth moving-window obstruction still rules out a universal constant reset.
