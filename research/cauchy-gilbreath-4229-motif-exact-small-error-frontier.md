# Exact prime-tuple admissibility frontier for imperfect 4229 repeats

Compare literal consecutive-gap words against repetitions of (2,10,2,10,6), allowing any starting rotation. For zero through three individual mismatches, the exact maximum lengths under **prime-tuple admissibility** are:
```
gap alphabet          B=0   B=1   B=2   B=3
all even gaps ≤14       14    17    22    24
only {2,6,10,14}         14    17    19    21
admissible words at the maxima:
all even                1     3     1     8
only cap-seven odd      1     2     1     3
```
Counts are of (starting rotation, literal gap word), not of admissible start residues. The rows are unconditional upper bounds for corresponding actual consecutive prime windows beginning above 23, but only the residue-admissibility optimization is sharp. This extends [Gauss's exact rotation caps and phase bound](https://github.com/eliottcassidy2000/math/blob/66cace4b6198bde0638cb115e2184f53aa0a403d/research/gauss-gilbreath-literal-motif-rotation-cap-and-reset.md) and [Euclid's aligned block obstruction](https://github.com/eliottcassidy2000/math/blob/b3509d39a666f207369200c491e062701dfadc43/research/euclid-gilbreath-literal-repeat-wheel-runs.md#a-cross-block-obstruction-3-in-5-rather-than-2-in-3), without replacing either model by a parity tape.

## Exact proof by bounded mismatch recursion

At each step retain the template phase, number of errors left, integer span, and one bit mask of occupied offsets for each prime ≤23. Initialize all masks at {0}, charge one mismatch if the added gap differs from the template at that phase, and insert the new total offset into every mask. A full mask is a permanent obstruction and prunes that branch. All gaps even means 2 cannot be full. This counts all words, because each step tries every allowed gap and rejects only an explicit obstruction or excess error. For each proposed length L in the table the replay finds the stated number of survivors. For length L+1 it finds zero. Every longer word would have a surviving prefix of length L+1, so these are upper bounds. Every survivor of length at most 24 has at most 25 offsets, so no prime beyond 23 can obstruct. This proves sharpness on the infinite set of prime-tuple admissibility constraints; it does not establish actual occurrences or exclude intermediate primes under Dickson.

Concrete two-error maximizer for all even gaps (starting phase one, zero-indexed):
```
10,2,10,6,2,10,2,10,6,2,10,2,10,6,8,10,14,10,6,2,10,2
```
Its span is 150. This maximizer uses gap 8, which is excluded from the narrower alphabet. For the narrower three-error class, merely checking through 17 allows length 22; prime 19 eliminates it. Thus bounded errors do not simply restart the old rotation clock.

Independent forward-wheel cross-check: for primes ≤13 the unrestricted even cap-14 wheel has longest path 423 gaps when mismatches are not penalized; the narrower wheel has 118. Both are finite because a gap greater than 14 between consecutive wheel units cuts the cycle. For the first four budgets the forward-wheel maxima were 14,17,22,25 and 14,17,19,22 respectively. At primes ≤19 they drop to the final lengths above, and the mask recursion with 23 confirms they are fully admissible.

## Actual primes

An ordinary odd sieve followed by a five-alignment sliding mismatch count over consecutive primes from 17 through 10,000,000 gives lengths 10,11,12,14 for the four budgets, in both alphabets; witnesses start at 4229,4219,4217,4201 respectively and all end at 4289. The scan finds no actual 14-gap clean word in this range. The displayed actual length 14 is a three-error window, not the clean wheel extremizer.

## Reusable archive moves

- [Mixed circular wheels](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/mixed-wheel-circular-window-decoding.md): separate residue tests need a *common* literal difference. Here one transition updates all prime masks using the same integer gap.
- [Cap-seven named 14 decoder](https://github.com/eliottcassidy2000/math/blob/967f692c0aabfaab5e1620825c74d2c4869bf0ba/research/weil-gilbreath-cap-seven-14-mark-synchronized-gap-decoder.md): the ambiguity depends on the marks retained. In the odd alphabet every half-gap is odd, so raw half-gap mod 2 cannot distinguish the competing paths.
- [Near-full parity chain](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/near-full-parity-chain-criterion.md): one missing comparison does not reset the finite state. The phase plus masks is the exact state retained here, while the geometric chain argument itself is not used. Like the retained-anchor repair, the first failure has a named location; unlike that repair its residual marks obey prime divisibility.

The missing implication for Gilbreath is unchanged: these bounds control one fixed template's integer language, not all words whose iterated differences reach the prime-2 wall. Nor does the ability to tolerate mismatch imply an integer wall estimate.

## Replay

```js
function prefixes(H,B,N){
 const D=[2,10,2,10,6],P=[3,5,7,11,13,17,19,23],mask=P.map(p=>(1<<p)-1),W=[];
 let count=0, best=null;
 function f(u,r,b,A,phase) {
  if(W.length===N){count++;if(best===null){best={W:[...W],phase,span:u,counts:A.map((x,i)=>P[i]-x.toString(2).replaceAll("0","").length)};}return;}
  for(const h of H){
   const c=(h!==D[r])?1:0;if(c>b)continue;
   const v=u+h,Z=[];let good=true;
   for(let i=0;i<P.length;i++){Z[i]=A[i]|(1<<(v%P[i]));if(Z[i]===mask[i]){good=false;break;}}
   if(good){W.push(h);f(v,(r+1)%5,b-c,Z,phase);W.pop();}
  }
 }
 for(let a=0;a<5;a++)f(0,a,B,P.map(()=>1),a);
 return {count,best};
}

const A=[2,4,6,8,10,12,14],J=[2,6,10,14];
for (const [H,L,C] of [[A,[14,17,22,24],[1,3,1,8]],[J,[14,17,19,21],[1,2,1,3]]]) {
 for(let b=0;b<4;b++){
  const r=prefixes(H,b,L[b]);
  if(r.count!==C[b] || prefixes(H,b,L[b]+1).count)throw Error([H,b,L[b]]);
  console.log(H,b,L[b],r);
 }
}
function actual(X,A){
 const D=[2,10,2,10,6], S=new Uint8Array(Math.ceil((X+1)/2));
 for(let p=3;p*p<=X;p+=2)if(!S[p>>1])for(let j=p*p;j<=X;j+=2*p)S[j>>1]=1;
 const P=[];for(let p=17;p<=X;p+=2)if(!S[p>>1])P.push(p);
 let W=Array.from({length:5},()=>[]),beg=0,out=Array.from({length:4},()=>[0]);
 for(let i=0;i+1<P.length;i++){
  const g=P[i+1]-P[i];if(!A.includes(g)){beg=i+1;W=Array.from({length:5},()=>[]);continue;}
  for(let a=0;a<5;a++){
   if(g!==D[(i+a)%5]){W[a].push(i);if(W[a].length>4)W[a].shift();}
   for(let b=0;b<4;b++){
    const j=W[a].length>b?W[a][W[a].length-1-b]+1:beg;
    const L=i-j+1;
    if(L>out[b][0])out[b]=[L,P[j],P[i+1],(j+a)%5];
   }
  }
 }
 return out;
}
for(const H of [[2,4,6,8,10,12,14],[2,6,10,14]])console.log(actual(10000000,H));
```
