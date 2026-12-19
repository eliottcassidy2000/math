# Overlapping prime omissions: matching both parents is not a merger

Start the half-gap edge at prime 3. An edge A is stored shallowest first. On appending half-gap h let B[0]=h and B[i+1]=|B[i]−A[i]|. The two *named parents* of the new apex are the previous apex A[-1] and the new edge's penultimate height B[-2]. Compare two equal-length blocks of contiguous omissions with nonempty overlap and different starts, at an actual prime such that its immediately preceding actual prime is retained by both histories. Compare the hot histories strictly before the endpoint, recording the prime and height of every apex >1.

* Earliest matching pair of named parents with genuinely different heat histories: at 29, omit {11,13} versus {13,17}. Both parent pairs are (1,0). The former was hot at 17 and 19 (height 4 both times); the latter was never hot. The new edges are (3,1,0,3,0,1) and (3,1,1,1,0,1). The apex splits again at the very next prime, 31 (1 versus 0).
* Earliest **whole-edge** merger under the same conditions: at 37, omit {11,13,17} versus {13,17,19}. Both parent pairs are (2,1); both new edges are (3,2,0,1,1,1,1). The hot histories are [(19,5),(23,4),(29,2),(31,2)] and [(23,2),(31,2)]. Every common continuation now agrees.
* In the first example no later common continuation can give a whole merger. The parity edges already differ; a common appended half-gap gives B[i+1] ≡ B[i]+A[i] mod 2, so the old parity edge is recoverable from the new one. This is stronger than just seeing another apex split.

The 80 eligible comparisons through 37 are exhausted by the replay below. For each common endpoint j, the later omission starts at t and covers indices t through t+k−1. The shared predecessor condition is exactly t+k<j. Starting at 3 fixes s≥1, and overlapping unequal starts give s<t<s+k. No guess of an upper bound on the block size is needed because the endpoint bounds it. The middle match, at 31, is not a full merger.

```js
const p=[];
for(let x=3;x<=37;x+=2) if(!p.some(q=>q*q<=x&&x%q===0)) p.push(x);
function push(A,h){const B=[h];for(const a of A){h=Math.abs(h-a);B.push(h)}return B}
let rows=[],n=0;
for(let j=3;j<p.length;j++)for(let k=2;k<j;k++)
for(let s=1;s+k<=j;s++)for(let t=s+1;t<s+k&&t+k<j;t++){
 n++;
 function replay(start){
  let A=[],old=[],last=3,hot=[];
  for(let i=1;i<=j;i++)if(i<start||i>=start+k){
   old=A;A=push(A,(p[i]-last)/2);last=p[i];
   if(i<j&&A.at(-1)>1) hot.push([last,A.at(-1)]);
  }
  return {A,old,hot};
 }
 const x=replay(s),y=replay(t);
 if(x.old.at(-1)===y.old.at(-1)&&x.A.at(-2)===y.A.at(-2)
 &&JSON.stringify(x.hot)!==JSON.stringify(y.hot))
 rows.push([p[j],k,p.slice(s,s+k),p.slice(t,t+k),x.A.join()==y.A.join()]);
}
if(n!==80||JSON.stringify(rows)!==
 '[[29,2,[11,13],[13,17],false],[31,4,[5,7,11,13],[11,13,17,19],false],[37,3,[11,13,17],[13,17,19],true]]')
 throw Error(JSON.stringify({n,rows}));
```

This is the same-address distinction from the [atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md): matched coordinates are not matched states. The [local/global](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) distinction is realized by the invertible binary update, and [exact versus partial readout](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) by two exact heights that nevertheless leave a detectable hidden bit. This extends the [period-k omission criterion](https://github.com/eliottcassidy2000/math/blob/f28dfc29511d65c4d1da0cf9706dcc0fad304600/research/weil-gilbreath-block-omission-parity-periods-and-two-edit-mergers.md) to the boundary parent test; it is not a prime-2 guard for unedited primes.
