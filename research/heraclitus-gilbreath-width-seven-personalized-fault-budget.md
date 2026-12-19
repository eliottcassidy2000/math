# A trusted cone transcript cuts the noisy width-seven bank from six reads to three

Use the exact [width-seven fixed-bank model](https://github.com/eliottcassidy2000/abstract-structures/blob/550a35f2e408dba143d7c4823265e6792eab1ea7/abstract-concepts/gilbreath-width-seven-first-hit-fixed-second-bit-bank.md): consecutive odd primes starting above 7, ordinary gap cap 14, at most two gaps above 8. All cell parities and all adjacent comparison signs (including ties) are trusted. The goal is the first positive left-wall depth at which the half-gap triangle exceeds 1, or none. A new read is the second bit of one cell, with distinct physical cells. Unlike the fixed-bank problem, we allow the bank to depend on the trusted transcript. Feedback from new reads is allowed but unnecessary.

**Exact result.** For t wrong fresh bits and e flagged fresh erasures, the worst-case budget is **2t+e+1 if 2t+e≤6**. If 2t+e≥7, no bank, even adaptive and even allowed to exhaust the 28 cells, always suffices. In particular one lie costs exactly three reads, not six. With no lie one read suffices, not two.

## Why the stamp reduces to a binary hypothesis test

The wheel over 3,5,7 gives 10,146 admissible half-gap words and 10,070 distinct trusted transcripts. Exactly 34 transcripts contain different target depths. Each of those 34 has exactly two distinct pairs (second-bit tape, target depth). No transcript has three competing outcomes or a same-target nuisance pattern in one of these 34 ambiguous classes. Across the 34 pairs the minimum Hamming distance of the second-bit tapes is seven. The minimum occurs on actual prime words: the cap-14 words 3424563 and 3424561 occur at starts 11797553 and 3814703. They have identical trusted transcript and unequal target labels. The exact differing coordinates in row-major zero-based indexing are recovered in the replay.

For a known ambiguous transcript choose any 2t+e+1 separating positions. After removing at most e erasures, at least 2t+1 answers survive and at least t+1 vote for the correct hypothesis. If the transcript is unambiguous there is no query. Conversely, on the attested distance-seven pair, answer all uninformative queries truthfully. On distinguishing queries erase the first e (or all, if fewer are attempted), then alternate the two words' truthful bits. After at most 2t+e relevant queries both words remain feasible, each with at most t wrong bits and e erasures. This gives the adaptive lower bound and the impossibility above the distance-seven threshold. It has the same separating-coordinate logic as the [dark-circle calibrated-anchor mixed-fault budget](https://github.com/eliottcassidy2000/math/blob/d7a13e7204c72c18074b7f939f914033ad7e9480/research/cauchy-rounded-clock-calibrated-anchor-mixed-faults.md), but not its geometric distance bounds: here the decisive input is that the trusted arithmetic transcript leaves only two tapes.

## Replay

The wheel generator below is inherited from the fixed-bank census. The new checks count the competing tapes inside each transcript and verify the exact worst distance, rather than pooling masks across transcripts before bank selection.

```js

const groups=new Map(),seen=new Set(),masks=new Set();
function obs(row){
  let id='', z=0, bit=0, d=0, hit=-1;
  while(row.length){
    if(d&&hit<0&&row[0]>1)hit=d;
    for(const x of row){id+=x&1;z|=((x>>1)&1)<<bit++;}
    const a=row.slice(1).map((v,i)=>v-row[i]);
    id+=':'+a.map(x=>Math.sign(x)+1).join('')+';';
    row=a.map(Math.abs);d++;
  }
  return [id,z,hit];
}
function go(x,w,k){
  if(w.length===7){
    const t=w.join('');if(seen.has(t))return;seen.add(t);
    const [id,z,l]=obs(w),g=groups.get(id)||[];
    for(const [v,h] of g)if(h!==l)masks.add(z^v);
    g.push([z,l]);groups.set(id,g);return;
  }
  for(let h=1;h<=7;h++) {
    const j=k+ +(h>4),y=x+2*h;
    if(j<=2&&y%3&&y%5&&y%7)go(y,[...w,h],j);
  }
}
for(let x=1;x<105;x++)if(x%3&&x%5&&x%7)go(x,[],0);
function pc(x){let n=0;while(x){x&=x-1;n++;}return n;}
function good(bank,d,ms=masks){return [...ms].every(x=>pc(x&bank)>=d);}
if(seen.size!==10146||groups.size!==10070||masks.size!==11)throw Error('census');
if(!good(4194368,1)||!good(144736321,3))throw Error('upper');
function prime(n){for(let p=2;p*p<=n;p++)if(n%p===0)return false;return n>=2;}

let n=0, min=28;
for(const g0 of groups.values()){
 const g=g0.filter(([z,h],i)=>g0.findIndex(([a,b])=>a===z&&b===h)===i);
 if(new Set(g.map(x=>x[1])).size<=1)continue;
 if(g.length!==2)throw Error('extra tape');
 min=Math.min(min,pc(g[0][0]^g[1][0]));n++;
}
if(n!==34||min!==7)throw Error('ambiguous census');
function cert(p,s){
 if(!prime(p)||p<=7)throw Error('start');
 const w=Array.from(s,Number);
 for(const h of w){
  for(let j=1;j<2*h;j++)if(prime(p+j))throw Error('interloper');
  p+=2*h;if(!prime(p))throw Error('mark');
 }
 return obs(w);
}
const a=cert(11797553,'3424563'),b=cert(3814703,'3424561');
if(a[0]!==b[0]||a[2]===b[2]||pc(a[1]^b[1])!==7)throw Error('actual lower');
console.log({n,min,depths:[a[2],b[2]],cells:Array.from({length:28},(_,i)=>i).filter(i=>((a[1]^b[1])>>i)&1)});
```

The result does not bound the cost of learning the trusted transcript and does not extend to larger gap caps, where equal second-bit tapes with different first-entry labels are possible.

## Exact cap sweep, including mixed faults

The mixed-fault budget stays unchanged for **ordinary gap caps 10, 12, 14, 16**. At cap 8 the trusted transcript itself always determines the first-hit label. At cap 18, the minimum distance falls to zero, as witnessed by the [actual mod-4 collision](https://github.com/eliottcassidy2000/abstract-structures/blob/debc6c985fbab4ba2860a27804afa0c98552fd18/abstract-concepts/gilbreath-width-seven-transcript-bank-cap-18-break.md). This extends that one-lie cap sweep to the full lies/erasures tradeoff.

For the cap-10 lower bound, actual consecutive-prime windows beginning at 6591643 and 5706637 have half-gap words 2123451 and 2123453. The same trial-division routine verifies both. They have the same trusted transcript and their second bits differ at every cell on the right boundary, and nowhere else. This pair lies within every larger cap.

The counts of ambiguous transcripts at caps 8,10,12,14,16 are 0,20,28,34,69. At cap 16, *all* 23 minimum-distance pairs have the same exact difference mask, namely the seven right-boundary cells. To replay the cap sweep, change the upper bound on `h` to 4, 5, 6, 7, 8, 9; omit the cap-14-specific count and bank assertions; and loop over unlike-target pairs in each transcript. At caps 10–16 the minimum-distance mask is always decimal `220336192`. The cap-10 prime witness checks are `cert(6591643,"2123451")` and `cert(5706637,"2123453")`.
