# The movable 30-wrap absolute bank needs at least 21 reads for two errors

The [pinned two-fault upgrade](https://github.com/eliottcassidy2000/math/blob/f5403bb3cb622db1ef1919bf926405bc1b3b39a8/research/collatz-30-wrap-absolute-two-fault-pinned-augmentation.md) uses 24 distinct physical products on one ten-scale plus-rail board. Remove the requirement to retain its old 15 cells. The movable optimum is between **21 and 24**, even though the lower bound allows an unlimited multiplicity of each realizable support and ignores square factorization. This is about absolute reconstruction in the parity-incidence model, not picking one hidden orbit.

## Shortening controls repeats

If r distinct query masks each occur on repetitions totaling t chosen positions, restrict the ten-bit input to the joint kernel of those r masks and delete the t positions. The restricted answer code keeps minimum distance at least five, has length n−t and dimension at least 10−r.

There is no binary linear code of length 15 and dimension at least 8, nor of length 14 and dimension at least 7, of minimum distance at least five. If distance is at least six, puncture one coordinate and apply the two-error sphere-packing bound. Otherwise take a weight-five codeword and delete its support. The residual code loses exactly one dimension, and any nonzero residual word has weight at least three: for an original representative and its translate by the weight-five word, their weights sum to five plus twice the residual weight. The resulting [10,≥7,≥3] or [9,≥6,≥3] code violates the one-error sphere-packing bound.

Suppose a 20-read bank works. The singleton differences with decimal masks 4, 32, 128 hit only four supports each. In particular, the groups for 4 and 128 are disjoint, so at least two masks repeat. Three different repeated masks would let us shorten six positions and obtain the forbidden length-14 code. A mask appearing three times, together with another repeated mask, would let us shorten five positions to the forbidden length-15 code. Thus there are exactly two doubles. The mask-4 and mask-32 groups must share one double, necessarily their sole intersection 36, since the mask-128 group is disjoint from both. Its double has four possibilities. All eleven supports in the three groups' union must appear at least once. Together with the two extra copies, that leaves seven distinct supports among the other nineteen. The exact check below rules them all out (201,552 choices). Fewer than 20 are covered by padding in the relaxed model.

## Replay

```js
const m=[15277353,29165865,36110121,18749481,15908649,19696425,27271977,42423081,22221609,49998633];
const mask=p=>m.reduce((acc,n,i)=>acc|((((p%n)^(p%(n+12)))&1)<<i),0);
const set=new Set();
for(const n of m)for(let j=1;j<=30;j++)
 for(let p=j*n;p<j*(n+12)&&p<31*m[0];p++)set.add(mask(p));
const A=[...set];
const pop=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);
 return ((x+(x>>>4)&0x0F0F0F0F)*0x01010101)>>>24};
const groups=[4,32,128].map(s=>A.filter(a=>pop(a&s)&1));
if(A.length!==30||JSON.stringify(groups)!=="[[5,4,36,260],[36,48,32,96],[386,144,208,128]]")
 throw Error("alphabet");
const Q=[...new Set(groups.flat())],avail=A.filter(x=>!Q.includes(x));
const bit=x=>1<<A.indexOf(x), S=Q.reduce((s,x)=>s|bit(x),0);
const H=Array.from({length:1023},(_,i)=>A.reduce((s,a,j)=>s|((pop(a&(i+1))&1)<<j),0));
let checked=0;
for(const b of groups[2]){
 const repeats=bit(36)|bit(b);
 const C=H.map(h=>[h&~S,5-pop(h&S)-pop(h&repeats)]).filter(q=>q[1]>0);
 function go(i,s,k){
  if(!k){checked++;if(C.every(([h,d])=>pop(h&s)>=d))throw Error("20 works");return;}
  for(let j=i;j<=avail.length-k;j++)go(j+1,s|bit(avail[j]),k-1);
 }
 go(0,0,7);
}
if(checked!==201552)throw Error("count");
```

The support sweep includes every nonzero report because a nonzero support must lie in at least one strip [jn,j(n+12)). A cell with zero mask cannot help. The remaining gap is whether an unpinned bank of 21, 22 or 23 physical products achieves distance five. No convergence inference follows.
