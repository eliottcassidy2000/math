# Fifteen literal Collatz reads recover ten absolute bits in 30 wraps

In the parity-incidence model, use these ten actual distance-12 merger pairs on the plus rail. The smaller orders are (m_i) below, and the larger ones are (m_i+12). Each row is one multiplication-table cell; the ten-bit mask lists exactly the scales at which switching from the smaller table to the larger changes its parity. For an arbitrary subset of switched scales the model reports its dot product with this mask modulo 2. This is not a claim that one Collatz orbit switches multiple scales: the literal facts are the incidence masks, with linear superposition used only in the code.

This code has fifteen reads, minimum distance three, and distinguishes complements. It uses three triple supports AND two singleton supports, not three triple replacements of Petersen edges. The latter pattern is not needed to make the 30-wrap construction work. The factors in each row are at most 21,721, and the products are below (31m_0). Thus the same-wrap budget that failed for literal Petersen gives one-error absolute recovery on these ten sites.

For this exact ten-order board and 30-wrap cap, **fourteen reads cannot work even when distinct physical products repeat a support**. Indeed, a binary linear [14,10,3] code has a four-row parity-check matrix whose 14 columns must be distinct and nonzero. They are all but one of the 15 nonzero vectors of F₂⁴. Every nonzero dual word therefore has weight 7 or 8. Two identical query masks would put a weight-two word in the dual, an impossibility; a zero query would give weight one. Thus a 14-read bank must use distinct nonzero supports, and the replay below exhausts all those. Fewer than 14 reads are impossible by the sphere-packing bound (2¹⁰(n+1) ≤ 2ⁿ). This is an optimum on the given board, not across all boards.

The support sweep is the same operation as in [the pure-edge exclusion](https://github.com/eliottcassidy2000/math/blob/a9ba8957ee08017ea4ec5b79aad9880b48dec6c1/research/collatz-petersen-third-strip-exclusion-through-32.md), but does not throw away the odd supports. [The abstract Petersen repair](https://github.com/eliottcassidy2000/math/blob/db23b5a4b783073ff5a85863a3a7bb05a31d55b8/research/petersen-three-triple-checks-preserve-distance-and-orient.md) motivates using odd masks. Here the physical offsets give a different bank. The exact distance histogram (excluding the zero word) is `{"3":19,"4":46,"5":79,"6":157,"7":222,"8":197,"9":142,"10":98,"11":47,"12":12,"13":3,"14":1}`.

A single root parameter suffices. Set (M=297+1536(266+242t)), (t=40), and use the rational template from the pure-edge exclusion. Each selected product is in a fixed strip-offset atom and extends as an integer affine function of (t), by adding the slope times the change in (M). The strip memberships persist for all sufficiently large (t). [The CRT product-lift lemma](https://github.com/eliottcassidy2000/math/blob/0d051b388c1fe12d23d4bf87ffeccb24913f17c8/research/collatz-literal-strip-bank-crt-product-lift.md) then provides simultaneous cells for an infinite subfamily, with its stated aperture bound, not a uniform square-root aperture.

## Replay

```js
const m=[15277353,29165865,36110121,18749481,15908649,19696425,27271977,42423081,22221609,49998633];
const Q=[[3661,4173,1],[19379,20497,5],[20224,20396,9],[15927,16481,10],[17843,19615,530],[21484,21721,386],[14504,14938,36],[16996,16997,260],[17162,17480,72],[16862,17791,584],[11227,11336,144],[20242,20434,48],[18710,18949,96],[4643,9137,128],[14102,14182,768]];
const par=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1};
const pop=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return ((x+(x>>>4)&0x0F0F0F0F)*0x01010101)>>>24};
const mask=p=>m.reduce((acc,n,i)=>acc|((((p%n)^(p%(n+12)))&1)<<i),0);
for(const [a,b,s] of Q) if(a>21721||b>21721||a*b>=31*m[0]||mask(a*b)!==s)throw Error('cell');
const diffs=Array.from({length:1023},(_,i)=>i+1);
if(Math.min(...diffs.map(v=>Q.reduce((w,[,,s])=>w+par(v&s),0)))!==3)throw Error('distance');
const B=new Set();
for(const n of m)for(let j=1;j<=30;j++)for(let p=j*n;p<j*(n+12)&&p<31*m[0];p++)B.add(mask(p));
const A=[...B];
if(A.length!==30||B.has(0))throw Error('support count');
const C=diffs.map(v=>A.reduce((w,s,j)=>w|(par(v&s)<<j),0));
function feasible(s,l){
 if(pop(s)>14)return false;
 let best=Infinity,B=0;
 for(let h of C){
  const need=3-pop(s&h);
  if(need<=0)continue;
  const rem=h&l,n=pop(rem);
  if(n<need)return false;
  if(n===need)return feasible(s|rem,l^rem);
  if(n/need<best){best=n/need;B=rem;}
 }
 if(!B)return true;
 const f=B&-B;
 return feasible(s|f,l^f)||feasible(s,l^f);
}
if(feasible(0,(1<<30)-1))throw Error('fourteen would suffice');
```
