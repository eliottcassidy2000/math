# Exact cross-triple loss staircase on the 20-word row155 language

This closes the [two named pair problem](https://github.com/eliottcassidy2000/math/blob/8f76dbb82d94fbb954aa6bae219c7af81ded1611/research/euclid-gilbreath-row155-two-named-budget-saturation.md) when the two weak pairs come from opposite anchored triples. Hold the other 188 pairs at 3030; let s be the smaller of the two allowed losses. The minimum number of retained distinct balanced reads is 6004 minus
```
22+s                  for 0 <= s <= 92,
68+floor(s/2)         for 93 <= s <= 131,
133                   for s=132 or 133,
134                   for s>=134.
```
Thus the original 92 extra deletions extend to **112** after trading back the free cuts. The last saving requires two more units of allowance than the basic floor would suggest.

**Upper bounds.** As before every admissible deletion is weak-support zero or has exactly the two named hits. The twelve 3097 guards split the two-hit columns into complementary six-hit types. Twenty-one of the 22 free deletions hit all twelve guards and one hits none. This gives at most 22+s and at most 68+floor(s/2) deletions, by balancing two complementary guard capacities or using the previous exact guard bound.

Now use the eight other 3097 guards (between the A quartet and the two anchors). Every admissible deletion hits at least four of these eight; the contribution is exactly four for every two-hit mask. Of the 22 free masks, only six hit four, and these six hit all twelve guards above. The other sixteen hit all eight. The sum of eight capacities is 8*67, hence at most 134 deletions. To reach 134 every free deletion would have to be among those six. But choose one guard of each type in the twelve-guard test. Every two-hit mask hits one of those two guards, and each of the six free masks hits both. Thus if 134 deletions include F free ones, the two guards together lose 134+F, forcing F=0. Accordingly 134 deletions are impossible for s=132,133.

**Physical witnesses.** The cap-134 witness consists of 67 two-mask packets {m,m XOR 15151}; both entries hit the two named weak pairs. Beginning at this witness, remove two specified packets and add three free masks. This saves 133 deletions using just 130 units of both allowances. Then replace one packet by one previously unused free mask at each step. This supplies the exact staircase down to s=92; subsets supply smaller s. The following verifier checks all guards, not just the two bottleneck layers.

```js
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const W=[[8,6],[8,18],[8,19],[0,10],[0,13],[0,14]];
const L=[18893,19175,17349,17134,23266,22727,22986,20937,23521,22733,18923,18638,17379,20935,19141,19147,19430,19398,21193,19139,22729,19145,21187,20971,19179,19173,22725,20933,23012,20973,23276,22755,20931,23240,22761,21229,18670,16878,19400,17381,21476,21452,22759,23234,21227,21219,20939,18921,20718,21442,23268,23236,21448,23014,22982,20941,20969,21197,20965,22980,21189,22984,17351,22978,19402,23010,19432];
const remove=[19432,18893,19175,17349,17134,23266,22727,22986,20937,23521,22733,18923,18638,17379,20935,19141,19147,19430,19398,21193,19139];
const F=[15119,15143,15145,2863,4911,6447,6703,6958,9007,10543,10799,11054,12591,12847,13102,14383,14638,14894,15139,15141,15147,15149];
function bit(x){let z=0;for(;x;x&=x-1)z^=1;return z}
const B=Array.from({length:32768},(_,m)=>m).filter(m=>C.reduce((s,x)=>s+bit(m&x),0)===10);
const legal=new Set(B);
const sig=m=>W.reduce((a,[i,j],k)=>a+(bit(m&(C[i]^C[j]))<<k),0);
const A=[],H=[];
for(let i=0;i<20;i++)for(let j=0;j<i;j++){
  const d=C[i]^C[j],s=B.reduce((a,m)=>a+bit(m&d),0)-3030;
  if(s>0)A.push([d,s]);
}
if(A.length!==184)throw Error("nonweak guards");
const al=B.filter(m=>sig(m)===0||sig(m)===9);
const free=B.filter(m=>sig(m)===0);
const G=A.filter(([d,s])=>s===67 && free.reduce((a,m)=>a+bit(m&d),0)===19).map(([d])=>d);
const J=A.filter(([d,s])=>s===67 && free.reduce((a,m)=>a+bit(m&d),0)===21).map(([d])=>d);
if(G.length!==8||J.length!==12)throw Error("guards");
for(let m of al){
  let h=G.reduce((s,d)=>s+bit(m&d),0);
  if(h<4||sig(m)===9&&h!==4||sig(m)===0&&h===4&&J.some(d=>!bit(m&d)))throw Error("score");
}
const T=al.filter(m=>sig(m)===9);
if(!J.some(d=>J.some(e=>T.every(m=>bit(m&d)+bit(m&e)===1))))throw Error("pair");
function check(P,Z,n){
  const R=P.flatMap(m=>[m,m^15151]).concat(Z);
  if(R.length!==n||new Set(R).size!==n||R.some(m=>!legal.has(m))||P.some(m=>sig(m)!==9||sig(m^15151)!==9)||Z.some(m=>sig(m)!==0))throw Error("bank");
  for(const [d,s] of A)if(R.reduce((a,m)=>a+bit(m&d),0)>s)throw Error("guard");
}
check(L,[],134);
for(let j=0;j<=19;j++)check(L.filter(m=>!remove.slice(0,j+2).includes(m)),F.slice(0,j+3),133-j);
```
Source word symmetries carry this example to every choice of two weak pairs in opposite triples. This is finite error-tolerant readout, not an assertion of Gilbreath renewal.
