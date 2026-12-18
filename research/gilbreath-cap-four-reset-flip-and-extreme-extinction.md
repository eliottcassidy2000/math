# Arbitrary-height first contacts and the cap-four odd-path decoder

The [cap-three odd-head rule](https://github.com/eliottcassidy2000/math/blob/1d00227d09f888f2cb3998b172ca8080ba114533/research/gilbreath-cap-three-odd-head-first-crossing.md) is the special case of a local first-contact test with **no height cap**. It pairs with a new two-state decoder at cap four.

Let D be adjacent absolute difference on a finite nonnegative integer row, and call the wall safe while all left entries are 0 or 1. An all-zero row is safe. Otherwise the first nonzero at position j walks to the wall unchanged, so it must be 1. At every later row whose wall parity is odd, let r be the length of its maximal odd head. Check both:
- every odd in that head is 1;
- if there is a first even after the head, it is 0 or 2.

The wall is safe if and only if these checks all pass. At the first failed head, let i be the first odd entry not equal to 1; it reaches the wall *as the discrepancy* at depth t+i, where t is the head's depth. If only the even boundary v fails, the new bad value is v−1 and reaches the wall at t+r. No later wall read is needed to establish the first failure.

**Proof.** Parity evolves by XOR. An odd head of length r followed by an even gives r−1 zero parity entries followed by 1 in the next row, so the next odd wall is exactly r folds away; if the row ends in the head, there is no later odd wall. When every odd is 1, the next row begins with r−1 actual zeros and then |1−v|, or is all zero. If some odd first differs at i>0, the derivative row begins with i−1 actual zeros then a positive even difference. A value immediately to the right of leading zeros moves left by one place per fold without change. Thus that value reaches the wall before the next odd window; i=0 is immediate. The same reasoning applies to |1−v| when all the odds passed. All earlier windows whose conditions hold are safe on their entire extent. This proves the exact first-failure assertion.

## At cap four, even siblings are a reset/flip register

At any odd cell in any row there is exactly one odd parent. If the odd parent is 1+2h and the even sibling is 2k, the next odd height is 1+2 max(h−k,k−h−1). Thus in a cap-four strip, the only possible odd heights are 1 and 3, and:
```
even sibling 0 : keep the odd high bit
even sibling 2 : reset the high bit to zero
even sibling 4 : flip the high bit
```
Along the named path to a queried odd head cell, retain only its initial high bit, the last reset if one occurred, and the parity of flips after it (or from the start if there was no reset). The result is precisely the cell's high bit. At cap three the flip disappears and one recovers the previous monotone death rule. Here the row (1,1,0,4) has no initial 3, but the depth-two row (1,3) fails at depth three. The rows (1,0,4) and (1,2,4) have identical parity and identical initial positions of 3 and 4, yet only the former fails. Keeping just the extreme marks misses the reset.

This proof decouples the Rule-90 choice of **which paths to read** from the integral rule for **which marks on those paths matter**. It offers a local target in the presence of [fixed-depth hot seams](https://github.com/eliottcassidy2000/math/blob/92dc75cd121351371a4de83ee0b1299143d1c072/research/littlewood-gilbreath-fixed-depth-short-interval-hot-seam.md): a high region is not itself a wall breach. This does not show that actual half-gaps guarantee the required local checks at arbitrarily large depths.

## Exact extinction time for any maximal height

The [earlier maximum-support lemma](https://github.com/eliottcassidy2000/math/commit/78a90718feafa83fc221f1397160ddc341a3cd1e) characterizes a single maximum apex. It gives a fast exact extinction clock as follows. If the row lies in [0,M], split its maximal {0,M} blocks and normalize each to a binary word. Compute the Pascal left-wall transform of each word. The first depth at which M is absent everywhere is one plus the largest nonzero wall index of these transforms, with answer zero if all are zero or no blocks occur. In particular it takes at most the longest maximal-extreme block length, and can be much sooner.

An apex of M forces its entire input cone's base to be in {0,M}: the parents are 0 and M; at each descent of the cone, a known M and the adjacent edge values in {0,M} force every parent to be extreme. Conversely, within a binary extreme block the operation is exactly XOR scaled by M. In each block the Pascal wall transform is invertible (coefficient of the last input in each depth is one), so the earliest zero row occurs immediately after its last nonzero wall index. This gives the formula and an O(n log n) algorithm with the binary submask transform. The middle heights are irrelevant for that height's extinction. This clock detects the loss of one height, not when all high values disappear as new maximal heights take over.

## Prime replay

Half-gap depth is counted starting at the half-gaps from 3, not at the raw prime row. On the finite prefix of 4,194,304 genuine half-gaps ending at 71,378,621, the first cap-four row is at depth 158, and the first cap-two row is at depth 160 (there is no intermediate cap-three-only row). Only one odd head intervenes, with seven odd entries and one even boundary. All seven paths avoid both resetting and flipping gates. The cap-two row starts with five zeros then 1. The shallow wall up to the cap-four handoff was verified directly.

| half-gaps | last prime | first cap four | first cap three | first cap two | odd heads | odd entries checked | first nonzero position at cap two |
|---:|---:|---:|---:|---:|---:|---:|---:|
|128|733|3|8|9|5|11|5|
|1024|8171|22|26|28|3|6|0|
|8192|84053|53|55|58|4|10|5|
|131072|1742563|104|106|108|3|4|1|
|524288|7754113|128|128|131|1|2|0|
|1048576|16290089|138|140|144|4|7|1|
|2097152|34136077|158|160|160|1|7|5|
|4194304|71378621|158|160|160|1|7|5|

The 97,655 small first-hit checks and 26,208 extinction checks are exact model computations. The prime replay certifies only finite prefixes. Nothing here asserts uniform depth or a proof for arbitrarily long prime prefixes.

### Model replay
```js
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
function direct(a){for(let t=0;a.length;t++,a=D(a))if(a[0]>1)return t;return -1;}
function firstHit(a){const j=a.findIndex(x=>x!==0);if(j<0)return -1;if(a[j]>1)return j;
 for(let t=0;a.length;t++,a=D(a)){if(!(a[0]&1))continue;let r=0;while(r<a.length&&(a[r]&1)){if(a[r]!==1)return t+r;r++;}if(r<a.length&&a[r]>2)return t+r;}return -1;}
const check=(v,m)=>{if(!v)throw Error(m);};
let checks=0;for(let n=1;n<=7;n++)for(let t=0;t<5**n;t++){let j=t,a=Array.from({length:n},()=>{const v=j%5;j=(j-v)/5;return v;});
  check(direct(a)===firstHit(a),"first hit");checks++;}
check(checks===97655,"counter");

function extinction(a,M){let last=-1,j=0;while(j<a.length){if(a[j]!==0&&a[j]!==M){j++;continue;}let i=j;while(j<a.length&&(a[j]===0||a[j]===M))j++;let v=a.slice(i,j).map(x=>+(x===M));for(let h=1;h<v.length;h*=2)for(let m=h;m<v.length;m+=2*h)for(let l=m;l<v.length&&l<m+h;l++)v[l]^=v[l-h];for(let t=v.length-1;t>=0;t--)if(v[t]){last=Math.max(last,t);break;}}return last+1;}
function slow(a,M){let t=0;while(a.includes(M)){a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));t++;}return t;}
let ext=0;for(let n=1;n<=6;n++)for(let k=0;k<5**n;k++){let j=k,a=Array.from({length:n},()=>{const v=j%5;j=(j-v)/5;return v;});for(let M=1;M<=4;M++)if(a.every(v=>v<=M)){if(extinction(a,M)!==slow(a,M))throw Error("extinction");ext++;}}
if(ext!==26208)throw Error("count");
```

### Prime replay
```js
const N=1<<22,L=80000000,C=new Uint8Array(L>>1);
for(let p=3;p*p<L;p+=2)if(!C[p>>1])for(let j=(p*p)>>1;j<C.length;j+=p)C[j]=1;
const a=new Uint16Array(N);let prev=3,k=0;
const Ns=[128,1024,8192,131072,524288,1048576,2097152,N], info=Ns.map(n=>({n,cap4:null,cap3:null,cap2:null,heads:0,odd:0,even4:0,last:0,prefix:null}));
for(let p=5;k<N&&p<L;p+=2)if(!C[p>>1]){a[k++]=(p-prev)/2;prev=p;for(const v of info)if(k===v.n)v.last=p;}
for(let t=0;info.some(v=>v.cap2===null);t++){
 let m=0,j=0;
 for(const v of info){
  const n=v.n-t;
  for(;j<n;j++)m=Math.max(m,a[j]);
  if(v.cap2!==null)continue;
  if(a[0]>1)throw Error("wall");
  if(v.cap4===null&&m<=4){v.cap4=t;v.prefix=Array.from(a.slice(0,256));v.first=0;while(v.first<n&&!a[v.first])v.first++;if(v.first<n&&a[v.first]!==1)throw Error("initial");}
  if(v.cap3===null&&m<=3)v.cap3=t;
  if(m<=2){v.cap2=t;let g=0;while(g<n&&!a[g])g++;if(g<n&&a[g]!==1)throw Error('cap-two first entry');v.cap2First=g;continue;}
  if(v.cap4!==null&&a[0]&1){let u=0;while(u<n&&(a[u]&1)){if(a[u]!==1)throw Error("head");u++;}
   v.heads++;v.odd+=u;v.even4+=Number(u<n&&a[u]===4);if(u<n&&a[u]>2)throw Error("boundary");}
 }
 for(let i=0;i<N-t-1;i++)a[i]=Math.abs(a[i+1]-a[i]);
}
for(const v of info){
 let row=v.prefix.slice(), orig=row.slice(), state=row.map((x,i)=>x&1?[i,0,0]:null);
 v.markedPaths=0;v.pathsWithFlip=0;v.pathsWithReset=0;v.flipsAfterLastReset=0;
 for(let t=v.cap4;t<v.cap2;t++){
  if(row[0]&1){for(let j=0;j<row.length&&(row[j]&1);j++){
   const [i,r,f]=state[j]; v.markedPaths++;v.pathsWithReset+=Number(r>0);v.pathsWithFlip+=Number(f>0);
   v.flipsAfterLastReset+=f;const odd=(r>0?0:(orig[i]-1)/2)^(f&1);if(1+2*odd!==row[j])throw Error("decoder");
  }}
  const b=[],S=[];for(let i=0;i<row.length-1;i++){let x=row[i],y=row[i+1];b.push(Math.abs(x-y));if((x^y)&1){
   let [j,r,f]=state[(x&1)?i:i+1],z=(x&1)?y:x;if(z===2){r++;f=0;}if(z===4)f++;S.push([j,r,f]);
  }else S.push(null);}
  row=b;state=S;
 }
 if(v.markedPaths!==v.odd)throw Error("prefix too short");delete v.prefix;
}

const expected=[[128,733,3,8,9,5,11,5],[1024,8171,22,26,28,3,6,0],[8192,84053,53,55,58,4,10,5],[131072,1742563,104,106,108,3,4,1],[524288,7754113,128,128,131,1,2,0],[1048576,16290089,138,140,144,4,7,1],[2097152,34136077,158,160,160,1,7,5],[4194304,71378621,158,160,160,1,7,5]];
if(JSON.stringify(info.map(v=>[v.n,v.last,v.cap4,v.cap3,v.cap2,v.heads,v.odd,v.cap2First]))!==JSON.stringify(expected))throw Error("prime census");
if(info.some(v=>v.pathsWithFlip||v.pathsWithReset))throw Error("unexpected gate");
```

## An exact repair reduction for all maximal heights M≥3

The [cap-three interval repair](https://github.com/eliottcassidy2000/math/blob/f97de9a049ca07d0a9ff8f249eaf2056385c29e3/research/gilbreath-cap-three-parity-preserving-cap-two-repair.md) works at any maximum M≥3 and simultaneously for any specified collection of queried cells and depths. Make a list of precisely those queried cells that currently equal M, recording their base intervals. For every extremal input position in such an interval, a parity-preserving interior replacement exists. Every original maximum interval must meet some edit, but moving a chosen extreme inward cannot create any new maximum in any cone. Thus minimum-cost parity-preserving repair is exactly minimum-cost hitting of these intervals, with the given site costs. If up to f edits can be reverted and the rest must still suppress all queried maxima, each interval must contain at least f+1 selected sites. This demand is also sufficient. Sites at which editing is forbidden can be omitted. At every allowed site the cost is per edit, independent of the chosen value, and any interior value of the right parity suffices.

For unweighted demand one, scanning right endpoints gives the usual disjoint-interval dual. For weighted cases the 0–1 interval multicover linear program is exact: write prefix counts y_j, so each interval demand is a single difference inequality y_b−y_a≥d and each site capacity is two adjacent difference inequalities. The difference-constraint matrix is a directed incidence transpose, hence integral after grounding y_0. This optimizes removal of maxima, not removal of all bad wall values. Cap two is a genuine exception because its two extremes are even and have no parity-preserving interior replacement.
