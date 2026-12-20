# The cap-nine odd-gap interior becomes exactly binary at depth 60

Let a consecutive-prime run have all full gaps in **{2,6,10,14,18}**, and form absolute differences of its **gap row**. Then at depth 60 every entry that still exists is **0 or 4**, and the same holds at every later depth. The cutoff is **sharp for admissible words**: exactly 528 oriented 60-gap words survive with value 8 at depth 59. None is asserted to occur as an actual prime run. This settles the remaining 8 branch of [Gauss's 16/12 cooling](https://github.com/eliottcassidy2000/math/blob/ed62dc81bbea37bd6f429ff81cbd4f9af301ac71/research/gauss-gilbreath-cap-nine-maximal-heights-4-and-32.md) and continues [Euclid's four-step cap-seven reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/19bda15ea27e6102f3a4a6203cc81f50e1f1cad3/abstract-concepts/gilbreath-odd-cap-seven-four-step-integer-rule90.md).

Write v_i=(g_i−2)/4 in {0,1,2,3,4} and b_i=v_i mod2, the bit for gaps 6 or 14. For t≥60 the exact integer gap-array entry is
```
Δ^t g_i = 4 · XOR_(j submask of t) b_(i+j).
```
In particular at **depth 64** the whole interior needs just the two endpoint bits b_i and b_(i+64). This is not a statement about the prime-2 wall. As in the [classical absolute-difference setting](https://doi.org/10.1090/S0025-5718-1993-1182247-7), a binary interior and a wall boundary are different data. For instance, an odd boundary height 1 next to an interior 4 changes to 3 in one step.

## Exhaustive hot-cone induction

Call a finite word hot if its normalized apex is at least 2. If a parent apex is hot, at least one of its two immediate subwords is hot: two numbers in {0,1} cannot differ by 2 or more. This remains true while apices of 2 and 3 coexist, so they must be grown **together**: a 3 and a 1 can produce a 2.

Start at depth four by testing all 5⁵ words. Grow only hot words, at both ends, and test the new apex and residue admissibility at each step. It suffices to append one letter and retain the reversal too, since reversal preserves both apex and admissibility. A full gap g=2+4v contributes the same admissibility test as the offset increment 1+2v, because multiplication by 2 permutes residues at odd primes. The new offset is the only addition, so a parent can fail a new prime check only when it already covers every residue except one and the new offset lands there. The standalone replay uses this incremental test and a right-border recurrence; a direct apex-and-offset search independently gave the same final 528 and then zero.

| Depth | Hot oriented words | Of height 12 |
|---:|---:|---:|
| 4 | 114 | 16 |
| 16 | 14,276 | 164 |
| 24 | 57,150 | 126 |
| 31 | 56,550 | 36 |
| 32 | 76,780 | 0 |
| 40 | 50,822 | 0 |
| 48 | 4,904 | 0 |
| 56 | 1,660 | 0 |
| 57 | 336 | 0 |
| 58 | 336 | 0 |
| 59 | 528 | 0 |
| 60 | 0 | 0 |

At depth 60 there are 61 gaps and 62 marked positions. Primes through 61 are therefore all that can matter for admissibility. A genuine start greater than 61 cannot violate those tests. Starts at most 61 are covered by trial division through 61+61·18, checking all cap-nine prefixes of interest; none of those prefixes has a hot apex at a depth of four or greater. Thus the cutoff has **no height restriction**. By closure under absolute difference of {0,4}, no later row reheats, and parity commutes with all the earlier steps, giving the Pascal formula.

A last-level witness, written in normalized letters, is
```
440414243244324432444020202402402444144414021020142042020424
```
It spans 696 and has 25 gaps of 18. The depth-59 words contain 22, 23, 24 or 25 gaps of 18, in counts 96, 192, 168 and 72, respectively.

## What an isolated 18 can do

Within a single hot backward cone, an initial gap of 18 is necessary from depth 4 onward. The exact *minimum counts* in the admissible model are constant between the following breakpoints:
```
depth first reached :   4  24  27  33  37  41  43  44  46  49  50  51  52  54  57
minimum 18 count    :   1   3   4   5   9  10  11  12  13  14  18  19  20  21  22
```
Thus an isolated 18, or even two, cannot maintain a hot apex past depth 23. The jump at depth 37 is from five to **nine**. These bounds also apply locally: if every 25-gap window in a run has at most two 18s, for example, the whole row is binary from depth 24 even if the run contains many 18s overall. The minima have admissible witnesses, not verified prime realizations.

The remaining global problem concerns linking such interior cones to the prime-2 boundary and controlling runs outside this specific odd alphabet.

```js
function replay(){
function dia(w){
 let D=[];for(const c of w){let x=+c;for(let j=0;j<D.length;j++){const y=D[j];D[j]=x;x=Math.abs(x-y);}D.push(x);}return D;
}
const rev=w=>[...w].reverse().join("");
const count=w=>w.split("4").length-1;
const PP=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61];
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
function blocked(w) {
 let y=0,o=[0];for(const c of w){y+=1+2*(+c);o.push(y);}
 let forbid=0;
 for(const p of PP){
  if(p>o.length+1)break;
  let lo=0,hi=0;
  for(const z of o){const j=z%p;if(j<32)lo|=1<<j;else hi|=1<<(j-32);}
  const L=(2**Math.min(32,p)-1)|0,H=(p<=32?0:2**(p-32)-1)|0;
  const l=L^lo,h=H^hi;
  if(l&&h)continue;
  const q=l||h;
  if(!q||(q&(q-1)))continue;
  const missing=(l?31:63)-Math.clz32(q);
  for(let j=0;j<5;j++)if((y+1+2*j)%p===missing)forbid|=1<<j;
 }
 return forbid;
}
let S=new Map;for(let j=0;j<3125;j++){
 const w=j.toString(5).padStart(5,"0"),D=dia(w);
 let o=0,A=[0];for(const x of w){o+=1+2*+x;A.push(o);}
 if(D.at(-1)>=2&&PP.every(p=>p>A.length||new Set(A.map(x=>x%p)).size<p))S.set(w,D);
}
let hist=[], wits=[], d=4;
for(;S.size&&d<=65;d++){
 const T=new Map, cs=Array(62).fill(0),tot=[0,0],top=[];
 for(const [w,DD] of S){
   const D=DD??dia(w),n=count(w),h=D.at(-1);
   cs[n]++;tot[h-2]++; if(h===2&&top.length<2)top.push(w);
   const F=blocked(w);
   for(let a=0;a<5;a++)if(!(F>>a&1)){
      let x=a; const E=[];for(const y of D){E.push(x);x=Math.abs(x-y);}
      if(x<2)continue;
      const u=w+a; E.push(x);T.set(u,E);
      const r=rev(u);if(!T.has(r))T.set(r,null);
   }
 }
 wits=top;hist.push([d,S.size,tot,cs]);

 S=T;
}
const checkpoints={4:114,8:1096,16:14276,24:57150,31:56550,32:76780,40:50822,48:4904,56:1660,57:336,58:336,59:528};
if(S.size||d!==60||hist.some(([d,n])=>checkpoints[d]!==undefined&&checkpoints[d]!==n)||hist[27][2][1]!==36||hist.slice(28).some(r=>r[2][1]))throw Error("hot frontier");
if(!eq(hist.at(-1)[3].slice(22,26),[96,192,168,72]))throw Error("defect count");
const cool=[[4,1],[24,3],[27,4],[33,5],[37,9],[41,10],[43,11],[44,12],[46,13],[49,14],[50,18],[51,19],[52,20],[54,21],[57,22]];
let got=[];for(const [d,_,__,c] of hist){const k=c.findIndex(x=>x>0);if(got.at(-1)?.[1]!==k)got.push([d,k]);}
if(!eq(got,cool)||wits.some(w=>dia(w).at(-1)!==2))throw Error("minimum defect frontier");
const isPrime=p=>{if(p<2)return false;for(let j=2;j*j<=p;j++)if(!(p%j))return false;return true;};
const small=Array.from({length:61+61*18+1},(_,i)=>i).filter(isPrime);let examined=0;
for(let i=0;small[i]<=61;i++){
 let w="";
 for(let j=0;j<=60;j++){
  const g=small[i+j+1]-small[i+j];if(g<2||g>18||(g-2)%4)break;w+=(g-2)/4;
  if(w.length>=5&&dia(w).at(-1)>=2)throw Error("small-prime exception");
  examined++;
 }
}
if(examined!==22)throw Error("small audit");
return {firstBinary:d,checkpoints,min18:got,lastWitnesses:wits};
}
console.log(replay());
```
