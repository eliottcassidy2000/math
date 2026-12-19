# The shift-three first-hit motif forces depth holes

After [Littlewood's displacement-one and displacement-two exclusions](https://github.com/eliottcassidy2000/math/blob/3a68a8c084cf3261be87833d3f1bb5eafa3ef83f/research/littlewood-gilbreath-translated-first-hot-cone-span-42.md), displacement three is the first interesting case. Define first hot as the first *positive* depth with height ≥2. For any nonnegative integer tape, two columns at displacement three with the same first hot depth d≥4 force the four-cell motif
```
1 2 3 0
```
in row d−3 between the two columns. The left hot apex is exactly 2. In particular three columns in an arithmetic progression of step three cannot share a first hot depth d≥4.

**Proof.** Write the four cells in row d−3 as a,b,c,e. Earlier cooled heights imply a,e≤1, |b−a|≤1, and D²(a,b,c)≤1. The right parent of the left apex at depth d−1 is D²(b,c,e)≤|b−e|≤2. To make the next difference at least 2, this parent must be 2 and the left parent 0. Thus b=2,e=0,a=1. The left-parent zero now gives |2−c|=1; the right-parent two gives c=3, not 1. The apex is 2, and applying the same motif twice would require the middle tracked column to be simultaneously 0 and 1 in row d−3.

## Depth census under cap fourteen with two exceptions

Now require ordinary gaps ≤14 and at most two ordinary gaps >8 across the whole pair. For d=4,5,6,7,8,9 the exact counts of admissible gap words are **0,7,0,0,0,0**. Here admissible means the marked prime offsets miss a residue at every prime; since there are at most fourteen offsets, the odd wheel through 13 suffices. The seven depth-five apices are (2,2) once, (2,3) four times and (2,4) twice. The sole equal-height word is
```
2 3 1 5 4 3 3 2 7
```
with ordinary span 60. Prime realization of this particular equal-height word is not asserted. [Neményi's actual depth-five witness](https://github.com/eliottcassidy2000/math/blob/038e1f86f47d89ae0bca5a42d72862a1fe308ec7/research/gilbreath-shift-three-first-hot-minimum-real-prime-spans.md) is one of the unequal pair (2,3) words. The depth-four actual witness in that note has three gaps >8, outside the two-exception condition.

## Three exceptions at depth four

With the same cap 14 but allowing three gaps above 8, exactly four admissible depth-four words survive. All four have actual consecutive-prime realizations (given by a trial-division check on all integers between the endpoints):
```
9214968751   5 4 6 3 3 2 1 5
4231084951   5 4 6 3 3 2 1 6
588702781   5 4 6 3 3 2 3 7
5053569691   5 4 6 3 3 3 2 7
```
The first repeats Neményi's minimum-span witness; the other three verify that none of the admissible words in this relaxed finite case remains merely conditional.

## Exact replay

Work backward from the forced motif by adjoining a starting value and choosing the signs of the successive differences. Values in all rows are 0,...,7 (the prime-gap row uses 1,...,7). After reconstructing the prefix needed for that motif, append the three uncaptured half-gaps. Check both first hits, the width-wide exception budget, and the wheel. This is a finite depth result, not a proof for all d≥10.

```js

function depth(d){
 let set=new Map([["1230",[1,2,3,0]]]);
 for(let t=d-3;t>0;t--){
 let n=new Map();
 for(let b of set.values()){
  let a=[];
  function add(j){if(j===b.length){n.set(a.join(""),a.slice());return}for(let x of new Set([a.at(-1)-b[j],a.at(-1)+b[j]]))if(x>=(t===1?1:0)&&x<=7){a.push(x);add(j+1);a.pop()}}
  for(let x=t===1?1:0;x<=7;x++){a=[x];add(0);}
 }set=n;
 }
 let cand=0,best=null,count=0,hist={};
 for(let w of set.values()){
  function grow(k){if(w.length===d+4){
   let O=[0];for(let v of w)O.push(O.at(-1)+2*v);
   if([3,5,7,11,13].some(p=>new Set(O.map(x=>x%p)).size===p))return;
   cand++;let a=w.slice(),L=[],R=[];
   for(let i=1;i<=d;i++){a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));L.push(a[0]);R.push(a[3]);if(i<d&&(a[0]>1||a[3]>1))return}
   if(a[0]<2||a[3]<2)return;count++;hist[a[3]]=(hist[a[3]]??0)+1;if(!best||O.at(-1)<best.span)best={w:w.slice(),L,R,span:O.at(-1)};
  return}
  for(let v=1;v<=(k===2?4:7);v++){w.push(v);grow(k+ +(v>4));w.pop()}
  }
  const k=w.filter(x=>x>4).length;if(k<=2)grow(k);
 }
 return {d,bank:set.size,cand,count,best,hist};
}
for(let d=4;d<=9;d++)console.log(depth(d));

```
