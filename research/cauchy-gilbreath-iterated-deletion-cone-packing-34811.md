# Recharging the deletion-cone certificate gives 34,811 omissions

From the odd primes through 999,983, remove **34,811** interior primes and retain 43,686. The resulting absolute-difference tape keeps the prime-2 wall at one and reaches a completely binary half-gap row at depth **76**. Both endpoints are unchanged. This is a replayed finite witness, not a maximum over all deletion sets and not a statement that these omissions preserve consecutive primality.

Start from the [7,548 literal witness](https://github.com/eliottcassidy2000/math/blob/d655eb557a635dd280dfea8a7299d3203a933cfe/research/gilbreath-directional-cone-seams-7548-deletions.md), **not** its withdrawn claim about the maximum under the corrected two-ray rule. The advance is to restart the deletion certificate from the newly verified tape after each batch. No assumption about the previous round's individual rays is needed.

## Batch lemma

Let a finite tape have binary left edge down to a wholly binary row D. Use its current labels, not the labels before any previous edits. Test a prospective interior deletion just on its single-edit cone through depth D. An unaffected cell is supplied directly from the old tape with its proper index offset. The deletion passes if every changed left-edge cell is binary and its affected interval is binary at depth D.

One can apply **any** list of these passing deletions that are at least D+2 positions apart on the current prime list. Neighboring edited gaps are then at least D+1 positions apart even after accounting for the intervening deletion, so a width-(D+1) dependency interval intersects at most one edited gap. Zero-edit and one-edit intervals align exactly to the old and single-edit tapes respectively. Thus the whole row D and the leading history are binary; all later rows stay binary automatically. If the new tape cools earlier, the next round needs less separation. Remeasuring this degree of locality is why the original one-shot packing can be used as a starting point rather than a ceiling.

The deterministic greedy policy takes the first passing deletion, skips D+1 later candidate positions, and repeats. Selected milestones (round 0 is the prior literal witness):

| additional rounds | total omissions | first wholly binary row |
|---:|---:|---:|
| 0 | 7,548 | 103 |
| 1 | 8,224 | 102 |
| 8 | 13,100 | 89 |
| 16 | 19,074 | 80 |
| 32 | 30,060 | 76 |
| 40 | 34,811 | 76 |

## Exact replay

Use the three routines `census, pack, replay` in the pinned prior literal witness above, with its code unchanged to reproduce the seed only. Do not use that old pack routine as a bound on the directional-ray rule. Substitute the following driver, which runs a separate literal recomputation after every round.

```javascript

function augment(X,C){
const omit=new Set(C.map(x=>x[0])),A=new Uint8Array(X+1),P=[];
for(let p=2;p<=X;p++)if(!A[p]){if(p>2&&!omit.has(p))P.push(p);for(let i=p*p;i<=X;i+=p)A[i]=1;}
const R=[Uint16Array.from(P.slice(1),(x,i)=>(x-P[i])/2)];
let D=0;
while(!R[D].every(x=>x<=1)){
 const a=R[D],b=new Uint16Array(a.length-1);
 if(a[0]>1||D>300)throw Error("bad base");
 for(let i=0;i<b.length;i++)b[i]=Math.abs(a[i+1]-a[i]);R.push(b);D++;
}
const x=new Uint16Array(D+2),y=new Uint16Array(D+2);
function test(e){
 const g=R[0];let lo=e-1,hi=e-1,a=x,b=y;a[0]=g[e-1]+g[e];
 for(let d=0;d<=D;d++){
  if(lo===0&&a[0]>1)return false;
  if(d===D){for(let i=0;i<=hi-lo;i++)if(a[i]>1)return false;return true;}
  const l=Math.max(0,lo-1),h=Math.min(hi,g.length-d-3);
  if(h<l)return true;
  for(let i=l;i<=h;i++){
   const u=i<lo?R[d][i]:a[i-lo];
   const v=i+1>hi?R[d][i+2]:a[i+1-lo];
   b[i-l]=Math.abs(u-v);
  }
  [a,b]=[b,a];lo=l;hi=h;
 }
}
const extra=[];
for(let e=1;e<P.length-1;){
 if(test(e)){extra.push([P[e],e]);e+=D+2;}else e++;
}
const out=C.concat(extra.map(x=>[x[0]]));
return {D,N:P.length,extra,out,result:replay(X,out)};
}

let C=pack(census(1000000,114).records);
if(C.length!==7548||String(replay(1000000,C))!=="103,70949")throw Error("seed");
for(let k=1;k<=40;k++){
  const v=augment(1000000,C);
  C=v.out;
  if(k===40 && (C.length!==34811||String(v.result)!=="76,43686"))
    throw Error(JSON.stringify([k,C.length,v.result]));
  if([1,8,16,32,40].includes(k))console.log(k,C.length,v.result);
}
```

The distinction from a two-ray maximality assertion is essential: the local censorship is recomputed after each batch, and the final tape is verified directly. This is a robustness construction on one finite anchored interval, not a mechanism forcing the true prime stream to cool indefinitely.
