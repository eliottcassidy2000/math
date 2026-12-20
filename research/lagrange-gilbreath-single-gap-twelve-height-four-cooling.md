# One gap of 12 cannot keep height four past depth 20

Suppose an actual consecutive odd-prime cone has all gaps at most 10 except at most one gap of 12. Normalize its gaps by two. At **every depth at least 21** its apex is at most three. This excludes height four, not height three. The bound is sharp in the all-prime admissibility model. The five tests 3,5,7,11,13 are each essential to this cutoff if one only uses admissibility, even when every other prime is tested.

This combines the [indispensable cap-five wheel](https://github.com/eliottcassidy2000/math/blob/8988437d7d40942df5a43e12692a2dbb085be9a5/research/lagrange-gilbreath-cap-five-indispensable-wheel-and-span.md) with the [cap-five/six palette compiler](https://github.com/eliottcassidy2000/math/blob/d9eb31563fdec963266fbbb5f5bd59d21417a140/04-computation/gilbreath_cap_five_six_wheel_replay_20261214.js). Restricting the number of exceptional gaps, rather than globally allowing gap 12, sharpens the bound.

## Strip off the inaccessible heights

Above prime 3 the second difference row is at most four. A 5 needs a top triple in {1,6} by the extremal-palette lemma. With one 6 at most, at least two steps are 2 mod 3 and any intervening 6 steps are 0 mod 3. The added offsets exhaust mod 3, so this cannot occur.

An apex four at depth at least two forces every cell of its second row to be 0 or 4. In the first difference row one jump is four and all others are zero or four, so the entire first row lies in {0,4} or {1,5}. The first option fixes the original half-gap mod 4. In {1,5} it forces alternation mod 3 and gives second row zero. In {2,6} the cap on 6 again leaves two equal nonzero steps mod 3, which cannot occur. Singletons give no jump. The remaining option gives a walk on the 6-cycle with consecutive gaps differing by 1 or 5. Mark only the edge 1↔6. As in the [named plateau seam](https://github.com/eliottcassidy2000/math/blob/2b268bff9b0e75c306ea7268d6596b438cedeee2/research/cauchy-gilbreath-two-sided-binary-plateau-pascal-seam.md), all later heights are read by Pascal XOR on the mark. Here every mark touches the unique 6. The wheel still needs the running sums of the actual letters, not just this bit.

## Exact sharpness and scope

| Wheel | Gap count | Surviving words | Height-four words |
|---|---:|---:|---:|
| 3,5,7,11,13 | 21 | 6 | 6 |
| 3,5,7,11,13 | 22 | 2 | 0 |
| 3,5,7,11,13 | 23 | 0 | 0 |

All six oriented 21-gap extremizers survive every prime test, in three reversal pairs. The ordinary spans are 132, 138 and 142. The lone 12 is always at the first or second gap from one end. Thus if the sole gap of 12 is at least two gaps from both ends, even depth 20 cannot reach four. Actual realization of these extremizers is not claimed. For actual starts at 3,5,7,11,13, the gap 113→127 guarantees a cap violation by that point. The replay tests every available depth up to the first cap violation, so covers all these small starts.

The five length-22 countermodels (apex four) failing exactly one prime test are:
- Omit 3: `6123454543232345454345`
- Omit 5: `6123454543212345454545`
- Omit 7: `6123432123454543234321`
- Omit 11: `6123454543234545432345`
- Omit 13: `6123432123454543234323`

An actual witness at depth eight is the complete prime interval 266663 through 266719: half-gaps 4,3,2,1,2,1,6,5,4. This is not a claim that eight is the largest actual depth.

## Replay

```js
const A=w=>{for(;w.length>1;w=w.slice(1).map((x,i)=>Math.abs(x-w[i])));return w[0]};
const is=p=>{if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true};
const ok=(b,m)=>{if(!b)throw Error(m)};
const P=[3,5,7,11,13,17,19,23];
const words=[[3,"6123454543232345454345"],[5,"6123454543212345454545"],[7,"6123432123454543234321"],[11,"6123454543234545432345"],[13,"6123432123454543234323"]];
const offsets=w=>w.reduce((L,g)=>(L.push(L.at(-1)+g),L),[0]);
function good(h,p){return new Set(h.map(x=>x%p)).size<p}
for(const [skip,s] of words){
 const w=[...s].map(Number),h=offsets(w);
 ok(w.length===22&&w.filter(x=>x===6).length===1&&A(w)===4,"missing-screen apex");
 ok(P.every(p=>good(h,p)===(p!==skip)),"missing-screen classifier");
}
let S=[[]];
for(let n=1;n<=23;n++){
 const T=[];
 for(const w of S)for(let g=1;g<=6;g++){
  if(g===6&&w.includes(6))continue;
  if(w.length&&![1,5].includes(Math.abs(g-w.at(-1))))continue;
  const a=[...w,g],h=offsets(a);
  if(P.slice(0,5).every(p=>good(h,p)))T.push(a);
 }
 S=T;
 if(n===21){
  ok(S.length===6&&S.every(w=>A(w)===4&&P.every(p=>good(offsets(w),p))),"max census");
  ok(S.every(w=>[0,1,19,20].includes(w.indexOf(6))),"max position");
  ok([...new Set(S.map(w=>2*offsets(w).at(-1)))].sort((a,b)=>a-b).join()==="132,138,142","max span");
 }
 if(n===22)ok(S.length===2&&S.every(w=>A(w)===2||A(w)===0),"final even");
 if(n===23)ok(!S.length,"extinction");
}
const p=Array.from({length:125},(_,i)=>i+3).filter(is);
for(let i=0;p[i]<=13;i++){
 let w=[],used=0;
 for(let j=i;j<p.length-1;j++){
  const g=(p[j+1]-p[j])/2;
  if(g>6||g===6&&used)break;
  used+=+(g===6);w.push(g);
  if(w.length>=22)ok(A(w)<=3,"small prime exception");
 }
}
const q=Array.from({length:57},(_,i)=>266663+i).filter(is);
ok(q.slice(1).map((p,i)=>(p-q[i])/2).join()==="4,3,2,1,2,1,6,5,4"&&A([4,3,2,1,2,1,6,5,4])===4,"actual prime witness");
```
