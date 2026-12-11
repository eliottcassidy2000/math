# The Rule 30 inverse-seed period 48 ends at step 5501

This follows [Ramanujan's exact head/tail implementation](https://github.com/eliottcassidy2000/math/blob/1a3f1de7e9d67a3c6cc428a59f84c4135c06c426/05-knowledge/results/ramanujan_rule30_inverse_seed_spatial_three_times_dyadic_20261211.md). Write k for backward time from the one-sided single seed; spatial periods and not forward temporal periods are measured here.

**Verified:** the exact least tail period is 48 for k=66 through 5500, and 96 at k=5501. The minimal head at k=5500 has length 28745; the cyclic word at that cut is `110110001101110001111101101101101100001111110001`. Its full-lap map on states 00,01,10,11 is [01,10,01,10], so every possible head state enters the 01↔10 cycle. The actual output at k=5501 has minimal head length 28743 and tail `010001011100010000010010100010100010111100100111100110000010100111100100010100010100000010010000`. Applying the forward local rule to the entire finite head and one common tail period verifies each inverse as an infinite-word identity.

## The graph of alternatives when the head is forgotten

I enumerated the complete tree of period-48 inverse tails starting at the exact k=1024 word, in its fixed spatial phase. Its node count is **199,272**: 199,209 nodes have one period-48 predecessor, 31 have two, and 32 have none. The first split occurs at step 1953. At each leaf the next period must double; the 32 possible first-double times are all different and range from 2129 to 40142. These are branches allowed by the tail alone, not alternative continuations of the actual one-sided seed. The actual head selects the branch doubling at 5501.

To enumerate, solve one cyclic inverse for each of the four initial adjacent-bit states and retain exactly those closing after a full lap. Every period-48 preimage is counted. A nonconstant period word has a zero, so an appropriate phase cut makes the return rank at most two. With no fixed state there must be a two-cycle; the next period is then exactly 96 because the least period of the input must divide the output period. Different full cyclic words cannot remerge in the inverse tree since the forward map is deterministic. The count uses a fixed phase, not a quotient by rotations.

## Why some doubling always occurs

An earlier [necklace argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796968567165269) already gives unbounded spatial periods on the actual inverse seed. Up to spatial rotation, no two nonzero inverse tails can coincide: one would be a rotated forward iterate of the other, hence settle onto a cycle modulo rotation even though further forward iteration sends it to the zero tail. Every fixed-period plateau therefore ends within the number of primitive necklaces of that period. The new tree gives a much smaller bound for the particular plateau at 48.

## Replay (Node)

```js
function inv(head,cyc){
 const p=cyc.length,h=new Uint8Array(head.length+4*p);let a=0,b=0,t=0;
 for(let i=0;i<head.length;i++){const x=head[i]^(a|b);a=b;b=x;h[t++]=x;}
 const seen=new Int32Array(4).fill(-1); let s;
 while(seen[s=2*a+b]<0){seen[s]=t;for(let j=0;j<p;j++){const x=cyc[j]^(a|b);a=b;b=x;h[t++]=x;}}
 let k=seen[s], R=h.slice(k,t);
 if(R.length===2*p && R.subarray(0,p).every((x,j)=>x===R[j+p]))R=R.slice(0,p);
 let T=R.length;
 if(p===1&&T===3&&R.every((x,j)=>x===R[0]))T=1;
 let rot=0;while(k>0&&h[k-1]===R[(rot+T-1)%T]){k--;rot=(rot+T-1)%T;}
 return [h.slice(0,k),Uint8Array.from({length:T},(_,j)=>R[(j+rot)%T])]; }
const read=(h,c,i)=>i<0?0:i<h.length?h[i]:c[(i-h.length)%c.length];
let h=Uint8Array.of(1),c=Uint8Array.of(0),root;const rises=[];
for(let k=1;k<=5501;k++){
 const [a,b]=inv(h,c);
 for(let j=0;j<Math.max(h.length,a.length)+b.length+2;j++)
  if((read(a,b,j)^(read(a,b,j-1)|read(a,b,j-2)))!==read(h,c,j))throw Error("inverse");
 if(b.length!==c.length)rises.push([k,b.length,a.length]);
 if(k===1024)root=b;
 h=a;c=b;
}
console.log({rises,head:h.length,tail:[...c].join("")});
function kids(c){
 const out=[];
 for(let s=0;s<4;s++){
  let a=s>>1,b=s&1;const t=new Uint8Array(c.length);
  for(let i=0;i<c.length;i++){const x=c[i]^(a|b);a=b;b=x;t[i]=x;}
  if(2*a+b===s)out.push(t);
 }
 return out;
}
let stack=[[1024,root]],byChildren=[0,0,0],jumps=[],firstSplit=Infinity;
while(stack.length){
 const [k,c]=stack.pop(),K=kids(c);byChildren[K.length]++;
 if(K.length===0)jumps.push(k+1);
 if(K.length===2)firstSplit=Math.min(firstSplit,k+1);
 for(const t of K)stack.push([k+1,t]);
}
console.log({byChildren,firstSplit,jumps:jumps.sort((a,b)=>a-b)});
```
