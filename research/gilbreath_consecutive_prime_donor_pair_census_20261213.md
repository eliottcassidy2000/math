# Ordered cooling pairs on consecutive-prime diagonals, through 400,000

Independent exact replay of the [post-merge suffix budget](https://github.com/eliottcassidy2000/math/commit/4ed4377bb1c4f720e504605d57cacc09961b491f), including the case of a shelf already merged on entry. Among 33,858 nonempty half-gap prefixes anchored at 3, every terminal parity shelf merged and every final height was binary. Of these, 23,924 had a driver at least 2 strictly after the first merge. Put B=max(first common height, largest strictly post-merge driver); in all 23,924 the number of literal ones after the last hot driver was at least B−1. The minimum slack was zero. The inclusion of the merge height in B is unconditional: [0,B] is invariant under every subsequent fold, whether or not the merged height is bounded by the drivers alone.

The [ordered-pair test](https://github.com/eliottcassidy2000/math/commit/42f8e9ad07b420915735c482254cb51f1706b780) detects a cooling pair (J,J−1), J≥3, after the merge, ignoring zero drivers but not any other positive driver. Require the actual entering height to be in [2,J], and use a left-to-right greedy disjoint matching. This occurs in 4,512 prefixes; the first ends at 233. Its terminal shelf {0,2} merges at tick 1 to 1, then begins with drivers 1,3,1,0,0,3,2. The marked pair (3,2) acts on the actual entrance 2, giving 1. This establishes that some **consecutive-prime** traces really use the ordered macro, not that it is needed for these apices: the simpler literal-ones suffix test already works on all hot traces in this range. No asymptotic prime claim is made.

A local geometric check: if the successive diagonal heights are J,J−1, the horizontal neighbor of J before the update must be 1 or 2J−1, since its difference from J is J−1. Under a cap strictly below 2J−1, the unit tick is thus present literally on the neighboring ray, even when it is absent from the chosen driver pair. Conversely J,J+1 requires the neighbor 2J+1.

## Replay (Node, no packages)

```js
const lim=400000,s=new Uint8Array(lim+1);
for(let i=2;i*i<=lim;i++) if(!s[i])
  for(let j=i*i;j<=lim;j+=i) s[j]=1;
const p=[];
for(let i=3;i<=lim;i+=2) if(!s[i]) p.push(i);
let d=new Int32Array(p.length),e=new Int32Array(p.length);
let unmerged=0, nonbinary=0, hot=0, slack=Infinity, pairs=0, first=null;
for(let i=1;i<p.length;i++){
  const G=(p[i]-p[i-1])/2;
  let lo=G%2, hi=G, v=G, m=lo===hi?0:null, at=m===0?G:0;
  let H=0, hotSeen=false, units=0, prev=-1, was=0, found=false;
  e[0]=G;
  for(let j=0;j<i-1;j++){
    const c=d[j];
    if(m!==null){
      H=Math.max(H,c);
      if(c>=2){hotSeen=true;units=0;} else if(c===1){units++;}
      if(c>0){
        if(prev>=3 && c===prev-1 && was>=2 && was<=prev){
          found=true;prev=-1;
        }else{prev=c;was=v;}
      }
    }
    v=Math.abs(v-c);e[j+1]=v;
    if(m===null){
      const h=Math.max(Math.abs(lo-c),Math.abs(hi-c));
      lo=c<lo?lo-c:c>hi?c-hi:(c-lo)&1;
      hi=h;
      if(h===lo){m=j+1;at=v;}
    }
  }
  if(m===null) unmerged++;
  if(v>1) nonbinary++;
  if(hotSeen){hot++;slack=Math.min(slack,units-Math.max(H,at)+1);}
  if(found){pairs++;if(first===null) first=p[i];}
  [d,e]=[e,d];
}
const out=[p.length-1,unmerged,nonbinary,hot,slack,pairs,first];
if(out.join()!=="33858,0,0,23924,0,4512,233") throw Error(out);
console.log(out);
```
