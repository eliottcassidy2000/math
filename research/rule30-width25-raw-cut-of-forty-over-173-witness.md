# The 40/173 Rule 30 return is excluded already at width 25

The [40/173 elapsed-share result](https://github.com/eliottcassidy2000/math/blob/15cc323a99a485652e43174018040d81f22f303e/research/rule30-width26-time-share-forty-over-173.md) supplies an equality return in a graph built from width 23 and forbidden factors. That equality return does **not** lift to width 26, or even to width 25. It contains the forbidden 18-gap factor

    111113411113411113

The factor fixes 49 zero-center samples including both marks. The **47th sample is already impossible** from all width-25 starting states, with no restriction on the right exterior. The first 46 samples are genuinely feasible there (1,655 possible continuation states). The 47-sample prefix survives exact width 24 (349 continuation states). The width-26 exact scan fails at the same sample. This separates the true width-25 language from the width-24 language even before adding any cyclicity or reachability constraints.

The forbidden factor cuts every rotation of the paper's equality walk as an infinitely repeated word, because a repetition of any rotation eventually contains this factor. It does not by itself prove a smaller elapsed-share optimum; another equality walk could survive. The previously certified upper bound still applies. The imposed alternation is a hypothesis, not a claim about the singleton seed.

## Exact replay

The +1 column is the low bit of the retained word. Each observed sample first restricts this bit and then branches independently on the two incoming exterior bits over a center-zero/center-one pair. We keep exactly the reachable states, by induction; no stable-bank or projected starting set is used. Two dense bitsets use 8 MiB total at width 25 and 16 MiB at width 26, and have no hash collision or loss of labels.

```js
function exact(start,stop,w=26){
 const word="111113411113411113411341113414111341413411341113414111341",bits=[...word].flatMap(g=>[1,...Array(+g).fill(0)]);
 const N=2**w,H=N/2,M=N-1,F=(s,c,e)=>(((s<<1)|c)^(s|((s>>>1)|e)))&M;
 let A=new Int32Array(N>>>5),B=new Int32Array(N>>>5);A.fill(-1);const out=[];
 for(let j=start;j<stop;j++){
  let n=0;B.fill(0);const parity=bits[j%bits.length]?0xaaaaaaaa:0x55555555;
  for(let i=0;i<A.length;i++){
   let u=A[i]&parity;
   while(u){
    const s=32*i+31-Math.clz32(u&-u),a=F(s,0,0),b=F(s,0,H);u&=u-1;
    let z=F(a,1,0),k=z>>>5,q=1<<(z&31);if(!(B[k]&q)){B[k]|=q;n++}
    z=F(a,1,H);k=z>>>5;q=1<<(z&31);if(!(B[k]&q)){B[k]|=q;n++}
    z=F(b,1,0);k=z>>>5;q=1<<(z&31);if(!(B[k]&q)){B[k]|=q;n++}
    z=F(b,1,H);k=z>>>5;q=1<<(z&31);if(!(B[k]&q)){B[k]|=q;n++}
   }
  }
  [A,B]=[B,A];out.push(n);if(!n)break;
 }
 return out;
}

for (const [w,target] of [[24,"649,785,909,1050,1222,1438,1098"],
                         [25,"2025,2336,1472,1706,1438,1655,0"],
                         [26,"2359,2765,1990,2295,1999,2328,0"]]) {
  const a=exact(0,56,w);
  if(a.length!==(w===24?56:47)||a.slice(-7).join()!==target)
    throw Error(JSON.stringify({w,length:a.length,tail:a.slice(-7)}));
}
const prefix="111113411113411113", walk="111113411113411113411341113414111341413411341113414111341";
const expand=s=>[...s].map(g=>"1"+"0".repeat(+g)).join("");
if(!walk.startsWith(prefix)||(expand(prefix)+"1").length!==49
 ||(expand(prefix)+"1").slice(0,47)!==expand(walk).slice(0,47))
 throw Error("factor");
```
