# Exactly 21 is the largest pure contiguous omission on the first 128 anchors

Two examples reach 21 known primes omitted from one interval. Start from the actual odd-prime prefix ending at **709** and omit every prime before **859**: the new bottom is **2**. Or start at **719** and omit every prime before **863**: the new bottom is **3**. For each example, all **2,097,151** proper omission subsets keep every retained append binary through the pinned endpoint.

This sharpens the [twenty-omission lower bound](https://github.com/eliottcassidy2000/math/blob/7f532b53643744cb3fe23bc7608f247cc3382f98/research/littlewood-gilbreath-contiguous-pure-omissions-order-twenty.md) to an exact maximum in the stated contiguous model, without any imposed horizon length.

## A first-hit fence makes the search finite

Fix the anchor and test merging it directly to each later prime, in order. If this first overflows at q, no longer all-omitted block can be pure: on the longer tape restore just q and it still fails at q. Earlier blocks have no full-mask failure. Thus there is at most one pure full-interval candidate at an anchor. This is a statement about first hits, not monotonicity of failure in subset order.

In the first 128 anchors, the latest first overflow occurs after exactly **23** omitted interior primes. Among first hits there are 8 at 21, 3 at 22, and 2 at 23. Test the proper masks through their pinned endpoints. Both 21 witnesses above survive every such test; none at 22 or 23 does, already because a proper tape retaining at most two interior primes can fail. All greater lengths are excluded by the first-hit fence. The integer top coefficients at the two witnesses are **10,086** and **−3,844**, not zero; the equal-count coefficient recurrence is in the preceding note.

Scope: first 128 anchors, every possible deletion in a single contiguous full omission interval, real prime values. No claim about noncontiguous masks or about unbounded anchors, and no failure on the consecutive prime sequence.

## Replay

```js

const P=[];for(let x=3;P.length<620;x+=2)if(P.every(p=>p*p>x||x%p))P.push(x);
function byCount(p,q,H){
 let a=P.indexOf(p)+1,k=P.indexOf(q)-a,values=[],top=0;
 for(let r=0;r<=k;r++){
  let m=a+r,f=0,D=Array.from({length:r+1},()=>[0,0]);D[0][0]=1;
  for(let i=0;i<a;i++)if((i&m)===i)f^=P[i]>>1&1;
  f^=q>>1&1;
  for(let i=0;i<k;i++)for(let j=Math.min(i,r-1);j>=0;j--){
   let w=((a+j)&m)===a+j?(P[a+i]>>1&1):0;
   D[j+1][w]+=D[j][0];D[j+1][w^1]+=D[j][1];
  }
  values.push(D[r][1^f]);top+=(r&1?-1:1)*D[r][1^f];
 }
 return {p,q,k,H,top:top+H-(H&1),parityTop:top,values};
}

function scan(k,N) {
 function append(E,x){let z=[x];for(let v of E){x=Math.abs(x-v);z.push(x)}return z;}
 let E=[],cases=[];
 for(let n=0;n<N;n++){
  if(n)E=append(E,(P[n]-P[n-1])/2);
  const goal=n+k+1,q=P[goal],full=append(E,(q-P[n])/2).at(-1);
  if(full<=1)continue;
  const A=Array.from({length:k+2},()=>new Int16Array(n+k+2));A[0].set(E);
  let nodes=0;
  function go(a,b,x,w){b[0]=x;for(let h=0;h<w;h++){x=Math.abs(x-a[h]);b[h+1]=x;}return x;}
  function early(){for(let i=n+1;i<goal;i++){
   if(go(A[0],A[1],(P[i]-P[n])/2,n)>1||go(A[1],A[2],(q-P[i])/2,n+1)>1)return false;
   for(let j=i+1;j<goal;j++)if(go(A[1],A[2],(P[j]-P[i])/2,n+1)>1||go(A[2],A[3],(q-P[j])/2,n+2)>1)return false;
  }return true;}
  if(!early())continue;
  function walk(last,r){
   for(let t=last+1;t<=goal;t++){
    if(t===goal&&r===0)continue;
    let x=go(A[r],A[r+1],(P[t]-P[last])/2,n+r);nodes++;
    if(x>1||t<goal&&!walk(t,r+1))return false;
   }return true;
  }
  if(walk(n,0))cases.push({p:P[n],q,k,full,nodes,top:byCount(P[n],q,full).top});
 }
 return cases;
}

for(const [k,ans] of [[21,[709,719]],[22,[]],[23,[]]]){
 const r=scan(k,128);if(r.map(x=>x.p).join()!==ans.join())throw Error("cases");
 if(k===21&&r.map(x=>[x.q,x.full,x.top,x.nodes].join()).join(";")!=="859,2,10086,4194302;863,3,-3844,4194302")throw Error("witness");
 console.log(k,r);
}

let E=[],last={},hist={},ends=[];
for(let n=0;n<128;n++){
 if(n){let x=(P[n]-P[n-1])/2,v=[x];for(let y of E){x=Math.abs(x-y);v.push(x);}E=v;}
 for(let j=n+1;j<P.length;j++){
  let x=(P[j]-P[n])/2;for(let y of E)x=Math.abs(x-y);
  if(x>1){let k=j-n-1;hist[k]=(hist[k]??0)+1;if(k>=21)ends.push([P[n],P[j],k,x]);break;}
 }
}
if(Object.values(hist).reduce((s,x)=>s+x,0)!==128||Math.max(...Object.keys(hist).map(Number))!==23)throw Error("first bad bound");
console.log(hist,ends);
```
