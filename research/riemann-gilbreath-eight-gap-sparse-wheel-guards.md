# Seven named guards at the two three-prime bottlenecks

The [single-span eight-append certificate](./gilbreath-eight-gap-single-span-simplex-three-prime-wheel.md) uses the wheel {3,5,7} across the first 45 prefixes. If the subwheel may depend on the old prefix, all three primes are necessary only at prefixes ending at **19 and 43**. At each of those two prefixes just **seven** named endpoint-divisibility checks suffice, and six cannot suffice. A named check asks whether the hypothetical endpoint at a specified step is divisible by the specified small prime (allowing equality to that prime). The optimum at 19 is unique; at 43 there are twelve optima.

At 19 check (step, prime) = (2,5), (3,3), (3,5), (4,3), (6,5), (7,3), (7,7).
At 43 one optimum is (1,3), (1,5), (2,7), (3,3), (3,5), (7,3), (7,7).
Neither needs a divisibility check on the eighth endpoint.

To replay the subwheel census, evaluate the pinned source's early wheel function for each of the eight subwheels, then keep inclusion-minimal passing masks. The following is a complete replay of the two named-check optima. The branches enumerate all positive ordered half-gap vectors of total at most the endpoint span; there is no primality assumption on hypothetical interior sites.
```js
const P=[];
for(let p=3;P.length<30;p+=2){
 let ok=true;for(let d=3;d*d<=p;d+=2)if(!(p%d)){ok=false;break;}
 if(ok)P.push(p);
}
function append(e,x){
 const a=[x];
 for(const v of e){x=Math.abs(x-v);a.push(x);}
 return a;
}
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
let E=[];
for(let n=1;n<=12;n++){
 E=append(E,(P[n]-P[n-1])/2);
 const p=P[n],S=(P[n+8]-p)/2;
 if(p!==19&&p!==43)continue;
 const D=new Set();
 let badCount=0;
 function rec(d,k,last,bad,mask){
  if(k===8){if(bad){D.add(mask);badCount++;}return;}
  for(let t=last+1;t<=S-7+k;t++){
   const a=append(d,t-last),z=p+2*t;
   let m=mask;
   [3,5,7].forEach((q,j)=>{if(z!==q&&z%q===0)m|=1<<(3*k+j);});
   rec(a,k+1,t,bad||a.at(-1)>1,m);
  }
 }
 rec(E,0,0,false,0);
 const B=[...D].filter(a=>![...D].some(x=>x!==a&&(x&a)===x));
 if(B.includes(0))throw Error("wheel failure");
 let best=25,ans=new Set();
 function branch(mask){
  let w=pc(mask);if(w>best)return;
  let q=B.find(x=>!(x&mask));
  if(q===undefined){
   if(w<best){best=w;ans.clear();}
   ans.add(mask);return;
  }
  for(let i=0;i<24;i++)if(q>>i&1)branch(mask|1<<i);
 }
 branch(0);
 console.log({p,S,badCount,types:D.size,minimal:B.length,best,count:ans.size});
}
```
Expected cases: [{"p":19,"S":17,"nb":3110,"types":1164,"minimalMasks":9,"best":7,"count":1},{"p":43,"S":18,"nb":2144,"types":989,"minimalMasks":33,"best":7,"count":12}]

The exact lower bound is a finite hitting-set statement. Each failing tape contributes the set of tests that could reject it, and any guard bank must intersect every such set. Taking inclusion-minimal sets loses no constraint. This is a sparsification of wheel filtering, not a proof of indefinite prime renewal.
