# The unmarked endpoint survives even two erased dense divisor tests

For the 8,388,608-gap coarse fixture, testing by all primes with any two fixed prime tests erased still **forces terminal endpoint 148,948,157**, with that endpoint not supplied. This does not say row 174 still holds: [the known 5897 × 15887 counterexample](https://github.com/eliottcassidy2000/math/blob/a995cd5f29d18b1949371f4a14f71d4b7af99f49/research/hadamard-gilbreath-row174-one-erasure-prime-power-certificate.md) defeats it. Endpoint recovery is strictly easier here than binary-row certification.

## Exact labeled reachability

For each band append, consider either allowed half-gap. An arrival prime imposes no label. A composite arrival introduces the set of its distinct prime divisors; discard it if it has more than two, or if their union with the path's previous label exceeds two. Equal positions can keep only inclusion-minimal labels. This dominance does not assume any independence: a smaller label permits every future allowed by the larger one, and every kept label has an actual prefix history. It is valid for endpoint reachability, **not** for carrying the absolute-difference diagonal.

This labels the unknown pair globally rather than allowing a new pair per composite. The two approaches generally describe different languages. It yields an exact scan for the union over all possible erased pairs.

The whole scan reached at most **four distinct positions and five position/label records**. It had 2,643,039 ambiguous layers and 1,776,958 open blocks, the longest lasting 13 ambiguous layers. At the final layer the only record was (148,948,157, empty label); this reflects dominance for endpoints, not uniqueness of the underlying tape. At rank 2^22 the endpoint is still ambiguous: 71,378,617 with label {181,394357}, and 71,378,621 with empty label. Its ambiguity does not persist at the larger cut.

The sieve cannot clip a legal position: a band choice differs by at most two half-gap units from the actual fixture value, so the position is at most the final actual endpoint plus 4N, which is below the sieve cutoff. The scan uses the actual prefix only to produce the coarse bands, not to choose a wheel endpoint.

```js
const scan=(N)=>{
const limit=Math.ceil(2*N*Math.log(2*N)), S=new Uint8Array((limit>>1)+1), lo=new Uint8Array(N), hi=new Uint8Array(N);let j=0,prev=0;
for(let p=3;p<limit;p+=2)if(!S[p>>1]){if(p*p<limit)for(let k=p*p;k<limit;k+=2*p)S[k>>1]=1;if(prev){const h=(p-prev)/2,a=h<3?h:3+4*Math.floor((h-3)/4)+((h-3)&1);lo[j]=a;hi[j]=h<3?a:a+2;if(++j===N){prev=p;break}}prev=p;}if(j!==N)throw Error("sieve");
const pp=[];for(let p=3;p<=Math.sqrt(limit);p+=2)if(!S[p>>1])pp.push(p);
function fac(x){
 if(!S[x>>1])return [0,0];
 let a=0,b=0,n=x;
 for(const q of pp){
  if(q*q>n)break;
  if(n%q)continue;
  if(a)b=q;else a=q;
  while(n%q===0)n/=q;
  if(n===1)return [a,b];
  if(!S[n>>1])return b?null:[a,n];
  if(b)return null;
 }
 if(n>1)return b?null:[a,n];return [a,b];
}
let X=[[3,0,0]],max=1,maxP=1,open=0,record=0,last=0,branches=0,peak=[],ambig=0,maxAt=[],cs=0, maxFinal=0;
for(let t=0;t<N;t++){
 const Y=[], lookup=new Map;
 for(const [p,a,b] of X){
  const l=p+2*lo[t],h=p+2*hi[t];for(const q of l===h?[l]:[l,h]){
   if(q>=limit)throw Error("sieve limit");const f=lookup.has(q)?lookup.get(q):fac(q);lookup.set(q,f);if(!f)continue;
   let c=a,d=b;
   for(const z of f)if(z&&z!==c&&z!==d){if(!c)c=z;else if(!d)d=z;else{c=-1;break;}}
   if(c<0)continue;if(d&&d<c)[c,d]=[d,c];
   const subs=(a,b,c,d)=>!a||(!b&&(a===c||a===d))||(a===c&&b===d);
   if(Y.some(y=>y[0]===q&&subs(y[1],y[2],c,d)))continue;
   for(let k=Y.length-1;k>=0;k--)if(Y[k][0]===q&&subs(c,d,Y[k][1],Y[k][2]))Y.splice(k,1);
   Y.push([q,c,d]);
  }
 }
 if(!Y.length)throw Error("empty "+t);
 const r=new Set(Y.map(x=>x[0])).size;
 if(r===1){X=[Y[0]];if(X[0][1]!==0||X[0][2]!==0)throw Error("singleton not supported by actual "+t);
  if(open){branches++;if(open>record){record=open;peak=[t+1-open,t+1];}open=0;}last=t+1;
 }else{X=Y;open++;ambig++;}
 if(r>maxP)maxP=r;
 if(Y.length>max){max=Y.length;maxAt=[t+1,r,Y.slice()];}
 if((t+1)%2097152===0||t+1===N)console.log({t:t+1,max,maxP,record,branches,ambig,open,last,ending:X,prime:prev});
}
return {N,prime:prev,endpoint:X,last,max,maxP,record,branches,ambig,maxAt,peak};
};
const z=scan(8388608);
if(z.endpoint.length!==1||z.endpoint[0][0]!==148948157||z.max!==5||z.maxP!==4||z.record!==13||z.branches!==1776958||z.ambig!==2643039)throw Error(JSON.stringify(z));
```
