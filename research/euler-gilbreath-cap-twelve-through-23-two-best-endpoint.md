# Cap twelve also falls to 178 in lane zero on the wheel through 23

The [cap-eleven wheel refinement](https://github.com/eliottcassidy2000/math/commit/6669216d75adff7c9e0b2df593c8240b91f3f3ae) gives 178 in lane zero. At cap twelve the exact matching wheel vector is **(178,25,13)**. Thus increasing the cap adds two transitions in lane one but none in lanes zero or two for this wheel. These are upper bounds for consecutive primes, not occurrence claims.

The replay drops the full predecessor scan. For each physical endpoint, last two gaps and lane, retain the best length and its last third-row value, and the best length with a different value. A next transition excludes exactly one previous value, so the two best distinct values suffice; an equal-value update only changes the corresponding maximum. States of length zero are allowed for any legal three-gap start. This replaces a predecessor loop over all gaps with one lookup. Use a bitset of allowed incoming gaps at each site; below is the full replay for cap twelve.

```js
function laneDP(H,l,r,good){
 const K=H+1,S=3*K*K, rows=Array.from({length:K},()=>({
   a:new Int32Array(S).fill(-1),b:new Int32Array(S).fill(-1),label:new Int32Array(S).fill(-1)
 }));
 const best=[0,0,0], link=new Int32Array(r-l+1);
 for(let i=l;i<=r;i++)if(good(i)){
   for(let c=1;c<=H&&i-c>=l;c++)if(good(i-c))link[i-l]|=1<<c;
 }
 for(let i=l;i<=r;i++){
   const row=rows[i%K];row.a.fill(-1);row.b.fill(-1);row.label.fill(-1);
   for(let C=link[i-l];C;C&=C-1){const c=31-Math.clz32(C&-C), j=i-c, old=rows[j%K];
    for(let B=link[j-l];B;B&=B-1){const b=31-Math.clz32(B&-B), k=j-b;
     for(let A=link[k-l];A;A&=A-1){const a=31-Math.clz32(A&-A);
      const y=Math.abs(Math.abs(a-b)-Math.abs(b-c)),m=y%3,key=3*(a*K+b)+m;
      const z=1+(old.label[key]===y?old.b[key]:old.a[key]),q=3*(b*K+c)+m;
      if(z>best[m])best[m]=z;
      if(row.label[q]===y){if(z>row.a[q])row.a[q]=z;}
      else if(z>row.a[q]){row.b[q]=row.a[q];row.a[q]=z;row.label[q]=y;}
      else if(z>row.b[q])row.b[q]=z;
     }
    }
   }
 }
 return best;
}
const base=[3,5,7,11,13,17],W=base.reduce((a,b)=>a*b,1);
const good=Uint8Array.from({length:W},(_,i)=>+base.every(p=>i%p));
const use=(H,l,r,p=-1,q=-1)=>laneDP(H,l,r,i=>good[i%W]&&i%19!==p&&i%23!==q);
function segs(H){
 const out=[];let last=-1,start=-1;
 for(let i=0;i<=2*W;i++)if(good[i%W]){
  if(last>=0&&i-last>H){if(start>=0&&start<W)out.push([start,last]);start=i;}
  last=i;
 }
 return out;
}
const H=12,roots=segs(H).map(([l,r])=>[l,r,use(H,l,r)]).sort((a,b)=>b[2][0]-a[2][0]);
let best=[0,0,0],calls=[0,0],witness=[];
for(const [l,r,B] of roots){
 if(B.every((v,i)=>v<=best[i]))continue;
 const states=Array.from({length:19},(_,p)=>[p,use(H,l,r,p)]).sort((a,b)=>b[1][0]-a[1][0]);
 calls[0]+=19;
 for(const [p,b] of states){
  if(b.every((v,i)=>v<=best[i]))continue;
  for(let q=0;q<23;q++){
   const z=use(H,l,r,p,q);calls[1]++;
   for(let i=0;i<3;i++)if(z[i]>best[i]){best[i]=z[i];witness[i]=[l,r,p,q];}
  }
 }
}
if(best.join()!=="178,25,13"||calls.join()!=="38,483")throw Error([best,calls]);
console.log({best,calls,witness});
```

The lane-zero maximum is found in the segment [19064,236191], omitting 10 modulo 19 and 3 modulo 23. Both later maxima are found in the same segment omitting 3 modulo 19 and 0 modulo 23; those are existence certificates for the wheel phases only. The old segment cuts are uncrossable, and their translations supply every phase pair by CRT. The small prime starts through 23 were checked in the linked cap-eleven note independently of cap. Thus the wheel gives the asserted prime upper bounds, without a Dickson inference.
