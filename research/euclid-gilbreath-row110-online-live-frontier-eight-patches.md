# Online exact-patch acquisition for the row-110 seed

On the first 262,144 odd-prime half-gaps ending at 3,681,151, this left-to-right query policy leaves **77,840 magnitudes unqueried even during mask selection**. It makes 184,304 exact magnitude queries. It starts with two-value bands and parity everywhere, including {1,3} and {2,4} for small gaps. Every one of the 2^77840 completions preserves the entire row 110, the earlier leading wall and a fully binary row by 112.

This is a different, exhaustive-patch verification method rather than a larger quota result than [Gauss's 109,517-unread online interval bank](https://github.com/eliottcassidy2000/math/blob/534888b9172107a6579c1a43de01eb54c5efcdbe/research/gauss-gilbreath-row110-online-109517-unread.md), whose palette also fixes 1 and 2. A separate [offline mask and lower-endpoint replay](https://github.com/eliottcassidy2000/math/blob/c12394d3c4e9612f790b70e9967a8fb8792ecbf4/research/euclid-gilbreath-row110-eight-patch-live-frontier.md) verifies 80,872 coarsened sites in this same all-two-choice palette but can design the mask with full data.

## Acquisition rule

At the next eight untouched consecutive positions, try all 255 nonreference assignments. Use the lower endpoint as reference. At each row trim the local rectangle to the union of cells that still differ on some branch. To take one more step, query only the new raw positions needed for the outside parent on the right of that rectangle; positions to the left are already acquired or are lower representatives of an earlier accepted patch. Stop when every branch dies; cap trials at 55 rows. A failed trial pays for the eight exact readings. Successful patches are never queried.

For a current changed row interval [l,r] at depth d−1, only child sites [l−1,r] can change. Every such child's backward cone ends at or below raw index r+d. The policy reserves this whole rightward reach before another patch can begin. Thus no later patch can affect a live update of an earlier patch. For the discarded states and earlier left patches, induction on depth gives equality with the reference on every update where the tested patch is absent, and equality with the isolated computation where it is present. Checking the wall during each accepted patch and outside patches on the completed lower-reference tape proves the result for all completions. This is the multi-gap live-frontier version of [Hardy's online acquisition test](https://github.com/eliottcassidy2000/math/blob/66ec1d69bfdbfcb0f8b4dac7440da6c39e5a52a2/research/hardy-gilbreath-row110-online-gap-query-policy.md).

## Replay

```js
function acquire(base,oracle){
 const N=base.length,K=8,T=55,status=new Uint8Array(N);base=base.slice();
 let reads=0;
 function ask(i){if(i<0||i>=N||status[i])return;status[i]=1;base[i]=oracle(i);reads++}
 function apex(i,n){let a=base.slice(i,i+n);for(let l=n-1;l>0;l--)for(let j=0;j<l;j++)a[j]=Math.abs(a[j+1]-a[j]);return a[0]}
 function certificate(k){
  let Q=[],ref=base.slice(k,k+K),lo=k,hi=k+K-1,asked=hi;
  for(let m=1;m<1<<K;m++)Q.push(ref.map((v,j)=>v+2*(m>>j&1)));
  for(let d=1;d<=T;d++){
   const l=Math.max(0,lo-1),r=Math.min(hi,N-d-1),need=Math.min(N-1,r+d);
   for(;asked<need;)ask(++asked);
   const left=l<lo?apex(l,d):0,right=r+1>hi?apex(r+1,d):0;
   function step(a){let v=new Uint8Array(r-l+1);for(let j=l;j<=r;j++)
    v[j-l]=Math.abs((j+1>hi?right:a[j+1-lo])-(j<lo?left:a[j-lo]));return v;}
   ref=step(ref);if(!l&&ref[0]>1)return 0;
   let V=[],H=new Set(),mi=r-l+1,ma=-1;
   for(const a of Q){
    const b=step(a);if(!l&&b[0]>1)return 0;
    let diff=false;for(let j=0;j<b.length;j++)if(b[j]!==ref[j]){
     diff=true;mi=Math.min(mi,j);ma=Math.max(ma,j);
    }
    if(diff){const h=String.fromCharCode(...b);if(!H.has(h)){H.add(h);V.push(b);}}
   }
   if(!V.length)return d;
   lo=l+mi;hi=l+ma;Q=V.map(v=>v.slice(mi,ma+1));ref=ref.slice(mi,ma+1);
  }
  return 0;
 }
 let banks=[],failed=0;
 for(let k=0;k<N;){
  if(status[k]){k++;continue;}
  if(k+K>N||status.slice(k,k+K).some(Boolean)){ask(k++);continue;}
  const d=certificate(k);
  if(d){for(let j=k;j<k+K;j++)status[j]=2;banks.push([k,d]);}
  else {for(let j=k;j<k+K;j++)ask(j);failed++;}
  k+=K;
 }
 if(reads+K*banks.length!==N)throw Error("query ledger");
 let x=base.slice(),y=new Uint8Array(N),mp=[0,0];
 for(let d=0;d<=112;d++){
  if(x[0]>1)throw Error(["wall",d]);
  if(d===110)for(let i=0;i<N-d;i++)mp[i&1]=Math.max(mp[i&1],x[i]);
  if(d===112){for(let i=0;i<N-d;i++)if(x[i]>1)throw Error(["binary",i]);break;}
  for(let j=0;j<N-d-1;j++)y[j]=Math.abs(x[j+1]-x[j]);[x,y]=[y,x];
 }
 return {reads,banks,failed,mp};
}
const N=262144,S=new Uint8Array(3900000),P=[];
for(let i=2;i<S.length&&P.length<N+2;i++)if(!S[i]){
 P.push(i);for(let j=i*i;j<S.length;j+=i)S[j]=1;
}
if(P.at(-1)!==3681151)throw Error("prime prefix");
const raw=Uint8Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2);
const lower=raw.map(x=>x-((x%4===0||x%4===3)?2:0));
const V=acquire(lower,i=>raw[i]);
if(V.reads!==184304||V.banks.length!==9730||V.failed!==432||V.mp.join()!=="2,1")throw Error("run totals");
```

The acquisition sees the input bands and its oracle responses only. This finite rooted result does not give a rule for finding good seeds indefinitely.
