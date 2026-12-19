# Rounded gap buckets save lower bits in the wall-free Gilbreath audit

[Hadamard's adaptive-precision reader](https://github.com/eliottcassidy2000/math/blob/94b5b80fa4fcb174c455f7c314007aeb25f478db/research/hadamard-gilbreath-adaptive-source-precision.md) uses reported rounded caps only as upper bounds. If the report is certified to be the **least power-of-two upper bound, clipped at 36**, it supplies a lower bound as well. With those bucket labels and source parities already supplied, **5,309 extra source bits and zero interior queries** certify this finite panel. Another schedule uses **8,973 off-wall queries and zero more source bits**, still with the supplied buckets and parities. Both certify binary reset at row 64. In the second scheme the last query is at row 21.

This distinction is essential: a bare safe upper bound does not imply its preceding bucket boundary. The numbers cannot be substituted if those reports are upper-only. Neither bucket labels nor parities are counted as free in a proof about actual consecutive primes; these are stated inputs to the finite audit.

## Use the full dyadic label

For a positive source half-gap x, if the reported label c is the least power of two ≥x, then floor(c/2)<x≤c. A clipped report of 36 means 33≤x≤36, since a value ≤32 would have a smaller dyadic label. Intersect each interval with the supplied parity. For the given tape, there are:

| Bucket cap | Sites | Extra bits/site to identify the gap |
|---:|---:|---:|
| 1 | 1,053 | 0 |
| 2 | 1,053 | 0 |
| 4 | 2,343 | 0 |
| 8 | 2,318 | 1 |
| 16 | 1,282 | 2 |
| 32 | 142 | 3 |
| 36 | 1 | 1 |

The last column sums to 5,309 queries; the identified source tape then needs no queried wall or interior colors. This is an exact cost for reading every gap separately by this code, not an optimality claim for verifying the wall. If the global maximum 36 is also supplied as *attained*, rather than merely as a ceiling, its unique bucket fixes that site and saves its one bit; the replay does not take this extra input.

Keeping the full bucket support rather than identifying each gap also works. A six- or ten-level cone assigns one integer to each named cell, so every true fold remains in the local supports. Whenever an eligible bit distinguishes possible off-wall values, intersect the support with its reported bit. Wall sites are never queried. The first all-binary row is exact by the same support computation; thereafter absolute differences agree with binary XOR. This yields the alternate source-free-within-the-buckets replay. The input requirements, unlike the [nine-read measured-color certificate](https://github.com/eliottcassidy2000/math/blob/219db889d6a4851bec305514267b7db64efbbafe/research/heraclitus-gilbreath-shared-diamond-nine-mixed-source-certificate.md), do not include the entire measured mod-8 interior.

Archive links: [positive-entry closure](https://github.com/eliottcassidy2000/math/blob/4d29655a078637805eb4ca12fd3144eeae93c32c/research/gauss-gilbreath-positive-source-closure-73-reads.md) is the arithmetic case of adding the implied lower face early; [marked read roles](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md) keep the report semantics separate from the proposed algorithm; [Hadamard's adaptive precision](https://github.com/eliottcassidy2000/math/blob/94b5b80fa4fcb174c455f7c314007aeb25f478db/research/hadamard-gilbreath-adaptive-source-precision.md) supplies the exact shared-cone verification. The only change to its data model is explicitly retaining the bucket floor when the label justifies it.

## Replay

```js
const out=(()=>{

const K=8192,S=100000,is=new Uint8Array(S),p=[];
for(let n=2;p.length<K+2;n++) if(!is[n]) {p.push(n);for(let j=n*n;j<S;j+=n)is[j]=1;}
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2)),H=Math.max(...a),ar=a.slice(), rows=[Uint8Array.from(a,x=>x&63)];
for(let t=1;t<132;t++){let row=new Uint8Array(K-t);for(let i=0;i<K-t;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);row[i]=ar[i]&63;}rows.push(row);}


function pass(d,m,capOnly,srcM=m,mode=0){
 const W=20,R=d+1,rowsV=Array.from({length:R},()=>new Uint8Array(K*W)),n=rowsV.map(()=>new Uint8Array(K)),lo=rowsV.map(()=>new Int32Array(K)),hi=lo.map(()=>new Int32Array(K));
 function put(row,i,v){rowsV[row][i*W+n[row][i]++]=v;if(v<32)lo[row][i]|=1<<v;else hi[row][i]|=1<<(v-32);}
 let sbits=0;
 for(let i=0;i<K;i++){
  const cm=Math.min(H,2**Math.ceil(Math.log2(a[i]))),cl=Math.ceil(Math.log2(cm)),M=typeof srcM==="number"?srcM:srcM[cl]; 
  const floor=cm===36?33:Math.floor(cm/2)+1;let v=[];for(let z=floor;z<=cm;z++)if((z&1)===(a[i]&1))v.push(z);
  let unread=M-2;
  while(unread){let best=0,score=0;
   for(let b=2;b<M;b<<=1)if(unread&b){
    const o=v.filter(x=>x&b).length,sc=Math.min(o,v.length-o);
    if(sc>score){score=sc;best=b;}
   }
   if(!best)break;unread^=best;sbits++;v=v.filter(z=>(z&best)===(a[i]&best));
  }
  for(const z of v)put(0,i,z);
 }
 const wave=Array.from({length:d+1},()=>new Uint8Array(d+1)),mark=new Int32Array(H+1),out=new Uint8Array(H+1);
 let stamp=0,bits=0,last=0,bad=0,first=0;
 for(let t=1;t<rows.length;t++){
   let apex=t%R,mid=(t-1)%R,k=Math.min(t,d),base=(t-k)%R,rowMax=0;
   for(let i=0;i<K-t;i++){
     let len=0;
     for(let j=0;j<n[mid][i];j++)for(let b=0;b<n[mid][i+1];b++){
      let z=Math.abs(rowsV[mid][i*W+j]-rowsV[mid][(i+1)*W+b]);
      if(mark[z]===stamp+1)continue;mark[z]=stamp+1;out[len++]=z;
     }
     ++stamp;
     if(len>1&&k>1){
       let left=len;
       function go(j){
         const pos=i+j;
         again:for(let u=0;u<n[base][pos];u++){
          let z=rowsV[base][pos*W+u];wave[j][0]=z;
          for(let f=1;f<=j;f++){
           z=Math.abs(wave[j-1][f-1]-z);wave[j][f]=z;if(f===k)break;
           const r=(base+f)%R,b=pos-f;if(!(z<32?lo[r][b]&(1<<z):hi[r][b]&(1<<(z-32))))continue again;
          }
          if(j===k){if(mark[z]===stamp){mark[z]=-stamp;if(!--left)return true;}}
          else if(go(j+1))return true;
         }
         return false;
       }
       go(0);let v=0;for(let j=0;j<len;j++)if(mark[out[j]]===-stamp)out[v++]=out[j];len=v;
     }
     const real=rows[t][i];
     if(i>0){
       let unread=m-2;
       while(unread){
         let best=0,score=-1;
         for(let b=2;b<m;b<<=1)if(unread&b){
          let ones=0;for(let j=0;j<len;j++)if(out[j]&b)ones++;
          const s=Math.min(ones,len-ones);
          if(s&&(mode===0?!best:s>score)){score=s;best=b;}
         }
         if(!best)break;
         bits++;last=t;unread^=best;
         let z=0;for(let j=0;j<len;j++)if((out[j]&best)===(real&best))out[z++]=out[j];len=z;
       }
     }
     n[apex][i]=0;lo[apex][i]=0;hi[apex][i]=0;
     let mx=0,has=false;for(let j=0;j<len;j++){const z=out[j];put(apex,i,z);mx=Math.max(mx,z);has||=z===real;}
     if(!has||len>=W)throw Error([d,m,capOnly,t,i]);
     rowMax=Math.max(rowMax,mx);if(!i&&mx>1){bad++;if(!first)first=t;}
   }
   if(rowMax<=1)return {d,m,capOnly,srcM,mode,total:bits+sbits,sbits,bits,last,bad,first,reset:t};
 }
 return {d,m,capOnly,srcM,mode,total:bits+sbits,sbits,bits,last,bad,first,reset:null};
}


return [[6,16,[2,2,8,8,16,16,16]],[8,16,[2,2,8,8,16,16,16]],[8,16,[2,2,2,2,8,8,8]],[10,16,2]].map(([d,m,src])=>pass(d,m,3,src,1));
})();
if(out[0].total!==5309||out[0].bits!==0||out[3].bits!==8973||out.some(x=>x.bad||x.reset!==64))throw Error("replay");
console.log(out);
```

## Uniform-by-bucket policy check

Under the same six-level cone, max interior modulus 16 and balanced bit selection, I replayed all 96 distinct policy candidates with source modulus ceilings 2 or 4 at cap 8, 2/4/8 at cap 16, and 2/4/8/16 at caps 32 and 36. The smaller caps are fixed by parity. All 96 certify, and the smallest total is 5,309, attained by 3 policies that identify the entire source. This is only a minimum in this specific menu, not over selective reads within a bucket. For example, skipping the one source bit at cap 36 costs two off-wall bits and raises the total to 5,310. The following can replace the return-test at the end of the replay's inner function:

```js
let out=[];for(const u of [2,4])for(const v of [2,4,8])for(const w of [2,4,8,16])for(const z of [2,4,8,16]){
 const r=pass(6,16,3,[2,2,2,u,v,w,z],1);if(!r.bad&&r.reset===64)out.push(r);
}
out.sort((a,b)=>a.total-b.total||a.bits-b.bits);return {n:out.length,top:out.slice(0,12),baseline:pass(10,16,3,2,1)};
```
