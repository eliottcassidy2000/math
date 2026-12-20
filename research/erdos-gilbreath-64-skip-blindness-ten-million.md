# Skip blindness of the Gilbreath append wall: 64 omissions through 30 million

Extend [Littlewood's five-omission census](https://github.com/eliottcassidy2000/math/blob/1856f2a243f5b3dbdef5e40136010a77cff84106/research/littlewood-gilbreath-five-skip-blindness-through-ten-million.md) to **every omission count from 1 to 64**, with both the genuine prefix endpoint and the proposed later prime at most **30 million**. At 64 omissions there are exactly **501** rejections, and the last prefix endpoint that rejects is **4,363**. Across the whole range, no prefix ending at a prime larger than 4,363 can detect any of these skips from its next leading wall alone. This is a finite exact check, not a prime adjacency theorem or a proof of Gilbreath.

For each k, the first line below gives the total count at exactly k omitted primes; the second gives the last rejected prefix endpoint.
```
k=1,…,64
counts: 4,8,13,20,23,26,32,34,40,46,53,58,64,77,84,94,97,105,112,122,133,138,145,153,159,164,177,186,195,200,206,213,223,234,243,248,257,264,267,282,289,301,312,322,331,342,356,367,379,389,397,404,413,422,424,430,434,440,448,454,462,473,487,501
last:   19,43,53,109,181,181,199,283,283,283,463,467,491,509,509,661,661,691,761,839,887,887,887,1039,1307,1307,1307,1307,1307,1307,1583,1759,1759,1831,1913,1913,2293,2293,2293,2351,2351,2351,2351,2789,2801,2861,2927,2971,2971,2971,3061,3061,3373,3373,3373,3373,3373,3697,3697,3877,3877,4099,4157,4363
```

## Binary-tail speedup and exactness

Use the known hole-free append certificate from the predecessor: for the endpoint's right column the allowed half-gap interval is [0,1+S]. For an entry v>1, a sufficient lower bound on full S is the sum preceding v in shallow-to-deep order, plus 2v−1. Once the whole array is binary, all subsequent entries are at most 1 and no further hole inequality is possible. The binary depth here is 134.

Index each row by its right endpoint j; this makes the next binary row at j the XOR of the current row at j and the current row at j−1. Store 32 endpoints in one word and accumulate their column sums by using one bit plane per carry digit. A whole word of new entries adds to the counters at once; indices before the diagonal are masked. The integer prefix before binary depth is computed by ordinary absolute differences. At depth 1,536 each incomplete column already accepts the largest available proposal with at most 64 omissions. Since the interval is unbroken and proposals are ordered, all the smaller proposals at that prefix pass too. Complete columns are tested against their full sum, so a reported rejection is exact. There are no undecided cases. In the initial 10-million run the unresolved counts at depths 512,768,1024,1280 were 651273,538886,84010,296. The larger 30-million run becomes binary at **161** and has 9,702, 10, and 0 unresolved proposals at depths 1,280, 1,536, and 1,792. Thus the larger run independently certifies all 64 counts and last endpoints unchanged. The depth 1,536 in the preceding sentence refers to the 10-million run.

```js
function census(N,K,D,steps){
 const w=new Uint8Array(N+1),p=[];for(let j=2;j<=N;j++)if(!w[j]){p.push(j);for(let k=j*j;k<=N;k+=j)w[k]=1;}
 const L=p.length-2,R=Int16Array.from(p.slice(2),(x,i)=>(x-p[i+1])/2),S=new Int32Array(L),B=new Int32Array(L);let bd=0;for(;;bd++){
   let max=0;for(let i=0,j=bd;j<L;i++,j++){const v=R[i];if(v>max)max=v;if(v>1)B[j]=Math.max(B[j],S[j]+2*v-1);S[j]+=v;}
   if(max<=1)break;
   for(let i=0;i<L-bd-1;i++)R[i]=Math.abs(R[i+1]-R[i]);
 }
 const words=Math.ceil(L/32), row=new Uint32Array(words),plane=Array.from({length:Math.ceil(Math.log2(D+1))},()=>new Uint32Array(words));
 for(let j=bd;j<L;j++)if(R[j-bd])row[j>>>5]|=1<<(j&31);
 const checkpoints=[];
 function audit(d){
   const sums=S.slice();for(let j=bd+1;j<L;j++)for(let z=0;z<plane.length;z++)sums[j]+=((plane[z][j>>>5]>>>(j&31))&1)<<z;
   let holes=0,unresolved=0,last=-1;
   for(let j=0;j<L;j++)if(sums[j]<B[j])holes++;
   for(let i=d+3;i+2<p.length;i++)if((p[Math.min(i+K+1,p.length-1)]-p[i])/2>sums[i-2]+1){unresolved++;last=p[i];}
   checkpoints.push({d,holes,unresolved,last});
   if(unresolved||holes)return null;
   const count=Array(K+1).fill(0),lastP=Array(K+1).fill(0);
   for(let i=1;i<=d+2&&i+2<p.length;i++){
     let cap=1+(i===1?0:sums[i-2]);
     for(let k=1;k<=K&&i+k+1<p.length;k++)if((p[i+k+1]-p[i])/2>cap){count[k]++;lastP[k]=p[i];}
   }
   return {N,K,d,bd,checkpoints,counts:count.slice(1),last:lastP.slice(1)};
 }
 for(let d=bd+1;d<=D;d++){
   for(let i=words-1;i>=(d-1)>>>5;i--){
     let a=(row[i]^(row[i]<<1)^(i?row[i-1]>>>31:0))|0;
     if(i===(d-1)>>>5)a&=~(1<<((d-1)&31));
     row[i]=a;
     let carry=a;for(let z=0;carry;z++){const old=plane[z][i];plane[z][i]=old^carry;carry&=old;}
   }
   if(steps.includes(d)){const out=audit(d);if(out)return out;}
 }
 return {bd,checkpoints};
}
const z=census(10000000,64,2400,[512,768,1024,1280,1536,1792,2048,2400]);
if(z.d!==1536 || z.bd!==134 || z.counts.at(-1)!==501 || z.last.at(-1)!==4363 ||
   String(z.counts.slice(0,5))!=="4,8,13,20,23")
  throw Error(JSON.stringify(z));
const big=census(30000000,64,2304,[1280,1536,1792,2048,2304]);
if(big.d!==1792 || big.bd!==161 || String(big.counts)!==String(z.counts) ||
   String(big.last)!==String(z.last))throw Error(JSON.stringify(big));
console.log(big);
```
