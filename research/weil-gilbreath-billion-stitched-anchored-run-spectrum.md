# Run lengths next to the Gilbreath wall in the stitched billion prefix

The [stitched binary frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/ac721cd4cf17776b50b878ed88be4b4895be4c0c/abstract-concepts/gilbreath-prime2-billion-stitched-binary-frontiers.md) supplies an integer fact: depth 247 of the half-gap array starting at 3→5 is binary through the final prime **999,999,937**. The replay here uses that verified frontier rather than repeating its high-cost integer scan. It independently enumerates the primes and computes the entire parity trace from the **anchored** half-gap input. Hence it measures the actual leading half-height next to the prime-2 wall, not a trace starting at 4,640,443.

| Half-gap trace, depths 247 to 50,847,531 inclusive | Exact result |
|---|---:|
| zeros | 25,423,401 |
| ones | 25,423,884 |
| longest zero run | 24 (two occurrences; first at depth 1,451,839) |
| longest one run | 22 (three occurrences; first at depth 14,410,911) |
| final bit | 1 |

A separate ordinary integer fold through depth 259 verifies that runs crossing the depth-247 cut are shorter (the longest run through depth 259 is six for each bit), so the two maxima also apply to the full certified trace starting at depth zero. In particular **24** is the longest run of divisibility by any odd prime in this anchored half-height trace, since the entire trace consists of zeros and ones. It is not the run length of the original wall, which is identically one on the verified prefix after the top value 2. The [separate moving-window result](https://github.com/eliottcassidy2000/math/blob/d92929432c04cc31d116ba423e40eb7cc49f2faf/research/gilbreath-billion-moving-window-both-parities-depth247.md) had maxima 25 and 23. Thus moving the start changes both extremal values even though the windows share most of their prime input. Neither calculation is a uniform estimate for primes or a new finite verification record.

## Word-packed replay

For any nonnegative row the parity of its absolute adjacent difference is XOR. The leading parity at depth t is therefore the XOR over all indices s bitwise contained in t, by expanding (1+X)^t in F2. The five low stages of the subset transform each act within one 32-bit machine word: mask the source half of each block, shift and XOR. All higher stages XOR whole words. The partial last word can be padded by zeros, since no index above t feeds t. The integer certificate is what changes a parity statistic into an integer statistic.

```js
function audit(cap=1e9,N=50847532){
 const B=new Uint8Array(Math.floor(Math.sqrt(cap))+1),small=[],S=1<<20,C=new Uint8Array(S);
 for(let p=3;p<B.length;p+=2)if(!B[p]){small.push(p);for(let j=p*p;j<B.length;j+=2*p)B[j]=1;}
 const W=new Uint32Array(Math.ceil(N/32));let prev=0,n=0,g=[];
 for(let lo=3;lo<=cap;lo+=2*S){
  const len=Math.min(S,1+Math.floor((cap-lo)/2)),hi=lo+2*(len-1); C.fill(0,0,len);
  for(const p of small){
   if(p*p>hi)break;
   let z=Math.max(p*p,Math.ceil(lo/p)*p);if(z%2===0)z+=p;
   for(let j=(z-lo)/2;j<len;j+=p)C[j]=1;
  }
  for(let j=0;j<len;j++)if(!C[j]){
   const p=lo+2*j;
   if(prev){const x=(p-prev)/2;if(n<247)g.push(x);if(x&1)W[n>>>5]|=1<<(n&31);n++;}
   prev=p;
  }
 }
 if(n!==N||prev!==999999937)throw Error("prime count");
 const masks=[0x55555555,0x33333333,0x0f0f0f0f,0x00ff00ff,0x0000ffff];
 for(let i=0;i<W.length;i++){let x=W[i];for(let k=0;k<5;k++)x^=(x&masks[k])<<(1<<k);W[i]=x;}
 for(let b=1;b<W.length;b*=2)for(let i=b;i<W.length;i+=2*b)
  for(let j=i;j<Math.min(i+b,W.length);j++)W[j]^=W[j-b];
 const bit=i=>(W[i>>>5]>>>(i&31))&1;
 let t=0,earlyOnes=0;
 for(;g.length;t++){if(g[0]>1||g[0]!==bit(t))throw Error("early leading term");earlyOnes+=g[0];g=g.slice(1).map((a,i)=>Math.abs(a-g[i]));}
 const best=[0,0],first=[-1,-1],recordCount=[0,0];let ones=0,last=-1,run=0;
 for(let i=t;i<N;i++){
  const x=bit(i);ones+=x;run=x===last?run+1:1;last=x;
  if(run>best[x]){best[x]=run;first[x]=i+1-run;recordCount[x]=1;}
  else if(run===best[x])recordCount[x]++;
 }
 return {N,prev,t,earlyOnes,ones,zeros:N-t-ones,best,first,recordCount,last};
}
console.log(audit());
```

The code uses about 6.1 MiB for the packed parity array and one 1 MiB sieve segment; it does not store the integer triangle. An independent replay of the initial 247 comparisons found 123 ones, all entries binary, and matched the packed trace. This connects three archive distinctions: [same-address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) requires preserving the anchor; [shared witness multiscale probes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) require the two frontier certificates to cover the same named input at their seam; [local update versus global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) separates a cheap XOR of the input from verification of height in the integer triangle.
