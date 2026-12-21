# All 18-bit literal Gilbreath words on actual consecutive primes

**Unconditional finite census, not the leading-column conjecture.** Extending the [4,096-word depth-32 census](https://github.com/eliottcassidy2000/math/blob/06a947060f805125e0eed866cedb9e91a7e95e9d/research/littlewood-gilbreath-exact-binary-full-shift-and-4096-prime-words.md), all **262,144** binary words of length 18 occur as exact half-gap-height outputs on consecutive primes below 60 million with start prime **59 mod 60**, if the depth can vary from **24 to 45**. All length-17 words are certified using depths 24–34, and length-16 words using depths 24–29. Depth remains a marked coordinate; this does not claim all 18-bit words can be found in one fixed row under the phase restriction.

Without fixing the start phase, **all 131,072 length-17 words occur at the single depth 32** with witnessed endpoints at most **38,541,473**. All 65,536 length-16 words at that same depth have witnessed endpoints at most **13,478,869**. With lengths through 18, the two unrestricted depths 30 and 31 suffice together.

## Exact integer method

Build the entire sorted list of odd primes by the sieve of Eratosthenes. Divide its first differences by two; this is integral. Take further absolute differences in place, **never reducing a height modulo two**. In the output scanner, maintain the exact number of heights greater than one in the rolling window. Only when this number is zero can the binary mask be used. Prefixes for the small widths are read from the full binary 18-cell windows and therefore retain their exact integer interpretation. Omitting short prefixes without a binary extension can only make this census more conservative, so the reported endpoints are sufficient ceilings, not claimed optimal. Within one row a witness is indexed by its starting prime; the two opposed endpoints of the input are exactly d+L−1 prime positions apart.

A phase-restricted coverage trajectory:

| Largest depth used (starting at 24) | Length 16 | Length 17 | Length 18 |
| ---: | ---: | ---: | ---: |
| 24 | 55194 | 78909 | 96858 |
| 28 | 65534 | 130261 | 241844 |
| 29 | 65536 | 130831 | 250831 |
| 32 | 65536 | 131067 | 260361 |
| 34 | 65536 | 131072 | 261646 |
| 40 | 65536 | 131072 | 262135 |
| 45 | 65536 | 131072 | 262144 |

## Exact standalone replay

```js

function scan(N,L,phaseOnly,maxDepth,minDepth=24){
 const composite=new Uint8Array(1+Math.floor(N/2));
 const p=new Int32Array(1+Math.ceil(1.27*N/Math.log(N)));let n=0;
 for(let q=3;q<=N;q+=2)if(!composite[q>>1]){p[n++]=q;if(q*q<=N)for(let j=q*q;j<=N;j+=2*q)composite[j>>1]=1;}
 const a=new Uint16Array(n-1),phase=new Uint8Array(n);
 for(let j=0;j<n-1;j++){const z=(p[j+1]-p[j])/2;if(z>65535)throw Error();a[j]=z;phase[j]=+(p[j]%60===59);}
 const size=1<<L,mask=size-1,fixed=new Uint8Array(size),joined=new Uint8Array(size),proj=[new Uint8Array(size>>1),new Uint8Array(size>>2)],jp=[new Uint8Array(size>>1),new Uint8Array(size>>2)];
 let total=0,ends=-1,records=[],jointCounts=[0,0],jointEnds=[0,0];
 for(let d=1;d<=maxDepth;d++){
  if(d>=minDepth){
   fixed.fill(0);proj[0].fill(0);proj[1].fill(0);
   let b=0,w=0,c=0,end=0,fcounts=[0,0],fends=[0,0],last=-1,lasts=[-1,-1];
   for(let j=0;j<n-d;j++){
    const x=a[j];b+=+(x>1);w=((w<<1)|(x&1))&mask;
    if(j>=L)b-=+(a[j-L]>1);
    if(j>=L-1&&!b&&(!phaseOnly||phase[j-L+1])){
     if(!fixed[w]){fixed[w]=1;c++;end=p[j+d];}
     if(!joined[w]){joined[w]=1;total++;ends=Math.max(ends,p[j+d]);last=w;}
     for(let i=0;i<2;i++){const z=w>>(i+1);
      if(!proj[i][z]){proj[i][z]=1;fcounts[i]++;fends[i]=p[j+d-i-1];}
      if(!jp[i][z]){jp[i][z]=1;jointCounts[i]++;jointEnds[i]=Math.max(jointEnds[i],p[j+d-i-1]);lasts[i]=z;}
     }
    }
   }
   records.push([d,c,...fcounts,total,...jointCounts,end,...fends,ends,...jointEnds,last,...lasts]);
   if(total===size&&c===size)break;
  }
  for(let i=0;i<n-d-1;i++)a[i]=Math.abs(a[i+1]-a[i]);
 }
 return records;
}

const a=scan(60000000,18,true,45), b=scan(60000000,18,false,32,30);
if(a.find(x=>x[6]===65536)[0]!==29||a.find(x=>x[5]===131072)[0]!==34||
 a.find(x=>x[4]===262144)[0]!==45||b[1][4]!==262144||
 b[2][2]!==131072||b[2][3]!==65536||b[2][8]!==38541473||b[2][9]!==13478869)
 throw Error("census");
```

This establishes literal bulk universality on the named finite range. The separate [two-residue Dickson construction](https://github.com/eliottcassidy2000/math/blob/d166c43b47b495c1a1c25e098f4d0d400ac08f17/research/riemann-gilbreath-two-residue-shores-positive-runs.md) applies to arbitrary word length at any fixed depth at least three but is conditional. Neither controls the leading difference at the prime 2.
