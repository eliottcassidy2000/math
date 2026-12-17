# Exact five- and six-bit first-drop minima through two billion

Using the existing first-drop controls (two five-gap windows sharing first two and last gaps, equal sum, equal top residues modulo 2^s, identical full valuation triangle, and distinct positive first drops at depths at least two), an uncapped scan of all **98,222,286 odd primes through 2,000,000,000** gives:

| Preserved bits | Minimum full physical span | First and second starts | Middle transfer |
|---:|---:|:---|---:|
| 5 | 4,760 | 1,132,339,301 and 1,132,343,921 | 32 |
| 6 | 14,973,002 | 1,518,612,671 and 1,533,585,461 | 64 |
| 7 or more | no match | | |

The five-bit rows are (1,14,16,35,4) and (1,14,48,3,4), first drops 2 and 3; the six-bit rows are (1,14,6,82,3) and (1,14,70,18,3), also drops 2 and 3. Both windows of both records were independently trial-divided from their marked start through their sixth prime. Their start index separations are 219 and 708,275. The reduction from the [one-billion minima](https://github.com/eliottcassidy2000/math/blob/1cb141689824ba1261efa81bbbdcf1bf14a2ca91/research/gilbreath-actual-six-bit-first-drop-pair-through-one-billion.md) is real: an independent replay of that cap recovered the same 15,610 and 70,861,976 minima as [the earlier scans](https://github.com/eliottcassidy2000/math/blob/8cb18ce905f60e695e7dc3e54653c0f82112f13e/research/gilbreath-actual-first-drop-span-billion-156-and-15610.md).

There are 339,407 qualifying ordered-by-time pairs at five bits, and 167 at six bits, including repeats of a physical window in different pairs. These are all pairs at their indicated minimum precision, not just the records or candidates compared to the latest start. For seven bits just 138 windows pass the positivity/drop test and the necessary middle-sum bound; none pairs. A pair with more preserved bits would also pass seven.

## Replay and two ledgers

The key and latest start per drop depth are exact for minimum span by the [100-million proof](https://github.com/eliottcassidy2000/math/blob/021896c80cca6ccf10a8ad18c333d1244458c576/research/weil-gilbreath-actual-first-drop-pairs-minimum-through-100-million.md). To count all pairs add the prior multiplicity for each differing drop depth, not just 1 for its latest occurrence. Keeping the two ledgers avoids mistaking 145 latest-start comparisons for the 167 actual pairs at six bits. The segment sieve preserves its prime index and five-gap ring across segment boundaries. The middle-sum cap is again only the necessary M≥2^s+2; no span or start-index cap is applied.

```js
const scan=N=>{
 const bp=[];for(let p=3;p*p<=N;p+=2)if(bp.every(q=>p%q))bp.push(p);
 const P=new Int32Array(8),g=new Int16Array(8),block=1<<20,tab=Array.from({length:16},()=>new Map),best=Array(16).fill(null),eligible=Array(5).fill(0),hits=Array(16).fill(0),used=Array(16).fill(0);let m=-1,last=0,max=0;const rec=[],all=Array(16).fill(0);
 const v=x=>x===0?99:31-Math.clz32(x&-x);
 for(let lo=3;lo<=N;lo+=2*block){
  const len=Math.min(block,1+Math.floor((N-lo)/2)),hi=lo+2*(len-1),sieve=new Uint8Array(len);
  for(const p of bp){if(p*p>hi)break;let u=Math.max(p*p,Math.ceil(lo/p)*p);if(u%2===0)u+=p;for(let j=(u-lo)/2;j<len;j+=p)sieve[j]=1;}
  for(let j=0;j<len;j++)if(sieve[j]===0){
    const p=lo+2*j;if(m>=0){const u=(p-last)/2;if(u>=32768)throw Error("gap overflow");g[m&7]=u;max=Math.max(max,u);}
    P[++m&7]=p;last=p;if(m<5)continue;
    const i=m-5,a=g[i&7],b=g[(i+1)&7],x=g[(i+2)&7],y=g[(i+3)&7],e=g[(i+4)&7],M=x+y;
    if(M<34||b<2*a)continue;
    const A=[a,b,x,y,e];let W=A,old=a,drop=0,D=[];
    for(let depth=0;W.length;depth++){
      if(!drop&&depth&&W[0]<old){if(depth<2||!W[0]){drop=-1;break;}drop=depth;}
      old=W[0];for(let t of W)D.push(v(t));W=W.slice(1).map((t,j)=>Math.abs(t-W[j]));
    }
    if(drop<=0)continue;eligible[drop]++;
    const start=P[i&7],key=[a,b,M,e,...D].join(",");
    for(let s=5;2**s<=M-2;s++){
      used[s]++;const k=key+":"+x%2**s,T=tab[s];let sig=T.get(k);if(!sig){sig=Array(6).fill(null);sig[5]=[0,0,0,0,0];T.set(k,sig);}
      for(let h=2;h<=4;h++)if(h!==drop&&sig[h]){hits[s]++;all[s]+=sig[5][h];let [first,ind,B]=sig[h],span=p-first;if(!best[s]||span<best[s][0]){best[s]=[span,first,start,p,i-ind,B,A,h,drop];if(s>=6)rec.push([s,best[s]]);}}
      sig[drop]=[start,i,A];sig[5][drop]++;
    }
  }
 }
 return {N,max,rec,all:all.slice(5,10),n:m+1,last,eligible,best:best.slice(5,10),hits:hits.slice(5,10),used:used.slice(5,10)};
};
const trial=(a,B)=>{let z=[];for(let p=a;p<=a+2*B.reduce((s,x)=>s+x,0);p+=2){let prime=true;for(let q=3;q*q<=p;q+=2)if(p%q===0){prime=false;break;}if(prime)z.push(p)}if(z.length!==6||z.slice(1).map((p,i)=>(p-z[i])/2).join()!==B.join())throw Error("trial");return z;};
const R=scan(2000000000);
if(R.n!==98222286||R.last!==1999999973||R.max!==146||
R.all.join()!=="339407,167,0,0,0"||R.used.join()!=="3898570,172702,138,0,0"||
R.best.map(w=>w?.[0]??0).join()!=="4760,14973002,0,0,0"||R.rec.length!==7)throw Error("census");
for(const w of R.best.filter(Boolean)){trial(w[1],w[5]);trial(w[2],w[6]);}
```

This is a finite census of interior consecutive-prime windows. The [staircase address](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) distinguishes where the first drop happens, the [fixed-fiber ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) distinguishes multiplicities from numerical minima, and [prime-ending current](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/README.md) distinguishes the full physical bridge from a compressed admissible gap. No bound beyond this cap follows.
