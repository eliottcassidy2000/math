# Next-to-top cones in actual consecutive primes through one billion

A segmented sieve through 1,000,000,000, followed by an exact integer difference replay, tested every odd consecutive-prime cone starting above 5, with attained half-gap cap 5 through 30 and depth 2 through 30. This extends the [200-million cycle census](https://github.com/eliottcassidy2000/math/blob/93fa0bbb3e8207d97c6704189f3de06181d99e1b/research/nemenyi-gilbreath-cycle-wheel-exact-depth-and-actual-prime-census.md) and, separately, the [200-million repeated-cap study](https://github.com/eliottcassidy2000/math/blob/17573a819b6db3526b7f87ea91f8990b6c57e8f1/research/nemenyi-gilbreath-repeated-cap-gate-consecutive-prime-census.md). No classification is used to select which actual windows are folded.

* There were **21,414** hits at H−2 containing the repeated-cap gate H,H,1 or 1,H,H. At caps 6,9,12,15,18,21,24,27,30 the respective counts are 11526,5507,2658,1475,134,79,17,11,7. The deepest are still depth nine, at caps 9 and 15.
* **No** tested actual cone beats the [cycle endpoint ceiling](https://github.com/eliottcassidy2000/math/blob/dbdf83ed9fbaa2999d24c070780a93f169e3f6dd/research/hadamard-gilbreath-near-top-finite-cycle-and-actual-prime-witness.md), even when it is not a cycle walk. This is a bounded result, not an upper bound for every actual prime sequence.
* Cap 9 now reaches depth 10, once in range: the primes from 218,845,117 to 218,845,201 have half-gaps (6,5,4,3,2,3,4,3,2,1,9) and apex 7. This is a cycle walk. Cap 14 has a second depth-11 hit beyond the earlier bound. The cap-6 depth-12 case agrees with [the independent record](https://github.com/eliottcassidy2000/math/blob/56d6492f878c15f4ddc4b2f6b94bc6cd05037b36/research/hardy-gilbreath-cap-six-depth-twelve-prime-witness-and-depth27-fence.md).

| Attained cap | Greatest tested hot depth | Hits at that depth | First prime of first hit |
|---:|---:|---:|---:|
| 5 | 10 | 2 | 21,557 |
| 6 | 12 | 1 | 244,778,071 |
| 8 | 8 | 5 | 5,344,201 |
| 9 | 10 | 1 | 218,845,117 |
| 11 | 8 | 5 | 56,398,987 |
| 12 | 8 | 6 | 57,269,621 |
| 14 | 11 | 2 | 55,793,911 |
| 15 | 9 | 2 | 132,298,961 |
| 17 | 8 | 3 | 395,427,719 |
| 18 | 7 | 5 | 14,964,071 |
| 20 | 8 | 2 | 37,091,581 |
| 21 | 7 | 2 | 85,378,187 |
| 23 | 7 | 1 | 80,372,681 |
| 24 | 8 | 1 | 214,116,509 |
| 26 | 8 | 1 | 841,723,219 |
| 27 | 7 | 2 | 165,969,833 |
| 29 | 9 | 1 | 688,420,267 |
| 30 | 7 | 2 | 163,123,997 |

The reported witnesses were independently verified by trial-dividing every candidate prime and composite between the named endpoints and then folding the direct half-gap list. “Greatest tested” always includes the stated depth-30 ceiling; it does not rule out untested larger depths with a changed attained cap.

## Segmented sieve and exact right-edge replay

The right edge at each next prime stores all tested suffix apices and the attained maxima of the same suffixes. In the update the preceding suffix of each length and the new suffix of that length are the two overlapping parents. This avoids materializing the entire prime sequence or imposing the cycle as a search filter.

```js
const census=(N,Hmax,Dmax)=>{
 const sp=[],tmp=new Uint8Array(Math.floor(Math.sqrt(N))+1);
 for(let p=3;p<tmp.length;p+=2)if(!tmp[p]){sp.push(p);if(p*p<tmp.length)for(let j=p*p;j<tmp.length;j+=2*p)tmp[j]=1;}
 const L=1<<20,b=new Uint8Array(L),edge=new Uint16Array(Dmax+1),high=new Uint16Array(Dmax+1),R=64,pos=new Int32Array(R),g=new Uint16Array(R);
 const by=[], depths=[],ex=[],better=[],excount=[];for(let i=0;i<=Hmax;i++)depths[i]=new Int32Array(Dmax+1);
 let last=0,len=0,primes=0,s=0;
 for(let lo=3;lo<=N;lo+=2*L){const m=Math.min(L,1+Math.floor((N-lo)/2));b.fill(0);
  for(const p of sp){if(p*p>lo+2*(m-1))break;let v=Math.max(p*p,Math.ceil(lo/p)*p);if(!(v&1))v+=p;for(let j=(v-lo)>>1;j<m;j+=p)b[j]=1;}
  for(let k=0;k<m;k++)if(!b[k]){const q=lo+2*k;primes++;s=(s+1)&(R-1);
   const d=(q-last)/2;if(!last||d>Hmax||last<=5){len=0;last=q;continue;}
   let a=d,H=d;g[s]=d;pos[s]=last;
   for(let j=0;j<len;j++){
    const v=edge[j], h=high[j];edge[j]=a; high[j]=H;a=Math.abs(a-v);H=Math.max(H,h);
    const depth=j+1;if(depth<2||H<5||a!==H-2)continue;
    depths[H][depth]++;
    const first=(s-depth)&(R-1),x=g[first], score=Math.min(x,H-x,d,H-d);
    const B=2**Math.floor(Math.log2(depth-1)),bound=Math.min(depth-B,(H>>1)-Number(H%2===0&&depth%2===1));
    let cyc=true,rep=false;
    for(let z=0;z<depth;z++){const u=g[(first+z)&(R-1)],v=g[(first+z+1)&(R-1)],t=Math.abs(u-v);
    if(t!==1&&t!==H-1)cyc=false;
    if(z+2<=depth){const w=g[(first+z+2)&(R-1)];if((u===H&&v===H&&w===1)||(u===1&&v===H&&w===H))rep=true;}}
    const witness=()=>({H,depth,score,from:pos[first],to:q,gaps:Array.from({length:depth+1},(_,z)=>g[(first+z)&(R-1)]),cyc,rep});
    if(!by[H]||depth>by[H].depth)by[H]=witness();
    if(rep){excount[H]=(excount[H]||0)+1;if(!ex[H]||depth>ex[H].depth)ex[H]=witness();}
    if(score>bound&&(!better[H]||score>better[H].score))better[H]=witness();
   }
   edge[len]=a;high[len]=H;len=Math.min(len+1,Dmax);last=q;
  }
 }
 return {N,Hmax,Dmax,primes,by,ex,better,excount,depths:depths.map(a=>[...a])};
};
const r=census(1000000000,30,30);
if(r.primes!==50847533 || r.excount.reduce((a,b)=>a+b,0)!==21414 ||
   r.better.some(Boolean)||r.by[9].from!==218845117)throw Error("census mismatch");
console.log(r.by,r.ex,r.excount);
```
