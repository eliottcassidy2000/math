# Eta-square strict-order exceptions at folds 8–11 below 2^64

A fold d compares the two adjacent depth-(d−1) cells on d+1 consecutive primes, all greater than 3 and below 2^64. Apply the same comparison after eta reindexing E(x)=(x²−1)/24. There are exactly:

| Fold | Strict comparisons lost | Became ties | Reversed | Latest exceptional start |
|---:|---:|---:|---:|---:|
| 8 | 5 | 0 | 5 | 173 |
| 9 | 15 | 4 | 11 | 499 |
| 10 | 18 | 2 | 16 | 1361 |
| 11 | 19 | 3 | 16 | 10501 |

In particular, the latest fold-11 reversal starts at 10501 and changes +2 to −152 in unscaled eta units. Earlier folds and terminology: [Euler's fold 7](https://github.com/eliottcassidy2000/math/blob/96c684d26746295b6aa41b0dd73cac812245e3e0/research/gilbreath-eta-seventh-fold-comparison-exceptions.md). This is an interior order census, not a bound on the prime-2 wall.

## Certified cutoff, then prune by each actual span

For a window of span R beginning at P, use H=first+last as the common scale. By the [two-spend endpoint estimate](https://github.com/eliottcassidy2000/math/blob/71bea0b8785305b07ba84812db43db627c803293/research/gilbreath-eta-square-pascal-disjoint-mass-decoder.md), the error in each scaled eta parent is at most W R²/4, where W is the sum of the two largest coefficients in Pascal row d−2. To see this, the residual after removing the affine scale on the gap row is the difference of (x−H/2)² at the two endpoints of a gap. Its positive and negative total variations are at most R²/4 each and their support slots are disjoint. The Pascal envelope then bounds each parent error, up to assigning the highest weight to one variation and the second-highest to the other (if the highest weight repeats, use it for both). Thus a strict comparison cannot fail when 8P>W R², since its ordinary signed difference is a nonzero even integer and the two parent errors total at most W R²/2. The replay discards each actual window that passes this test before computing its folds.

For a uniform gap cap G, only starts P≤W d² G²/8 can fail. The largest coefficient here occurs at d=11, W=252. Start with G=1550 from the [published 64-bit first-occurrence computation records](https://oeis.org/A000101/a000101.pdf). Then use Table 8 of [Oliveira e Silva, Herzog and Pardi's empirical prime-gap computation](https://denisevellachemla.eu/empirical-verification-of-the-even-CG.pdf#page=18) to successively replace G by 354, 282, and 248: at each preceding cutoff, even the end of the candidate window lies strictly before the start of the first larger record gap (10,726,904,659; 1,294,268,491; 387,096,133, respectively). This gives the displayed replay cutoffs with padding for successor primes. Of 12,871,946 eligible fold-11 starts, only 59,403 had to be actually folded. A separate unpruned check through 250,000 recovers the same full exception lists on all four folds.

## Replay

All arithmetic in the surviving range fits exactly in the JavaScript integer range. The eta differences in output are scaled by 24. The segmented sieve retains the last eleven predecessors across block boundaries.

```js
function scan(){
 const ds=[8,9,10,11], ws=[35,70,126,252], G=248;
 const T=ds.map((d,i)=>Math.floor(ws[i]*d*d*G*G/8)), N=T.at(-1)+ds.at(-1)*G+20;
 const base=new Uint8Array(Math.floor(Math.sqrt(N))+1), seeds=[];
 for(let j=3;j<base.length;j+=2)if(!base[j]){
   seeds.push(j);if(j*j<base.length)for(let k=j*j;k<base.length;k+=2*j)base[k]=1;
 }
 const bad=ds.map(()=>[]), tested=ds.map(()=>0), replayed=ds.map(()=>0), maxStart=ds.map(()=>0), A=[];
 function fold(a,i,n){const b=a.slice(i,i+n);for(let k=n-1;k>0;k--)for(let j=0;j<k;j++)b[j]=Math.abs(b[j+1]-b[j]);return b[0];}
 function hit(k){
  if(A.length<k+1)return;
  for(let j=0;j<ds.length;j++)if(ds[j]===k){
   const s=A.length-k-1,P=A[s];
   if(P>T[j])return;
   tested[j]++;
   const R=A.at(-1)-P;
   if(8*P>ws[j]*R*R)return;
   replayed[j]++;
   const b=[],c=[];
   for(let i=s;i<s+k;i++){
    const g=A[i+1]-A[i];b.push(g);c.push(g*(A[i+1]+A[i]));
   }
   const x=fold(b,1,k-1)-fold(b,0,k-1);
   if(!x)return;
   const y=fold(c,1,k-1)-fold(c,0,k-1);
   if(Math.sign(x)!==Math.sign(y)){bad[j].push([A.slice(s),x,y]);maxStart[j]=P;}
  }
 }
 const B=500000;
 for(let lo=5;lo<=N;lo+=2*B){
  const hi=Math.min(lo+2*(B-1),N), m=new Uint8Array(Math.floor((hi-lo)/2)+1);
  for(const p of seeds){if(p*p>hi)break;let u=Math.max(p*p,Math.ceil(lo/p)*p);if(!(u%2))u+=p;
   for(let z=(u-lo)/2;z<m.length;z+=p)m[z]=1;
  }
  for(let i=0;i<m.length;i++)if(!m[i]){
   A.push(lo+2*i);if(A.length>12)A.shift();
   for(const k of ds)hit(k);
  }
 }
 return {ds,ws,T,N,bad,tested,replayed,maxStart};
}
const z=scan();
if(String(z.bad.map(x=>x.length))!=="5,15,18,19" ||
   String(z.bad.map(x=>x.filter(a=>!a[2]).length))!=="0,4,2,3" ||
   String(z.maxStart)!=="173,499,1361,10501" ||
   String(z.replayed)!=="3486,9753,23028,59403") throw Error(JSON.stringify(z));
console.log(JSON.stringify(z));
```
