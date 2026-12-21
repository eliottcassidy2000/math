# Two individually safe omissions can cause a later Gilbreath failure

This extends [Riemann's single-omission replay](https://github.com/eliottcassidy2000/math/blob/13cf73594e6d9605b6301e307efe51bee239e375/research/riemann-gilbreath-single-omission-16-step-replay.md) and separates prime-only tapes from true adjacency, as in [the eight-gap startup span slack test](https://github.com/eliottcassidy2000/math/blob/52f0a358f5b1d3dcff13fbeaade40e6ae82ae8fe/research/lagrange-gilbreath-eight-append-sharp-wheel-span-slack.md).

Use the true odd-prime prefix through 53. Omit 59 and 67, keeping 61 and 71. Both merged half-gaps are 4. The first two new bottoms, at 61 and 71, are zero. The next actual prime, 73, gives half-gap 1 but bottom 2. If only one of 59 and 67 is deleted, the bottom at 73 is respectively 1 and 0; with neither deleted it is 1. Each single deletion is safe throughout this inspected horizon. The mixed deletion difference at 73 is therefore 2 and vanishes modulo 2: this interaction is invisible to the Pascal parity shadow even though it breaks binary cooling. The two-omission failure recurs at 83 and 97.

The same witness has an exact verification without any right-edge truncation: use the odd-prime list `3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73`, drop the specified entries, halve consecutive gaps, and repeatedly take absolute consecutive differences down to a singleton.

## Finite panel

At each of the first 16,384 true prefixes beginning at 3, skip actual future prime #1 and exactly one other future prime at positions 2 through 15. Append all other primes through original position 16. Among the 229,376 tapes, 61 have a nonbinary bottom: eight with adjacent omissions and 53 with separated omissions. In 60 of those tapes the first failure occurs on the first append after one of the omission positions. Exactly one waits until a later append: the witness above. The largest last nonbinary cut index plus one is 92 (prefix 110,323, first append after skipping the next two primes). These are finite measurements on tapes made only of primes, not counterexamples to Gilbreath.

The replay copies the prefix up to the second omission; its branches share all actual edges before that cut. The two-locus mixed difference is the same bookkeeping as a two-gate test, but deletion changes adjacency and is not a single sign flip. Beyond a certified binary tail, an append stays binary once its last inspected height is binary. The computation checks this directly at each step and does not use reverse skip matching.

```js
const test=(Q,H,W)=>{
const N=Math.ceil(2*(Q+H+20)*Math.log(Q+H+20)),s=new Uint8Array(N+1),P=[];
for(let i=2;i*i<=N;i++)if(!s[i])for(let j=i*i;j<=N;j+=i)s[j]=1;
for(let i=3;P.length<Q+H+1;i+=2)if(!s[i])P.push(i);
const A=new Uint16Array(W),B=A.slice(),C=A.slice(),hits=[],delayed=[],peaks=[], consecutive=new Uint32Array(H+1), separated=new Uint32Array(H+1);
let deepest=0,ncases=0,n=0,j=0,i=0;
function append(a,len,x){if(!Number.isInteger(x)||x<=0)throw Error('bad input gap');let d=0,w=Math.min(len+1,W);
  for(let k=0;k<w;k++){let v=a[k];a[k]=x;if(x>1)d=k+1;x=Math.abs(x-v);}
  if(w===W&&d===W)throw Error(JSON.stringify({unpaid:true,n,p:P[n],j,i,x,d}));
  if(d>deepest){deepest=d;peaks.push([P[n],j,i,d]);}
  return len+1<=W?a[len]:0;
}
for(n=0;n<Q;n++){
 j=i=0;if(n)append(A,n-1,(P[n]-P[n-1])/2);
 B.set(A);let len=n,prev=0,prior=null;
 for(j=2;j<H;j++){
  C.set(B);let L=len,pr=prev,first=prior;
  for(i=j+1;i<=H;i++){const v=append(C,L++,(P[n+i]-P[n+pr])/2);pr=i;
   if(v>1&&!first)first=[i,v];
  }
  ncases++;
  if(first){const row=[P[n],P[n+1],P[n+j],j,first[0],P[n+first[0]],first[1]];
   hits.push(row);(j===2?consecutive:separated)[first[0]]++;
   if(!prior&&first[0]>j+1)delayed.push(row);
  }
  i=j;const v=append(B,len++,(P[n+j]-P[n+prev])/2);prev=j;
  if(v>1&&!prior)prior=[j,v];
 }
}
return {Q,H,W,deepest,peaks:peaks.slice(-8),ncases,total:hits.length,delayed:delayed.length,examples:delayed.slice(0,12),hits:hits.slice(0,25),consecutive:[...consecutive],separated:[...separated]};
};
const r=test(16384,16,160);
if(r.ncases!==229376||r.total!==61||r.delayed!==1||r.deepest!==92||r.examples[0].join()!=="53,59,67,3,5,73,2")throw Error(JSON.stringify(r));
console.log(r);
```
