# An actual consecutive-prime frontier supplies the repeated-zero unit tail

This answers the realization question in the [repeated-zero contact theorem](https://github.com/eliottcassidy2000/math/blob/ce91f3ca7d84e01ee6f7621055c87d813362edf5/research/gilbreath-repeated-first-zero-fold-banks-exact-cost.md). For a consecutive odd-prime window form its half-gap row and iterated absolute differences. Read the rightmost entry of each row from top to bottom as the physical driver bank. We ask for the depth-minimal and mass-minimal two-contact bank for all launches 1,…,N, as classified in that theorem.

**Yes, on actual consecutive primes.** The first full-capacity depth-five prefix is at the window
`17282261, 17282273, 17282281, 17282299, 17282303, 17282311, 17282327, 17282359`. Its drivers are `(16,8,4,2,1 | 1,1)`, so every launch 1,…,31 hits zero at least twice. The earliest maximal-depth example in the tested range is the only depth-eight case, ending at 89,987,237. Here the drivers are `(45,33,23,15,8,4,2,1 | 1,1)` and N=131. Its consecutive primes are `89986991, 89987011, 89987047, 89987077, 89987081, 89987101, 89987111, 89987119, 89987123, 89987147, 89987237`.

## Exact finite census through endpoint 100,000,000

```text
depth | all optimal banks as windows | full capacity | largest N
1 | 5230 | 5230 | 1
2 | 5634 | 4421 | 3
3 | 8231 | 2209 | 7
4 | 10304 | 267 | 15
5 | 6818 | 7 | 31
6 | 1954 | 0 | 58
7 | 134 | 0 | 91
8 | 1 | 0 | 131
```

Counts are window occurrences, not distinct driver words. There are none at depths 9–12 in the scan. Higher depths are impossible *in this range*: the largest observed odd-prime half-gap is 110, absolute differences cannot increase the maximum, and for t≥13 the necessary mass 2^(t−1) exceeds 110t. A window starts at an odd prime, not at 2. No infinite exclusion, global Gilbreath leading-one statement, or Rule 30 prize result follows.

## Replay

The sieve gave 5,761,455 primes. For each appended prime, a streaming right-edge update uses old entries before overwriting them. A separate full triangular replay on each first, full-capacity, and maximum-N witness agreed. The short filter below specifies the scan; no tolerance, sampling or estimate is used.

```js
const B=100_000_000, C=new Uint8Array(B+1), p=[];
for(let n=2;n<=B;n++)if(!C[n]){
  p.push(n);
  if(n*n<=B)for(let j=n*n;j<=B;j+=n)C[j]=1;
}
const edge=new Int32Array(14), stats=Array.from({length:13},()=>[0,0,0]);
let maxHalf=0;
for(let k=2;k<p.length;k++){
  let v=(p[k]-p[k-1])/2;
  maxHalf=Math.max(maxHalf,v);
  for(let i=0;i<=Math.min(k-2,13);i++){
    const old=edge[i]; edge[i]=v; v=Math.abs(v-old);
  }
  let n=0;
  for(let t=1;t<=Math.min(k-3,12);t++){
    if(!edge[t-1])break;
    n+=edge[t-1];
    if(n<2**(t-1)||n>=2**t||edge[t]!==1||edge[t+1]!==1)continue;
    let tail=0,ok=true;
    for(let i=t-1;i>=0;i--){if(edge[i]>tail+1)ok=false;tail+=edge[i];}
    if(!ok)continue;
    const a=stats[t]; a[0]++; a[1]+=+(n===2**t-1); a[2]=Math.max(a[2],n);
  }
}
if(13*maxHalf>=2**12)throw Error('higher depths not excluded');
console.log(p.length,maxHalf,stats);
```
