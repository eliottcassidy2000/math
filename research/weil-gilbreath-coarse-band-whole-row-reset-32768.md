# Coarse prime-gap colors force a whole-row reset before the 32,768th depth

Use the [two-stride endpoint envelope](https://github.com/eliottcassidy2000/math/blob/75b63f10ee998602a1fce9d8e7c1f58be449a41e/research/hadamard-gilbreath-two-stride-wall-certificate.md), following the [two-row shared-middle test](https://github.com/eliottcassidy2000/math/blob/73350853cc1d416ceea27f4428433baad86ec60e/research/weil-gilbreath-two-row-boxes-robust-wall-4096.md). The top row consists of consecutive half-gaps starting at prime 3. Retain 1 and 2 exactly; otherwise retain parity and the band [3,6], [7,10], and so on. Each band mark admits two independent choices.

| Number of half-gaps | Final prime | Independent bits | First completely binary upper row | Its length |
|---:|---:|---:|---:|---:|
| 8,192 | 84,053 | 6,086 | 2,022 | 6,170 |
| 32,768 | 386,119 | 25,395 | 14,899 | 17,869 |

In each case the column-zero upper bound stays binary before that row. The new point is a **whole-row reset**: once every coordinate is bounded by 1, the recorded mod-2 data fixes every coordinate, not just a cap. Every permitted completion therefore has exactly the same normalized row at the listed depth and exactly the same ensuing triangle, computed by XOR. For the larger prefix the entire first 32,768-point wall is certified for all 2^25395 completions. This extends the [16,384-point coarse certificate](https://github.com/eliottcassidy2000/math/blob/c3536f9e9a9b5d72ce9708f808c14072a542fa70/research/gauss-gilbreath-raw-band-wall-16384.md), and separates agreement of the actual arrays from the weaker statement of wall safety alone. The first fully binary row here is the first for this particular envelope, not necessarily the earliest true reset over all completions.

## Proof and replay

Keep one- and two-row predecessors. Absolute differences of neighboring boxes give the one-row lower and upper bounds, with parity preserved. At two rows the *same* middle value gives ||a−b|−|c−b||≤|a−c|, so the endpoint boxes supply a second upper bound. Induction proves containment for every top completion. No interior height or guessed prime gap enters the update. The replay stops at the first failed wall bound or the first entirely binary row, whichever comes first. Eratosthenes provides the exact finite sequence of consecutive primes.

A fully binary row is a one-way synchronization certificate, like [an exact contrasted Witt stabilization](https://github.com/eliottcassidy2000/absolute-shtuka/blob/96dba020702cfefc1c3b37bf6673d6368833abd3/research/heraclitus-project11-witt-aligned-tail-cross-copy-isometry.md) in its separate scalar model; it stores retained parity rather than only a magnitude ceiling. In [the latest Gilbreath support counterexample](https://github.com/eliottcassidy2000/math/blob/1b7f00b8f7d571a0926a9bb4a0c2acc550e376cc/research/heraclitus-gilbreath-fixed-depth-phase-support-and-odd-hole.md), a hull loses the support hole before synchronization. [The independent multiple-append work](https://github.com/eliottcassidy2000/math/blob/100084fa7761d8470f0c0590d9419034895c5c9e/research/gilbreath-robust-multiple-append-staircase-certificate.md) illustrates why merely reaching this row on finite data does not certify further unknown append operations. The next proof target is an arithmetic condition forcing sufficiently wide reset rows to recur under actual consecutive-prime adjacency.

```js
function run(N){
 const f=new Uint8Array(25*N+1000),P=[];for(let p=2;P.length<N+2&&p<f.length;p++)if(!f[p]){P.push(p);for(let j=p*p;j<f.length;j+=p)f[j]=1}
 const L=Array.from({length:3},()=>new Int16Array(N)),H=Array.from({length:3},()=>new Int16Array(N));let amb=0;for(let i=0;i<N;i++){const x=(P[i+2]-P[i+1])/2,y=x<3?x:3+4*((x-3)>>2)+((x-3)&1);L[0][i]=y;H[0][i]=y+(x>=3?2:0);amb+=+(x>=3);}
 const rows=[];
 for(let r=1;r<N;r++){
  const A=L[r%3],B=H[r%3],l=L[(r+2)%3],h=H[(r+2)%3],l2=L[(r+1)%3],h2=H[(r+1)%3];
  let hot=0,first=N;
  for(let i=0;i<N-r;i++){A[i]=Math.max((l[i]^l[i+1])&1,l[i]-h[i+1],l[i+1]-h[i]);let b=Math.max(h[i]-l[i+1],h[i+1]-l[i]);if(r>1)b=Math.min(b,Math.max(h2[i]-l2[i+2],h2[i+2]-l2[i]));B[i]=b;if(b>=2){if(!hot)first=i;hot++;}}
  if((r&(r-1))===0)rows.push([r,hot,first]);
  if(B[0]>1||!hot)return {N,amb,lastPrime:P.at(-1),r,hot,rows};
 }
 return {N,amb,lastPrime:P.at(-1),rows};
}

for (const [n,d,m,p] of [[8192,2022,6086,84053],[32768,14899,25395,386119]]) {
 const x=run(n);
 if(x.r!==d || x.hot!==0 || x.amb!==m || x.lastPrime!==p)throw Error(JSON.stringify(x));
}
```
