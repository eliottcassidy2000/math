# Nine- and eleven-prime unit seam census through one billion

This independently extends [the census to 200 million](https://github.com/eliottcassidy2000/math/blob/957631d722864800bfe34523b4b826145ec5688d/research/nemenyi-gilbreath-nine-site-unit-defect-census.md) and builds on [Cauchy's billion-range witness list](https://github.com/eliottcassidy2000/math/blob/2a638ff34cec6a078f8ec33bbc4c266a1fc83bc4/research/cauchy-gilbreath-one-missing-cell-domino-wheel.md). The last prime must be at most 10^9. There are **22 nine-prime windows and no eleven-prime windows**. The counts for the six attained nine-site outputs, with each root, are:

- 000010 (3): 36738859, 213978529, 822109049
- 000101 (6): 96822899, 108536699, 250677433, 470162083, 504355409, 782826599
- 001010 (7): 23631253, 35979173, 51374287, 280346909, 313424677, 359302747, 941199517
- 010000 (1): 834108277
- 010100 (4): 239837333, 313424681, 629493547, 778057031
- 101000 (1): 562441993

Each of the 22 intervals was independently trial-divided at every integer position, and the actual third half-difference row was recalculated. Both outer single pulses are still absent below this finite cutoff. This does not rule out any such windows at greater heights or affect the prime-2 leading edge.

## Replay

For two initial half-gaps g,h in a unit-seam candidate, their difference is 1 (then M is one of them), or 2 (then M is their mean). A difference of zero cannot occur, since removing the lone M must leave alternating values M±1. No other hypotheses or wheel filters are used. The segmented sieve visits all 50,847,533 odd primes up to 10^9; its 16-slot ring retains enough consecutive positions between adjacent segments.

```js
const scan=(N)=>{const B=1<<21, R=Math.floor(Math.sqrt(N)), base=new Uint8Array(R+1), ps=[];for(let p=3;p<=R;p+=2)if(!base[p]){ps.push(p);if(p*p<=R)for(let q=p*p;q<=R;q+=2*p)base[q]=1;}const last=new Int32Array(16), G=new Int32Array(16);let n=0,prev=0, ans9=[],ans11=[];for(let L=3;L<=N;L+=2*B){const C=Math.min(B,Math.floor((N-L)/2)+1),S=new Uint8Array(C);for(let p of ps){let q=Math.max(p*p,Math.ceil(L/p)*p);if(!(q&1))q+=p;for(let k=(q-L)/2;k<C;k+=p)S[k]=1;}for(let j=0;j<C;j++)if(!S[j]){let p=L+2*j;last[n&15]=p;G[n&15]=(p-prev)/2;prev=p;n++;if(n<9)continue;for(let K of [9,11]){if(n<K)continue;let u=n-K+1,a=G[u&15],b=G[(u+1)&15],d=Math.abs(a-b);if(d===0||d>2)continue;let m0=d===2?(a+b)/2:Math.min(a,b);let m1=d===2?m0:Math.max(a,b);for(let M=Math.max(2,m0);M<=m1;M++){let v=0,h=-1,t=0;for(;t<K-1;t++){let x=G[(u+t)&15]-M;if(x===0){if(h>=0)break;h=t;}else{if(Math.abs(x)!==1||x===v)break;v=x;}}if(t===K-1&&h>=0)(K===9?ans9:ans11).push([last[(n-K)&15],p,M,h]);}}}}return {n,ans9,ans11};};
console.log(JSON.stringify(scan(1000000000)));
```

The ordered certificate tuples are [start, end, drift, zero-based seam-gap index]:

```
23631253 23631347 6 4
35979173 35979271 6 4
36738859 36738953 6 6
51374287 51374333 3 4
96822899 96822949 3 5
108536699 108536749 3 5
213978529 213978623 6 6
239837333 239837431 6 3
250677433 250677527 6 5
280346909 280346959 3 4
313424677 313424723 3 4
313424681 313424731 3 3
359302747 359302793 3 4
470162083 470162177 6 5
504355409 504355459 3 5
562441993 562442087 6 2
629493547 629493593 3 3
778057031 778057081 3 3
782826599 782826697 6 5
822109049 822109147 6 6
834108277 834108371 6 1
941199517 941199563 3 4
```
