# A unique convex-shortest row-80 baseline with the verified spare seam

[Gauss](https://github.com/eliottcassidy2000/math/blob/0c2dc16bafd642ba912a45cfe0bad9bb6f8fc64a/research/gauss-gilbreath-row80-one-wrong-sharp-25-distinct-intervals.md) minimizes total and maximum span on the fixed 24 cuts. [Euler](https://github.com/eliottcassidy2000/math/blob/b96508398a0fae4c7646cdf3a46142f337c91666/research/euler-row80-shortest-cycle-seam-census.md) counts the ties that preserve a named alternating seam. Within the entire seam-admitting, minimum-total class, there is **one cycle minimizing the sum of the k longest spans for every k**, all at once.

## Why the unconstrained line cycle is simple

Given sorted points, form one route from minimum to maximum through the odd-indexed interior points, and the other through the even-indexed ones. This skip-one cycle minimizes every sum of the k longest edge lengths among *all* Hamilton cycles on the line.

For a threshold t≥0, the sum of (length−t)_+ is the integral over u of the number of edges from {x≤u} to {x≥u+t}. When both shores are nonempty, any cycle has at least two such edges if there is no site between the shores, and at least one if there is exactly one site between them (delete that site to leave a path meeting both sides). The bound with two or more interior sites is zero. The skip-one cycle attains these pointwise bounds: each initial-segment cut has two crossing edges, every interior site is skipped by exactly one edge, and no edge skips two. Integrate; then use the identity `sum of k longest lengths = min_t [k*t + sum (length−t)_+]`. Endpoints at the integration boundaries have measure zero.

## The line optimum is not automatically a robust interval bank

The unconstrained skip-one cycle on the 24 real marks does not retain the alternating seam (149679,149687,152542,157674,161438). Keep this seam up to reversal. Total rank span 449,730 forces both extreme-to-extreme routes to be increasing. The five consecutive seam vertices must belong to one route. There are 131,072 resulting undirected splits (53,888 also minimize the maximum). Enumerate all 131,072, with no bottleneck filter, and minimize all 24 cumulative sums of the ordered lengths. A single pair of routes attains each minimum:
```
31554 99445 104065 104077 141332 161445 189715 224659 225963 235564 256419
31554 100985 104073 126171 149679 149687 152542 157674 161438 163628 202317 225278 235563 235590 256419
```
The common minimizing cumulative vector is
```
69431 137322 176011 213266 248210 276480 299988 322949 345047 365902 386731 406844 417129 426730 431862 436482 440246 443334 446189 448379 449683 449710 449722 449730
```
The unique minimum of squared spans is 17,460,361,816. Therefore this cycle also uniquely minimizes any strictly convex nondecreasing span cost in this class: the partial-sum inequalities give weak majorization, a strictly convex cost is strict unless the sorted vectors agree (here totals are equal), and equality of length vectors would tie the squared cost. This does not optimize recovery-branch spans or cycles whose total span is larger.

```js
const replay = ()=>{
const V=[31554,99445,100985,104065,104073,104077,126171,141332,149679,149687,152542,157674,161438,161445,163628,189715,202317,224659,225278,225963,235563,235564,235590,256419],I=V.slice(1,-1),S=I.map((x,i)=>x>=149679&&x<=161438?1<<i:0).reduce((a,b)=>a|b,0);
let kmin=Array(24).fill(Infinity),vv=[],qbest=Infinity,qcount=0,bc=0,t=0;
for(let m=0;m<2**22;m+=2){if((m&S)!==0&&(m&S)!==S)continue;
 let l=[V[0],V[0]],d=[],routes=[[V[0]],[V[0]]];for(let i=0;i<I.length;i++){const c=m>>i&1,x=I[i];d.push(x-l[c]);l[c]=x;routes[c].push(x);}
 for(let i=0;i<2;i++){d.push(V.at(-1)-l[i]);routes[i].push(V.at(-1));}
 let q=d.reduce((a,b)=>a+b*b,0);if(q<qbest){qbest=q;qcount=0;vv=[d.slice().sort((a,b)=>b-a),routes];}if(q===qbest)qcount++;
 d.sort((a,b)=>b-a);t++;if(d[0]===69431)bc++;let s=0;for(let j=0;j<24;j++)kmin[j]=Math.min(kmin[j],s+=d[j]);
}
let s=0,got=vv[0].map(x=>s+=x);const alternate=[V.filter((_,i)=>i%2===0||i===V.length-1),V.filter((_,i)=>i%2===1||i===0)];return {t,bc,qbest,qcount,kmin,vv,diff:got.map((z,i)=>z-kmin[i]),alternate};
};
const z=replay();if(z.t!==131072||z.bc!==53888||z.qcount!==1||z.qbest!==17460361816||z.diff.some(x=>x))throw Error(JSON.stringify(z));
```

The [paired Ferrers bank](https://github.com/eliottcassidy2000/math/blob/11fb46fb054747201203c692361df6ceedf6fd29/research/gilbreath-ferrers-convex-span-and-first-prefix-tradeoff.md) admits the analogous stop-loss comparison for a matching. The measurement count and fault tolerance are unchanged here; the new result is geometric on the recorded finite fixture.
