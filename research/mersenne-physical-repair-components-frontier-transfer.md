# Exact unmarked Mersenne repair counts at every cost cap

Let N=2^m−1 for odd m≥3. At swap cap 2^(m−2r−1)−1 with 0≤m−2r−1≤m−1, the forbidden exponent graph is the circulant H on m vertices with jumps ±1, ±3, …, ±(2r−1). For r≥1 the graph is connected. On the full physical clock the number of components is

    N · [q] χ_H(q).

Indeed [Littlewood's holonomy theorem](./littlewood-mersenne-unmarked-seam-holonomy.md) gives exactly N physical components above each source-to-sink equivalence class; [Macauley–Mortveit](https://arxiv.org/abs/0711.1140) identify the number of such classes with T(H;1,0), the coefficient of q in χ_H for odd m. At r=0 the complete physical swap graph is connected; the multiplier N does not apply then.

## Bounded-memory computation

The linear coefficient is the alternating sum of spanning connected edge subsets (the spanning-subgraph expansion). Process vertices in order, introducing every edge when its later endpoint arrives. Keep only the connectivity partition of vertices with a future neighbor, plus vertex 0 and the current vertex. An omitted edge adds a copy of weight +1; a used edge adds a copy with blocks merged and weight −1. If the blocks already agree, the two copies cancel. When forgetting vertices, discard any state that loses an entire component: it cannot connect to the anchored component. At the end only the indiscrete partition counts. For maximal jump s and m>2s, the active set needs at most 2s+1 vertices (early endpoints of wrap edges, a moving window, and the new vertex). Thus every fixed number of forbidden jump sizes admits a finite transfer with time linear in m in arithmetic operations. The same procedure works at all caps, though the frontier grows as more jumps become forbidden.

## Third-highest cap (jumps 1 and 3)

At m=5 this is zero allowed swaps, and H=K5. From m=7 onward the cap is positive.

| m | Click classes | Actual physical components |
|---|---:|---:|
| 5 | 24 | 744 |
| 7 | 174 | 22,098 |
| 9 | 1,644 | 840,084 |
| 11 | 16,114 | 32,985,358 |
| 13 | 120,366 | 985,917,906 |
| 15 | 888,802 | 29,123,375,134 |
| 17 | 6,315,856 | 827,825,561,776 |
| 19 | 43,122,000 | 22,608,304,014,000 |
| 21 | 289,317,886 | 606,743,293,942,786 |
| 23 | 1,907,341,170 | 15,999,935,490,050,190 |
| 25 | 12,400,885,134 | 416,104,644,567,728,754 |
| 27 | 79,792,559,124 | 10,709,575,917,136,391,148 |

Direct connected-edge-subset enumeration independently gives the first three entries. The count is for physical named packings, not a quotient by affine relabelings.

## Exact replay (JavaScript)
```js
function coefficient(n,jumps){
 const E=Array.from({length:n},()=>new Set()),last=Array(n).fill(0);
 for(let v=0;v<n;v++)for(let j of jumps){let w=(v+j)%n,a=Math.min(v,w),b=Math.max(v,w);E[b].add(a);last[a]=Math.max(last[a],b);last[b]=Math.max(last[b],b);}
 let live=[],D=new Map([['',1n]]);
 function add(M,k,x){let s=(M.get(k)||0n)+x;if(s)M.set(k,s);else M.delete(k);}
 function key(a){let names=new Map();return a.map(x=>{if(!names.has(x))names.set(x,names.size);return names.get(x)}).join(',');}
 const arr=k=>k===''?[]:k.split(',').map(Number);
 for(let v=0;v<n;v++){
   let at=live.length;live.push(v);const U=new Map();for(const [k,w] of D)U.set(key(arr(k).concat(-1)),w);D=U;
   for(let u of E[v]){const i=live.indexOf(u),V=new Map();for(const[k,w]of D){const a=arr(k);if(a[i]===a[at])continue;add(V,k,w);add(V,key(a.map(t=>t===a[at]?a[i]:t)),-w);}D=V;}
   if(v===n-1)return D.get(Array(live.length).fill(0).join(','))||0n;
   const keep=live.flatMap((u,i)=>u===0||last[u]>v?[i]:[]),W=new Map();
   for(const[k,w]of D){const a=arr(k),b=keep.map(i=>a[i]);if(new Set(a).size===new Set(b).size)add(W,key(b),w);}
   live=keep.map(i=>live[i]);D=W;
 }}

for (let m=5;m<=27;m+=2) {
 const c=coefficient(m,[1,3]);
 console.log(m,String(c),String(((1n<<BigInt(m))-1n)*c));
}
```
