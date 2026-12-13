# Exact square-sum Hamilton-path palette through 36

Continuation of the [25–29 port test](https://github.com/eliottcassidy2000/math/blob/3c191dbe2d3a1c789c1bc8d47d5612652bc1072b/research/gauss_square_sum_three_port_losses_20261213.md). This independent DFS enumerates all oriented paths and records just the representative with smaller initial endpoint, so reversal is counted once. It makes no assumptions about preserving whole canonical components or preferring any particular square. The ambient column is from the exact two-matching formula, independent of search.

| n | Hamilton paths up to reversal | ambient colors | max path colors |
|---:|---:|---:|---:|
|30|20|24|21|
|31|349|25|25|
|32|392|26|25|
|33|669|27|26|
|34|4041|28|28|
|35|17175|29|29|
|36|12960|29|29|

The extra Hamiltonian defect rises to three at 30 and vanishes at 31, so it is not monotone even though the ambient palette grows. The search below is intentionally straightforward and can take a few minutes. It uses BigInt masks to avoid the 32-bit cutoff; degrees and vertex indices are ordinary integers throughout.

```js
const square=v=>Math.floor(Math.sqrt(v))**2===v;
function best(n){const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>j).filter(j=>i!==j&&square(i+j+2)));
 const pop=s=>{let k=0n;for(;s;s&=s-1n)k++;return Number(k);};
 let h=0,max=-1,w=null,nodes=0;const full=(1n<<BigInt(n))-1n,V=Array.from({length:n},(_,i)=>1n<<BigInt(i));
 function go(U,c,i,cur){nodes++;if(U===full){if(cur[0]>i)return;h++;const z=pop(c);if(z>max){max=z;w=cur.map(j=>j+1);}return;}for(const j of A[i])if(!(U&V[j])) {cur.push(j);go(U|V[j],c|V[Math.abs(i-j)],j,cur);cur.pop();}}
 for(let i=0;i<n;i++)go(V[i],0n,i,[i]);
 return [n,h,max,nodes,w];
}
const L=[30,31,32,33,34,35,36].map(best);
if(L.map(x=>x[1]+':'+x[2]).join()!=='20:21,349:25,392:25,669:26,4041:28,17175:29,12960:29')throw Error('certificate');
console.log(L);
```
