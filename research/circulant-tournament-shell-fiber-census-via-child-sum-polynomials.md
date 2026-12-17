# Count prime-power cyclic simplex metric fibers without enumerating tournaments

The [shell-connectivity theorem](https://github.com/eliottcassidy2000/math/blob/a0607c4defc0c617871be94254c64f5e62fe746c/research/circulant-tournament-all-prime-power-fibers-shell-connectivity.md), independently obtained in [the packet-lock graph analysis](https://github.com/eliottcassidy2000/math/blob/2a413b3cab44b1f72b70b6016a813f993b7329d9/research/ramanujan-cyclic-prime-power-simplices-full-packet-lock-graph.md), says a marked cyclic chart on p^e vertices has 2^c metric aliases, where c is the number of connected shell components. The following recursion gives the full histogram without looking at 2^((p^e−1)/2) sign charts.

| Vertices | Fibers of size 2 | Size 4 | Size 8 | Size 16 |
|---|---:|---:|---:|---:|
| 27 | 3,960 | 66 | 1 | 0 |
| 81 | 549,651,313,296 | 52,171,308 | 39,492 | 1 |
| 125 | 2,305,842,668,894,577,600 | 170,159,558,160 | 8 | 0 |

These count fibers of the **labelled cyclic** metric. They do not count tournaments after forgetting the cyclic generator or relabelling the simplex. The first row agrees with the independent exhaustive size-27 census.

## Single-shell child sums

Root one of the (p−1)/2 independent pairs of opposite base cosets in shell j (the valuation j−1 shell). Its descendants are a p-ary tree of depth e−j; assigning signs on one half determines all opposite signs. The lock j–k is absent iff every depth-(k−j−1) parent in that shell has all p child sums equal. Counts of + signs can replace signed sums because children's lengths agree.

Let T_{d,S}(x) count assignments on one rooted p-ary tree with d levels below the root and the equality test imposed at child levels in S⊂{1,…,d}. The variable counts positive leaves. For d=0, T=1+x. Let P(x)=T on a child after dropping the first test level and shifting later indices down one. The recursion is
```
no root test: T(x)=P(x)^p,
root test:    T(x)=sum_a ([x^a]P(x))^p x^(p a).
```
In the second line the p child counts must equal a, but each child's actual sign pattern is still independent. Using equal *patterns* instead of equal sums would undercount.

## Glue across shells with a partition polynomial

For any partition π of {1,…,e} impose absence of every lock crossing between different blocks of π. In shell j use S_j={k−j: k>j and k lies in a different block from j}. The number of charts surviving all cross-block tests is
```
F(π)= product_j T_(e−j,S_j)(1)^((p−1)/2).
```
This multiplies over independent shell signs. It allows, rather than requires, all within-block locks. Now sum `(z)_{|π|} F(π)` over partitions, where (z)_b is the falling factorial. For a fixed chart, compatible partitions are exactly the coarsenings of its component partition. At integer z, assigning distinct colors to those blocks counts all z^c colorings of its components. Hence the coefficient of z^c in that sum counts charts with c components; divide by 2^c to count fibers. This proves the polynomial identity at infinitely many integers and so over the integers.

In the largest-fiber case every shell is unlinked to later levels, so each of its noncentral base cosets is constant at the leaf level. The maximum-size fiber count is therefore exactly `2^(e(p−3)/2)`, including a unique maximum-size fiber at every power of 3. The recursion is finite exact computation, not a claim about the smallest signed frieze dimension or an efficient algorithm in the bit length of the vertex count.

## Exact replay

```js
const results=(()=>{
function census(p,e){
 const memo=new Map(), mul=(a,b)=>{const out=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)if(a[i])for(let j=0;j<b.length;j++)if(b[j])out[i+j]+=a[i]*b[j];return out;};
 function tree(d,mask){
  const key=d+':'+mask;if(memo.has(key))return memo.get(key);
  if(!d)return [1n,1n];const v=tree(d-1,mask>>1);let w;
  if(mask&1){w=Array(p*(v.length-1)+1).fill(0n);v.forEach((x,i)=>w[p*i]=x**BigInt(p));}
  else{w=[1n];for(let s=0;s<p;s++)w=mul(w,v);}
  memo.set(key,w);return w;
 }
 let out=Array(e+1).fill(0n);
 function walk(c){
  if(c.length<e){for(let i=0;i<=1+Math.max(-1,...c);i++)walk([...c,i]);return;}
  let n=1n;
  for(let j=0;j<e;j++){let s=0;for(let k=j+1;k<e;k++)if(c[k]!==c[j])s|=1<<(k-j-1);
    n*=tree(e-j-1,s).reduce((a,b)=>a+b)**BigInt((p-1)/2);
  }
  let h=1+Math.max(...c), f=[n];
  for(let i=0;i<h;i++){
    const t=Array(f.length+1).fill(0n);f.forEach((a,j)=>{t[j]-=a*BigInt(i);t[j+1]+=a;});f=t;
  }
  f.forEach((a,j)=>out[j]+=a);
 }
 walk([]);return out.slice(1).map((a,i)=>a/2n**BigInt(i+1));
}
return [[3,3],[3,4],[3,5],[5,3]].map(([p,e])=>[p,e,census(p,e).map(String)]);
})();
console.log(results);
```
