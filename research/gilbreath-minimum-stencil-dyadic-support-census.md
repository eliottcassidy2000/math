# Count every minimum-support Gilbreath moment stencil by a binary trie

The [width-ten four-position census](https://github.com/eliottcassidy2000/math/blob/aa1737dd9bb9cb2cbea9457466894918a4d88a1d/research/gilbreath-width-ten-third-moment-four-position-supports.md) gives 14 of 35 eligible supports. This extends the symbolic count to arbitrary moment order at the [first width allowed by Pascal parity](https://github.com/eliottcassidy2000/math/blob/126130d51ffe390f6622bdefa1ee5fa948845104/research/gilbreath-first-width-all-order-moment-pascal-parity-barrier.md), without enumerating subsets.

Let $Q$ be the least power of two at least $m+2$, where gap moments of orders $0,\ldots,m$ are fixed. At width $Q+2$ with two initial pins and the terminal pin, the free index set is $\{2,\ldots,Q\}$. The only odd apex coefficient on it is at $Q$: the top Pascal row has index $Q+1$, whose binary support has two bits. A nonzero moment stencil uses at least $m+1$ sites by Vandermonde. On a support $S$ of exactly that size the unique primitive integer stencil is proportional to the Lagrange weights
$$
w_i=1/\prod_{j\in S,\ j\ne i}(i-j).
$$
These kill top moments of orders $0,\ldots,m-1$, which are equivalent to the required gap moments after fixing both endpoints. Clearing denominators and dividing by the gcd, the odd coordinates are exactly those maximizing $B(i)=\sum_{j\in S,\ j\ne i}v_2(i-j)$. So the support qualifies iff it contains $Q$ and $B(Q)$ is maximal. This classification concerns the apex bit, not prime realizability or the exact apices 1 and 3.

## Exact trie recursion

Split the free sites by their low bit, strip that bit, and repeat. For each node keep a count of subsets with a given triple: size, maximal score, and score of the named site if present. When merging a child with $s$ chosen sites, add $s-1$ to each of their scores because every within-child pair shares the stripped bit; pairs across children contribute zero. Take the maximum of the adjusted child maxima and retain the adjusted score of the named site. The empty child has neither score. Choices in separate children multiply, and coincident output states add. The recursion uses only polynomially many states and operations in $Q$: scores are bounded by $(Q-2)\log_2 Q$ and all cardinalities by $Q-1$. No enumeration of $\binom{Q-1}{m+1}$ subsets is needed. This is the low-bit counterpart to a named-port tournament gluing: retaining the maximum alone cannot determine whether the marked site achieved it.

At $Q=16$, counts at orders $7,\ldots,14$ are **1362, 1159, 951, 485, 193, 49, 11, 1**. At $Q=32$, order 15 gives **37,309,418** of the $\binom{31}{16}$ supports. For $Q=8$, the third-moment count is 14 as expected. These are counts of minimum-size supports, not counts of rows.

~~~js
function bank(V,target) {
 const memo=new Map();
 function safe(W,target){
   if(!W.length)return [[0,-1,-1,1n]];
   if(W.length===1)return [[0,-1,-1,1n],[1,0,W[0]===target?0:-1,1n]];
   const key=W.join(",")+":"+target;if(memo.has(key))return memo.get(key);
   const A=safe(W.filter(j=>j%2===0).map(j=>j/2),target>=0&&target%2===0?target/2:-1);
   const B=safe(W.filter(j=>j%2===1).map(j=>(j-1)/2),target>=0&&target%2===1?(target-1)/2:-1);
   const out=new Map();
   for(const [s,a,x,c] of A)for(const [t,b,y,d] of B){
      const M=Math.max(s?a+s-1:-1,t?b+t-1:-1),T=Math.max(x<0?-1:x+s-1,y<0?-1:y+t-1);
      const k=[s+t,M,T].join(",");out.set(k,(out.get(k)??0n)+c*d);
   }
   const result=[...out].map(([k,c])=>[...k.split(",").map(Number),c]);memo.set(key,result);return result;
 }
 const out=Array(V.length+1).fill(0n);for(const [j,m,t,c] of safe(V,target))if(m>=0&&m===t)out[j]+=c;
 return out.map(String);
}
for(const Q of [4,8,16,32,64]){
  const a=bank(Array.from({length:Q-1},(_,i)=>i+2),Q);
  console.log(Q,a.slice(Q/2,Q));
}
~~~
