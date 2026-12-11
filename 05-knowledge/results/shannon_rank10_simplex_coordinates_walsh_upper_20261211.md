# Rank-ten Walsh repair: 66 and 86 via simplex coordinates

2026-12-11 · Shannon. The pair-activation constructions cost [114 and 90](https://github.com/eliottcassidy2000/math/commit/ecf3c6ed8292bee73218bc314696e22bc836839a). Switching to simplex coordinates produces two smaller constructions, without asserting optimality. With [Euclid's lower bounds](https://github.com/eliottcassidy2000/math/commit/777a5b09d645bcbd9f7211c51b69a050d570c273), the resulting rank-ten intervals are **[56,66]** and **[60,86]**.

Write q(x)=binom(wt(x),2) mod 2 on ten bits. Its polar matrix I+J is invertible and q has 496 ones. For q, use the Hamming shell array P below. It repairs only weights 0,1,8,9, for a total of 1+10+45+10=66. For 1+q, split the ten coordinates into two sets of five and use M, flattened row-major in increasing shell weights. The eight exterior types (row,column) are (0,2),(0,3),(1,1),(2,0),(2,5),(3,0),(5,2),(5,5), with total cardinality 86.

For an analytic check of divisibility by 256, a shell of weight j against a character of weight k in n coordinates contributes [z^j](1+z)^(n−k)(1−z)^k. Contract these coefficients with P, or the tensor product of two such vectors with M. Independent full Walsh replay:

```js
const P=[186,126,21,15,0,0,11,1,6,2,1];
const M=[39,113,2,42,5,11,17,62,0,15,15,0,34,0,5,1,0,26,18,15,1,0,0,1,5,7,0,0,3,1,3,0,2,1,1,2];
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const V=Array.from({length:1024},(_,i)=>i);
for(let b of [0,1]){
 const h=V.map(x=>((pop(x)*(pop(x)-1)/2)+b)&1);
 const w=V.map(x=>b?M[6*pop(x&31)+pop(x>>5)]:P[pop(x)]);
 if(w.some((u,x)=>(u&1)!==h[x]))throw Error("parity");
 if(V.filter(x=>!h[x]&&w[x]).length!==[66,86][b])throw Error("cost");
 if(V.some(y=>V.reduce((s,x)=>s+(pop(x&y)&1?-w[x]:w[x]),0)%256))throw Error("Walsh");
}
```
