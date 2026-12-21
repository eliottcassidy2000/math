# Odd symmetric height-two cancellation first occurs at order 35

For a fully symmetric k-omission table, write its layer values as h(w), 0≤w≤k. Require all proper layers h(0),...,h(k−1) in {0,1} and h(k)=2. The [prime-power congruence](https://github.com/eliottcassidy2000/math/blob/f15c78f90764ba11e60ea9b1a125633bd4fddb3d/research/gauss-gilbreath-symmetric-omission-prime-power-degree-barrier.md) forces full degree for odd prime powers. Here is the exact minimum through k=36, with a first odd exception at **35**:

- For every even k in 2..36 the minimum degree is k−1. The same upper bound holds at every even k: choose h(0)=0 and every other proper layer equal to 1. The alternating sum of the inner binomial coefficients is exactly −2 in the top difference.
- Every odd k≤33 has degree k.
- At k=35 the minimum is 34. The proper 1-layers are `0,11,14,15,22,25,26,27,28,29,30,31,32,33,34`. Their signed binomial sum Σ(−1)^w binom(35,w) is 2, canceling the terminal value in Δ³⁵h(0). A parity obstruction alone or the new-prime test alone does not construct this cancellation.

The test below uses two exact projections of the same Boolean layer vector. To drop degree by one, solve the signed binomial subset sum of row k. To drop by two, simultaneously require the signed row-(k−1) sum to vanish. Both constraints use the same selected layers; one cannot solve them separately. This is an abstract symmetric-height table, not a claim that prime omissions realize it.

```js
const C=(n,j)=>{let x=1n;for(let i=1n;i<=BigInt(j);i++)x=x*(BigInt(n)+1n-i)/i;return x;};
for(let k=2;k<=36;k++){
 const m=k>>1,L=new Map(), target=k&1?2n:-2n;
 const a=Array.from({length:k},(_,j)=>{
  const s=j&1?-1n:1n;return [s*C(k,j),s*C(k-1,j)];
 });
 function walk(i,end,x,y,f){
  if(i===end){f(x,y);return;}
  walk(i+1,end,x,y,f);walk(i+1,end,x+a[i][0],y+a[i][1],f);
 }
 walk(0,m,0n,0n,(x,y)=>{if(!L.has(x))L.set(x,new Set());L.get(x).add(y);});
 let one=false,two=false;
 walk(m,k,0n,0n,(x,y)=>{const z=L.get(target-x);if(z){one=true;two||=z.has(-y);}});
 if(one!==(k%2===0||k===35)||two)throw Error("degree "+k);
}
const A=[0,11,14,15,22,25,26,27,28,29,30,31,32,33,34];
if(A.reduce((s,j)=>s+(-1n)**BigInt(j)*C(35,j),0n)!==2n)throw Error("witness");
```
