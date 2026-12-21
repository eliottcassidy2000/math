# First odd symmetric height-two omission cube: 35 labels

For a fully symmetric abstract height table h, require h(0),...,h(k−1) in {0,1} and h(k)=2, where the argument is omission count. The least odd k admitting a multilinear polynomial of degree strictly below k is **35**. No other odd k through 49 admits one. For k=35 a witness has ones at weights
`2,3,6,7,12,15,18,19,22,24,26,27,30`
and zeros elsewhere below 35. Its degree is exactly 34: the last two Newton coefficients are −271354561 and 0. This is an abstract height table, not a prime-tape witness.

The degree condition is elementary binomial arithmetic. At odd k the top difference condition, with h(k)=2, pairs weights i and k−i:
```
h(0) + sum_(i=1)^((k−1)/2) s_i choose(k,i) = 2,
s_i ∈ {−1,0,1}.
```
The paired signs are independent, since different pairs use disjoint values. Thus split the signed binomial row and match sums to 1 or 2. This is an exact meet-in-the-middle test with integers, not a polynomial-fitting heuristic. For even k there is a uniform degree-(k−1) solution: h(0)=0, all other proper heights are 1, and h(k)=2. By contrast, without symmetry two complementary AND terms realize full height 2 in degree ceil(k/2), as in the [symmetry barrier](./fermat-gilbreath-pure-omission-symmetric-degree-barrier.md) and [prime-power restriction](./gauss-gilbreath-symmetric-omission-prime-power-degree-barrier.md).

Replay of the odd search:
```js
const C=(n,k)=>{let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n+1-i)/BigInt(i);return z};
const hits=[];
for(let k=3;k<=49;k+=2){
 const a=Array.from({length:(k-1)/2},(_,i)=>C(k,i+1)), mid=a.length>>1, seen=new Set();
 let hit=false;
 function go(i,j,s,f){
  if(i===j){f(s);return;}
  go(i+1,j,s-a[i],f);go(i+1,j,s,f);go(i+1,j,s+a[i],f);
 }
 go(0,mid,0n,s=>seen.add(s));
 go(mid,a.length,0n,s=>{if(seen.has(1n-s)||seen.has(2n-s))hit=true;});
 if(hit)hits.push(k);
}
if(hits.join()!=="35")throw Error("odd census");
```
