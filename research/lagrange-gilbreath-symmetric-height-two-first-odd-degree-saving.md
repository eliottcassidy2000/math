# The first odd symmetric height-two cube that saves a degree has 35 sites

For a symmetric omission table on k labels, write h(w) for the height at Hamming weight w. Require h(0),…,h(k−1) in {0,1} and h(k)=2. This is an abstract integer-valued table problem, not realization by prime deletions. Start from the [prime-power barrier](https://github.com/eliottcassidy2000/math/blob/f15c78f90764ba11e60ea9b1a125633bd4fddb3d/research/gauss-gilbreath-symmetric-omission-prime-power-degree-barrier.md): its exact degree is at least the least d for which lcm(1,…,k)/lcm(1,…,d) divides 2.

**Infinite family.** For every even k≥2 set h(0)=0, h(1)=⋯=h(k−1)=1 and h(k)=2. Relative to the constant-one table, the top forward difference changes by (1-(-1)^k=0). The (k−1)-st coefficient is 1, so the degree is exactly k−1. If k−1 is an odd prime power, the prime-power barrier at shift k−1 makes this construction optimal.

**Finite exact result.** For every odd 3≤k≤33 the minimum is k. The first odd saving is k=35, with exact minimum 34. One witness is h=1 at the following proper weights and zero at the others:
```
2,3,6,7,12,15,18,19,22,24,26,27,30
```
The last two Newton coefficients of this witness are −271354561 and 0. All even k≤36 have minimum k−1, including k=16,22,34,36 where the prime-power bound alone is weaker.

## Exact reduction and computation

The Newton coefficient at degree s is (\sum_{i=0}^s(-1)^{s-i}\binom{s}{i}h(i)). To test a candidate d, require that coefficients at s=d+1,…,k vanish. Every proper weight independently chooses whether to add its column to this integer vector. Split the proper weights into two blocks. Hash the first-block column sums translated by the contribution of h(k)=2; a second-block sum matches precisely if its negation is in that hash. This is both an existence test and an exact obstruction. Because the weights i and k−i have opposite signs and equal Pascal magnitudes when k is odd, the single top-coefficient test at d=k−1 is equivalently a signed subset-sum in half a Pascal row, with signs in {−1,0,1}. The phenomenon is cancellation in an integer height table, not something the Rule 90 parity shadow can decide.

```js
const nmax=36, B=Array.from({length:nmax+1},(_,i)=>Array(i+1).fill(1n));for(let i=2;i<B.length;i++)for(let j=1;j<i;j++)B[i][j]=B[i-1][j-1]+B[i-1][j];
const gcd=(a,b)=>b?gcd(b,a%b):a,L=[1n];for(let i=1n;i<=BigInt(nmax);i++)L.push(L.at(-1)*i/gcd(L.at(-1),i));
function exact(k,d,H){
 const W=Array.from({length:k},(_,i)=>Array.from({length:k-d},(_,j)=>{let s=d+1+j;return i>s?0n:((s-i)&1?-1n:1n)*B[s][i];}));
 const target=W[0].map((_,j)=>d+1+j===k?BigInt(H):0n);
 const m=k>>1, map=new Map;
 function walk(j,end,state,mask,cb){if(j===end)return cb(state,mask);return walk(j+1,end,state,mask,cb)??walk(j+1,end,state.map((x,i)=>x+W[j][i]),mask|(1n<<BigInt(j)),cb);}
 walk(0,m,target,0n,(state,mask)=>{map.set(state.join(),mask);});
 return walk(m,k,W[0].map(()=>0n),0n,(state,mask)=>map.has(state.map(x=>-x).join())?(map.get(state.map(x=>-x).join())|mask):null);
}
function calc(k,H){
 const h=BigInt(H),lo=Array.from({length:k+1},(_,j)=>j).find(j=>(h*(h-1n))%(L[k]/L[j])===0n);
 for(let d=lo;d<k;d++){const x=exact(k,d,H);if(x!=null)return {k,H,lo,d,x:x.toString()};}
 return {k,H,lo,d:k,x:"0"};
}
const results=Array.from({length:35},(_,i)=>calc(i+2,2));
if(results.some(({k,d})=>d!==(k%2?(k===35?34:k):k-1)))throw Error("frontier");
const P=[2,3,6,7,12,15,18,19,22,24,26,27,30];
let a=Array.from({length:36},(_,i)=>i===35?2:P.includes(i)?1:0),coeff=[];
while(a.length){coeff.push(a[0]);a=a.slice(1).map((x,i)=>x-a[i]);}
if(coeff.slice(-2).join()!=="-271354561,0")throw Error("35-site witness");
console.log(results);
```

The finite odd result does not assert a classification above 35 or show that the 35-label table arises on an actual prime tape.
