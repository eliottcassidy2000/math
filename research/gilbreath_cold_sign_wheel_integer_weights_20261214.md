# Integer weights narrow cold-sign growth on the wheel through 11

The [120-step transfer](https://github.com/eliottcassidy2000/math/blob/1acf2fdf48563df9f5c6b80799603b4f93dc9065/research/gilbreath_cold_sign_word_wheel_transfer_20261214.md) gave base 1.25, and the [640-step certificate](https://github.com/eliottcassidy2000/math/blob/a9195a12f84b5133135e849cffe806667901d33f/research/gilbreath_cold_sign_wheel_entropy_two_sided_rational_20261214.md) gave bounds 1.222 and 1.232 for the finite wheel. Integer vertex weights improve both without increasing the wheel or rounding an eigenvalue:
```
1.228 ≤ finite-wheel growth base ≤ 1.230.
```
More explicitly, on the 230,400 marked residue-pair states, the maximum number of length-j cold continuations lies between (307/250)^j and 2280(123/100)^j. Therefore the number of sign words of length j arising on actual primes with all labels above 11 is at most 230400·2280(123/100)^j. The lower bound is on the finite wheel, not on available prime patterns or their frequency.

Let A be the nonnegative transfer matrix for (a,b) ↦ (b,2b−a±2) modulo 1155, taking only units. A column of ones read by A^j counts continuations, as each sign gives at most one outgoing edge. The certificate is two integer functions:

- **Upper weight:** 1≤u≤2280 and 100 A u ≤ 123 u.
- **Lower weight:** 0≤v≤100000, with 9,508 nonzero entries and max v=100000, and 250 A v ≥ 307 v.

Iterate the inequalities and compare u and v with the all-one vector. At a state attaining max v, the lower bound holds for every j. This is a one-step certificate at each vertex, rather than submultiplicativity on a long block. The integer proof does not require an irreducible transfer, an assumption about real primes, or a numerical tolerance. The radius can also be read through this simple pricing law: a unit of value on a state must pay for both allowed next signs, when there are two.

The [trimmed wheel through 13](https://github.com/eliottcassidy2000/math/blob/5c550e3ce45f3c4a40b02da22de514144b7e0391/research/nemenyi_gilbreath_trimmed_cold_sign_wheel_13_20261214.md) can only further reduce the set of actual sign words; its short row-sum certificate had bound 1.234. The lower weight here shows a structural limit of the smaller wheel: no proof relying only on its allowed transitions can bring the base below 1.228. The [averaged singular-series calculation](https://github.com/eliottcassidy2000/math/blob/038db7bb4ec1e63fc83f69ddb8535a63ae6740c7/research/weil_gilbreath_exact_cold_word_averaged_singular_series_20261214.md) needs the starting phase as well as the word. This result does not improve its sieve estimates merely by replacing the word count, and does not give a maximum cold length or a prime-2 wall bound.

## Exact replay

The discovery step raises an upper weight (or lowers a lower weight) only when its current one-step inequality fails. It scans the vertices in a fixed order, using the already-updated weights. The endpoint is verified in a separate pass. All values used in products are well below the exact-integer limit of JavaScript numbers.

```js
const assert=x=>{if(!x)throw Error("certificate failed");};
const W=1155, gcd=(a,b)=>b?gcd(b,a%b):a, R=[];
const ix=new Int32Array(W).fill(-1);
for(let i=0;i<W;i++)if(gcd(i,W)===1){ix[i]=R.length+1;R.push(i);}
const N=R.length, A=new Uint32Array(2*(N*N+1));
assert(N===480);
for(let i=0;i<N;i++)for(let j=0;j<N;j++)for(let k=0;k<2;k++){
 const t=ix[(2*R[j]-R[i]+(k?2:-2)+2*W)%W];
 if(t>=1)A[2*(i*N+j+1)+k]=j*N+t;
}
function weight(upper,n,d,initial,limit){
 const len=A.length/2,w=new Uint32Array(len).fill(initial);w[0]=0;
 let round=0;
 for(;round<=limit;round++){
  let changes=0;
  for(let i=1;i<len;i++){
   const c=d*(w[A[2*i]]+w[A[2*i+1]]), q=n*w[i];
   if(upper?c>q:c<q){
     assert(Number.isSafeInteger(c)&&c<2**32);
     w[i]=Math.floor((upper?c+n-1:c)/n);changes++;
   }
  }
  if(!changes)break;
 }
 assert(round<=limit);
 let max=0,pos=0;
 for(let i=1;i<len;i++){
  const c=d*(w[A[2*i]]+w[A[2*i+1]]),q=n*w[i];
  assert(upper?c<=q&&w[i]>=1:c>=q);
  if(w[i])pos++;
  if(w[i]>max)max=w[i];
 }
 return [round,max,pos];
}
const upper=weight(true,123,100,1,1200);
const lower=weight(false,1228,1000,100000,1050);
assert(upper.join()==="1101,2280,230400");
assert(lower.join()==="1024,100000,9508");
console.log(upper,lower);
```
