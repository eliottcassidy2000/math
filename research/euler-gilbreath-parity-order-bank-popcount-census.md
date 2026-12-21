# Inclusion-maximal omission-order supports count the bits of floor(N/2)

The [dyadic order bank](https://github.com/eliottcassidy2000/math/blob/38ce9683739050ec95b4bccf6a541e846afaf4e4/research/hadamard-gilbreath-dyadic-order-bank-full-interior-parity.md) gives a logarithmic upper bound. I computed the exact order count for **every 4≤N≤768**: it is popcount(floor(N/2)). The stronger observed structure is that there are exactly that many inclusion-maximal distinct supports, and **all are necessary**. In particular N=128 needs only order 1, N=129 only order 2, but N=127 needs six orders (2,4,8,16,32,64 is one bank). This is a finite classification, with the all-N Popcount law a conjecture.

Each individual order's span is the adjacent-edge span from the fixed-order theorem, so covering each edge is necessary as well as sufficient. Supports are reflection-symmetric, allowing us to keep just the left half including any center edge. Delete duplicate or dominated supports, then solve the remaining exact set-cover recursion by branching at an uncovered edge. The recursion returns the smallest bank using the named order masks, not just a count of independent reports. It checks both the claimed count and that the maximal-support count equals it.

```js
function check(N,m,i){const S=N-m;let lo=Math.max(0,i-m+1,2*i+2-N),hi=Math.min(S,i,2*i-m);if(lo>hi)return false;let s=0;for(let b=2**Math.floor(Math.log2(S));b>=1;b/=2)if((S&b)&&s+b<=hi)s+=b;return s>=lo;}
function best(N){
 const L=Math.floor((N-1)/2), M=[];
 for(let m=1;m<N;m++){let u=0n;for(let i=1;i<=L;i++)if(check(N,m,i))u|=1n<<BigInt(i-1);if(u)M.push([m,u]);}
 const C=M.filter(([m,c],i)=>!M.some(([n,d],j)=>i!==j&&(c&d)===c&&(c!==d||n<m)));
 const A=Array.from({length:L},(_,i)=>C.filter(([,c])=>c>>BigInt(i)&1n));let full=(1n<<BigInt(L))-1n,memo=new Map();
 function go(u){if(!u)return 0;if(memo.has(u))return memo.get(u);let opts=null;
  for(let i=0;i<L;i++)if(u>>BigInt(i)&1n&&(!opts||A[i].length<opts.length))opts=A[i];
  let q=Infinity;for(let [,c] of opts)q=Math.min(q,1+go(u&~c));memo.set(u,q);return q;}
 return [go(full),C.length];
}
let max=0;for(let N=4;N<=768;N++){const b=(N>>1).toString(2).replace(/0/g,"").length, [n,m]=best(N);if(n!==b||m!==b)throw Error(N+","+n+","+m);max=Math.max(max,n);}

```
This is a Boolean parity result, not a bound on the integer overflow. The next proof target is to derive the inclusion-maximal supports directly from the marked submask intervals, which would explain the abrupt reset across powers of two.
