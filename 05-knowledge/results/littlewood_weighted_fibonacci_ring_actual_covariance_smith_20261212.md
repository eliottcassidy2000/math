# The closed Fibonacci operator can lose a prime that the covariance retains

[The weighted local operator](https://github.com/eliottcassidy2000/math/commit/4cf0f984287f24d0398170a8ec0e8ec303bf6e99) has Smith factors U_m and (1+4a)U_m for digit activity a. But it is not itself the matrix of the measured two-point counts. That measured matrix can be invertible at a prime where the local operator is singular, and it can lose additional primes. This already happens on the eight-site, 47-word ring: **the covariance sees every direction mod 5, even though the local inverse equation is singular there. The new bad primes are 47 and 199.**

## Integral weighted observation

Give a legal cyclic word weight a^(number of ones), with a a positive integer. Let N be total weight, K the normalized digit covariance, and C=N²K its integral centered count matrix. Put f=U_m, d=1+4a and s=(-a)^m. With S the cyclic shift and J all ones, define G=(1+2a)I+a(S+S^(-1)). The weighted version of the [Green identity](./littlewood_cyclic_zeckendorf_covariance_green_and_closure_20261212.md) is
```
G C = a f N I + s J.
```
Indeed the transfer matrix is [[1,sqrt(a)],[sqrt(a),0]]. Its eigenvalues lambda_+, lambda_- have ratio q with q+q^(-1)=−(1+2a)/a. In the eigenbasis the bit-one projection has diagonal entries A,B with AB=a/d and (A−B)^2=1/d. The two-position trace formula therefore gives a cyclic Green term with coefficient a/[d(1+q^m)], plus constant term s/(d N²). Applying G kills the former away from zero and gives an impulse a f/N (use q−q^(-1)=sqrt(d)/a, and lambda_+^m−lambda_-^m=sqrt(d) f). The constant term is multiplied by d. Clearing N² yields the identity. Also det G=d f², by the weighted Smith formula, so
```
det C = (a f N)^(m-1) (a f N + s m) / (d f²).
```

## Split the constant mode before reducing

For a prime p not dividing m, constants and zero-sum vectors form an actual split Z_p lattice, not just a rational separation. The constant scalar of C is (a f N+s m)/d. On the zero-sum lattice C=a f N G^(-1), so take the Smith valuations of G, remove one occurrence of v_p(d), and subtract the remaining valuations from v_p(a f N). This gives the exact nonconstant valuations, unordered. Removing v_p(d) is valid because G acts on constants by d and preserves the zero-sum lattice.

At any prime p dividing a, including those also dividing m, G≡I, while f and N are units. Moreover s is divisible by a^m. Hence C has valuation v_p(a) on **every** direction, despite G being unimodular there. The calculation makes no split-lattice assertion at other primes dividing m.

## Two eight-position examples

* For a=1, f=21 and N=47. The integral centered covariance has full Smith list
```
1, 47, 47, 987, 987, 987, 987, 196413.
```
The zero-sum part sees the factors at 3, 7 and 47. The constant scalar is (987+8)/5=199, which is a new bad prime, and is a unit at 5. The determinant is odd, settling the remaining prime dividing m=8.

* For a=2, f=85 and N=257. The full Smith list is
```
2, 514, 514, 43690, 43690, 43690, 43690, 111016290.
```
The constant scalar is (43690+2048)/9=5082=2*3*7*11². The prime 2 falls in the all-directions weighting case. These factors concern centered *integer counts*. If a prime divides N, one cannot divide those counts by N² in that field.

The replay enumerates the weighted legal words directly and checks the raw observation ranks at the listed primes. The valuations above also distinguish higher powers, e.g. the extra square of 11 in the second example.

```js
function board(a){
 const m=8;let N=0,u=0;const J=Array(m).fill(0);
 for(let x=0;x<2**m;x++)if(!(x&(x>>1))&&!((x&1)&&(x>>(m-1)&1))){
  const w=a**(x.toString(2).split("1").length-1);N+=w;
  if(x&1){u+=w;for(let i=0;i<m;i++)J[i]+=w*(x>>i&1);}
 }
 const C=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>N*J[(j-i+m)%m]-u*u));
 function rank(p){
  const A=C.map(r=>r.map(x=>(x%p+p)%p));let t=0;
  for(let j=0;j<m;j++){
   let k=A.findIndex((r,i)=>i>=t&&r[j]);if(k<0)continue;
   [A[t],A[k]]=[A[k],A[t]];
   let d=1;while(A[t][j]*d%p!==1)d++;
   A[t]=A[t].map(x=>x*d%p);
   for(let i=t+1;i<m;i++){const c=A[i][j];A[i]=A[i].map((x,k)=>((x-c*A[t][k])%p+p)%p);}
   t++;
  }
  return t;
 }
 return {a,N,u,J,rank:[2,3,5,7,11,17,47,199,257].map(p=>[p,rank(p)])};
}
console.log(board(1),board(2));
```
