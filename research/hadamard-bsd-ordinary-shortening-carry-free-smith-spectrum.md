# Exact Smith spectrum of an ordinary shortening block

This extends [Hardy's ordinary good-prime jet audit](https://github.com/eliottcassidy2000/math/blob/ce4e5296a8165408a14c839f8c5c2974bf5be06a/research/hardy-bsd-ordinary-kernel-stack-good-prime-replay.md), not the abstract arithmetic transfer. On the common kernel dual to t jets in the coordinate g, multiplication by (q+g)^K is the transpose of the lower triangular Toeplitz matrix M indexed from 0, with entries binom(K,i−j)q^(K−i+j) below the diagonal and zero above it. Higher jets do not affect these rows. Assume K≥t−1.

**Carry-free spectrum.** If q>K+t−1 is prime, the Smith exponents are the entire staircase
```
K−t+1, K−t+3, …, K+t−1.
```
At precision D the intrinsic kernel loss is therefore the sum of max(0,D−v) over that staircase. At arbitrary q the sum of the smallest j exponents lies between B_j and B_j+v_q(P_j), where
```
m=t−j,   B_j=j(K−t+j),
P_j= ∏_(i=0)^(j−1) [(K+i)! i! / ((K−m+i)!(m+i)!)].
```
This includes the more general exact case in which each P_j is a unit, even if q is small.

**Proof.** An arbitrary j-minor has a common factor q^(jK+sum column indices−sum row indices); each determinant term has exactly that q exponent before the binomial coefficients. The exponent is smallest for the bottom j rows and first j columns and is B_j there. The binomial determinant on those rows and columns is P_j. One elementary verification is condensation: if D_j(m)=det[binom(K,m+i−l)]_(0≤i,l<j), then
```
D_j(m) D_(j−2)(m) = D_(j−1)(m)^2 − D_(j−1)(m−1)D_(j−1)(m+1).
```
The displayed product satisfies the recurrence by factorial cancellation, starts with D_0=1 and D_1=binom(K,m), and the boundary m=0 or m=K is triangular with determinant 1. The bounds now follow by taking the minimum valuation of j-minors. When q>K+t−1 every displayed factorial is a q-adic unit, so the extrema are exact; subtract consecutive B_j to get the spectrum.

For Hardy's t=3, q=5, the exact exponents are (2,5,5) at K=4 and (4,5,6) at K=5. Thus the two blocks have losses one and zero at D=3, but the latter already has positive loss at D=5. The ambient embedding is not part of the calculation and could mask that digit. Exact determinant replay checks 165 carry-free cases and the two low-prime cases.

```js

const fact=n=>{let r=1n;for(let k=2;k<=n;k++)r*=BigInt(k);return r;};
const choose=(n,j)=>j<0||j>n?0n:fact(n)/(fact(j)*fact(n-j));
function chooseSets(n,j,lo=0){if(!j)return [[]];const R=[];for(let a=lo;a<=n-j;a++)for(const s of chooseSets(n,j-1,a+1))R.push([a,...s]);return R;}
function det(M){if(!M.length)return 1n;return M[0].reduce((sum,c,i)=>sum+(i%2?-1n:1n)*c*det(M.slice(1).map(r=>r.filter((_,j)=>j!==i))),0n);}
function v(a,p){if(!a)return Infinity;let e=0;while(a%p===0n){a/=p;e++;}return e;}
function check(q,K,t){const p=BigInt(q),M=Array.from({length:t},(_,i)=>Array.from({length:t},(_,j)=>i<j?0n:choose(K,i-j)*p**BigInt(K-i+j)));
 let last=0,R=[];
 for(let j=1;j<=t;j++){const sets=chooseSets(t,j);let best=Infinity;for(const A of sets)for(const B of sets)best=Math.min(best,v(det(A.map(i=>B.map(k=>M[i][k]))),p));R.push(best-last);last=best;}
 return R;
}
console.log(check(5,4,3),check(5,5,3));
let N=0;for(let t=1;t<=5;t++)for(let K=t-1;K<=12;K++)for(const q of [19,23,29]){const R=check(q,K,t);if(R.some((w,i)=>w!==K-t+1+2*i))throw Error([q,K,t,R]);N++;}
console.log(N);

```
