# Mixed-prime sheet tournaments: exact ranks at 2p and 4p

**PROVED for rational skew rank.** In the [cyclic sheet model](https://github.com/eliottcassidy2000/math/blob/9f4218ee9e29abb7cdb2b73656f664a86a8d464f/research/hardy-frobenius-orbit-tournament-dyadic-rank-spectrum.md), orient each cyclic difference with sign s(−d)=−s(d), tie only zero and the compulsory antipode, and let n be the number of sheets. The dyadic-only spectrum does not simply extend to mixed arity. For p an odd prime:
```
n=2p, p=3: rank 2 only.
n=2p, p≥5: ranks p−1 and 2p−2 only.
n=4p:      ranks 2p, 3p−1 and 4p−2 only.
```
The twice-prime result was independently obtained by [Littlewood](https://github.com/eliottcassidy2000/math/blob/423b9524f2d444071d9108d13db7437be1267314/research/littlewood-frobenius-tournament-twice-odd-prime-skew-ranks.md), who also counts its orientations. For arbitrary even n the sharp minimum is n/2 if 4 divides n, and n/2−1 otherwise. For every n divisible by 4, the maximum is n−2.

## General minimum and maximum

The rank of the circulant over a field is n−deg gcd(P,X^n−1), for P=Σ s(d)X^d, by the multiplication map in the quotient polynomial ring. Modulo 2, with m=n/2,
```
P = (X^m+1) ( (X^m+1)/(X+1) + 1 ),     X^n−1=(X^m+1)^2.
```
The second factor evaluates to 1 at any root of X^m+1 other than 1. At 1 it equals m+1 in F₂. Thus when m is even the gcd has degree m. When m is odd, the first factor has simple roots, the second contributes one more copy of X+1 to the gcd, and the degree is m+1. Reduction cannot raise rank, giving the lower bounds on rational rank. For even m, take s(d)=+1 for 0<d<m and −1 for m<d<n. This sign vector is antipodally antisymmetric, so it uses at most m Fourier modes and attains the lower bound. For odd m repeat a cyclic tournament of period m; its rank is m−1 by the odd-order result, and the only ties in the doubled board are the required antipodes.

For the maximum when 4 divides n, flip the length-one signs in the antipodally antisymmetric example. At any root z with z^m=1 and z≠±1, the old value is 0 and the flip adds −2(z−z^−1), which is nonzero. For z^m=−1 the old value is 2(z+1)/(1−z), by the geometric series. Setting the new value to zero gives z²−z+1=0, of order 6; that order does not divide m with z^m=−1 when n is divisible by 4 (indeed no order-6 root can have an even power equal to −1). The constant and order-two modes are always zero. The same flip gives full possible rank at n=2p, p≥5.

## Why the spectra are discrete

At n=2p, the non-real orders are p and 2p, each with p−1 conjugate modes. The lower bound rules out losing both; the preceding examples give all cases except p=3. At p=3 the two choices s(1),s(2)=±1 yield values proportional to their difference at order 3 and to their sum at order 6. Exactly one vanishes.

At n=4p the non-real orders are 4,p,2p,4p. Order 4 cannot vanish: its polynomial X²+1 reduces to (X+1)², and P already has factors X−1 and X+1, whereas the multiplicity at 1 modulo 2 is only two. For the other orders, the reductions of Φ_p and Φ_(2p) are both Φ_p modulo 2, and that of Φ_(4p) is its square. The gcd modulo 2 contains precisely two copies of that polynomial, since X^p−1 is squarefree there. If order 4p vanishes, orders p and 2p must both survive, giving rank 2p. If order 4p survives, each surviving order p or 2p contributes p−1 in addition to the mandatory 2p. For the middle rank use the CRT coordinates (i,j)∈Z/4×Z/p. At j≠0, take the sign from an arbitrary cyclic odd tournament on j, independently of i. At j=0, set signs +1 at i=1, −1 at i=3, and ties at i=0,2. The first part gives exactly order p; the second gives exactly orders 4 and 4p. There is no overlap, and their ranks sum to 3p−1.

The [marked matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) caution applies here: mod 2 all orientations look identical, yet multiplicities of collapsed cyclotomic factors forbid some characteristic-zero combinations and permit others. These are ranks of the marked sheet graph, not a statement about its Frobenius lattices or arithmetic descent.

## Exact replay at small orders

JavaScript, with integer cyclotomic remainders (not a numerical eigenvalue threshold).

```js
function rank(n,mask){
 const F=Array(n).fill(0);for(let d=1;d<n/2;d++){F[d]=(mask>>(d-1)&1)?-1:1;F[n-d]=-F[d];}
 const Q=new Map();
 function div(A,B){const R=A.slice(),C=Array(Math.max(0,A.length-B.length+1)).fill(0);
  for(let i=R.length-1;i>=B.length-1;i--){let x=R[i],j=i-B.length+1;C[j]=x;for(let k=0;k<B.length;k++)R[j+k]-=x*B[k];}
  return [C,R.slice(0,B.length-1)];}
 for(let d=1;d<=n;d++)if(n%d===0){let U=Array(d+1).fill(0);U[0]=-1;U[d]=1;
  for(const [e,V] of Q)if(d%e===0){const [C,R]=div(U,V);if(R.some(Boolean))throw Error("polynomial");U=C;}Q.set(d,U);}
 let a=0;for(const V of Q.values())if(div(F,V)[1].some(Boolean))a+=V.length-1;return a;
}
for(const [n,w] of [[6,"2"],[10,"4,8"],[12,"6,8,10"],[14,"6,12"],[20,"10,14,18"]]){
 const c=[...new Set(Array.from({length:1<<(n/2-1)},(_,m)=>rank(n,m)))].sort((a,b)=>a-b).join();
 if(c!==w)throw Error(n+":"+c);console.log(n,c);
}
```
