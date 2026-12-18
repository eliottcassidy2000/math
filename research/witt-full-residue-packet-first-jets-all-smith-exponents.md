# The full residue packet with two Hasse reads: every Smith exponent

Take p centers c+p^v u_i in Z_p, where v≥1 and the u_i run through distinct residues modulo p. Read value and first derivative at every center, for polynomials of degree <2p. The Smith exponents, with multiplicity, are exactly
```
0 and vj (0≤j≤p−2);
(p−1)v+1;
vj (p+1≤j≤2p−2);
(2p−1)v−1.
```
The profile is unchanged by **arbitrary** higher-digit lifts of the full packet. For p=5,v=1 it is (0,0,1,2,3,5,6,7,8,8). For p=3,v=1 it is (0,0,1,3,4,4). The prior [local reciprocal result](https://github.com/eliottcassidy2000/abstract-structures/blob/35e3d7b6d8da4eeb12f8ad4ddf9bf33b76faf880/abstract-concepts/witt-many-center-hermite-worst-smith-precision.md) sees the last loss. This gives all directions and extends the [tame jet-histogram theorem](https://github.com/eliottcassidy2000/math/blob/bd824b3ebf6bed21733e606653c5f2e592b09914/research/witt-many-center-tame-hasse-smith-by-jet-histogram.md) to this wild packet.

## Integral reduction
Translate c to zero and put P=p^v, Q(x)=∏(x−P u_i), q(X)=∏(X−u_i). Monic division expresses f=A+QB with both degrees <p, by an integral triangular change of basis. Apply inverse normalized Vandermonde to each report bank; it is integral since the residues are distinct. On coefficient index i the value report is P^i A_i. The derivative bank consists of the diagonal derivative map iP^(i−1) A_i in row i−1 and the matrix U diag(P^(p−1+j)) on B, where U represents multiplication by q' in Z_p[X]/q. Its reduction is −I since q≡X^p−X. Use the unit value read of A_0 and the derivative pivots for A_1 through A_(p−1). The remaining value rows subtract each derivative row times P/i; after removing row units the B block is
```
diag(P,…,P,1) U diag(P^(p−1+j))_(j=0,…,p−1).
```
These pivots are legal because the B-block contributions are divisible by the derivative pivot powers. They record the first p exponents.

The upper-left (p−1)-square part of U is invertible. Normalize it by upper-row operations, then clear the upper part of the last column with earlier columns; the powers P^(p−1−j) make this integral. Thus the first p−1 diagonal entries are P^(p+j), the last diagonal is a unit times P^(2p−2), and the last row's earlier entries are P^(p−1+j)d_j with
```
d_j = [X^(p−1)](q' X^j mod q) = Σ_i u_i^j.
```
The equality follows from leading coefficients in Lagrange interpolation. In particular d_0=p exactly and each d_j for 1≤j≤p−2 is divisible by p. Pivot on the last row's first entry P^(p−1)p. First clear column zero in its other row using an integral multiplier, then clear the last row's other entries using this pivot. This introduces entries in the remaining first row that, in columns 1 through p−2, are divisible by their diagonal powers P^(p+j), so they clear again. Its remaining last-column entry is a unit times P^(2p−1)/p. This gives the last p exponents and proves independence of the higher digits. Nothing here identifies the full original Witt filtration or global absolute shtuka.

Exact modular pivots verified seven primes, four collision depths and five different lifts of each full residue packet, for 140 checks.

```js
console.log((()=>{
const vp=(a,p)=>{if(a===0n)return Infinity;let e=0;while(a%p===0n){a/=p;e++}return e};
const gcdex=(a,b)=>{let u=1n,v=0n;while(b){const n=a/b;[a,b]=[b,a-n*b];[u,v]=[v,u-n*v]}return u};
const sort=x=>x.sort((a,b)=>a-b);
let checked=0;
for(const pn of [2,3,5,7,11,13,17])for(let dep=1;dep<=4;dep++)for(let seed=0;seed<5;seed++){
const p=BigInt(pn),P=p**BigInt(dep),N=2*pn,M=p**BigInt(2*pn*dep+5),mod=x=>((x%M)+M)%M;
const centers=Array.from({length:pn},(_,i)=>(BigInt(i)+p*BigInt((i*i*53+i*seed*7+seed*13)%101))*P);
const T=centers.flatMap(c=>[Array.from({length:N},(_,j)=>mod(c**BigInt(j))),Array.from({length:N},(_,j)=>j===0?0n:mod(BigInt(j)*c**BigInt(j-1)))]);
const E=[];
for(let j=0;j<N;j++){let a=j,b=j;for(let x=j;x<N;x++)for(let y=j;y<N;y++)if(vp(T[x][y],p)<vp(T[a][b],p)){a=x;b=y}
 [T[j],T[a]]=[T[a],T[j]];for(let i=j;i<N;i++)[T[i][j],T[i][b]]=[T[i][b],T[i][j]];
 let v=vp(T[j][j],p),pv=p**BigInt(v),inv=gcdex(T[j][j]/pv,M);E.push(v);
 for(let i=j+1;i<N;i++){let x=mod(T[i][j]/pv*inv);for(let k=j;k<N;k++)T[i][k]=mod(T[i][k]-x*T[j][k]);}
}
const expected=[0,...Array.from({length:pn-1},(_,j)=>dep*j),dep*(pn-1)+1,...Array.from({length:pn-2},(_,j)=>dep*(pn+j+1)),dep*(2*pn-1)-1];
if(sort(E).join()!==sort(expected).join())throw Error(JSON.stringify({pn,dep,seed,E,expected}));checked++;
}
return checked;
})())
```
