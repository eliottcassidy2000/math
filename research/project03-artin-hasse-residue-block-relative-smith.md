# Artin–Hasse residue blocks for the marked wild/tame jet comparison

This extends the [normalized logarithmic lattice](https://github.com/eliottcassidy2000/absolute-shtuka/blob/50891528af34a697bf0f90892ae243cd6e4ba6af/research/project03-normalized-jet-logarithmic-marked-lattice.md) from maximum denominators to the full first two layers of relative elementary divisors. All results are local at one prime.

Work in Q_p[T]/(T^(N+1)). The tame lattice A has basis T^j and the normalized wild lattice B has basis log(1+T)^j, 0 ≤ j ≤ N. Write the relative Smith exponents as the list e_i for which there is a basis b_i of A such that p^(e_i)b_i is a basis of B. Thus a negative exponent contributes its absolute value to log_p[B:A∩B], and a positive one contributes to log_p[A:A∩B].

## Exact marked transport, every degree

Let L(z)=Σ_{i≥0}z^(p^i)/p^i and E(z)=exp(L(z)). The substitution T=E(z)−1 is an integral change of coordinate, with integral inverse and linear coefficient 1. Indeed E(z)=∏_{m≥1,p∤m}(1−z^m)^(−μ(m)/m); taking logarithms reduces this formula to Σ_{m|n,p∤m} μ(m), the indicator that n is a power of p. Binomial expansion with Z_p exponents proves integrality. See [Lurie's Artin–Hasse lecture](https://www.math.ias.edu/~lurie/205notes/Lecture7-Exponential.pdf) for the classical exponential and its Frobenius context.

The tame lattice is now the monomial lattice in z; the **same named wild generator** of grade j becomes L(z)^j. Every p^i−1 is divisible by p−1. Therefore one splits off the constant 1, then splits both lattices into blocks of positive grades j mod (p−1), with no cross-block cancellation. In each block the row j+k(p−1), column j entry is exactly

    [Y^k] ( Σ_{i≥0} Y^((p^i−1)/(p−1))/p^i )^j.

The Frobenius recursion L(z)=z+p^(−1)L(z^p) is guarded by degree: iteration of the right side from zero fixes every finite truncation after finitely many steps. This is a concrete arithmetic fixed point, not an application of Kleene's program-index fixed-point theorem; its finite cuts are compatible because they are all computed from the same substitution. It does not identify Frobenius transports between distinct primes.

## Closed profile for odd p and N ≤ 3(p−1)

Represent the positive residue classes by j=1,...,p−1, omitting j>N. Each block has one, two, or three grades. The constant and every singleton contribute 0, and every two-grade block contributes (−1,+1).

For three grades the matrix is lower unitriangular with lower entries a=j/p, b=(j+p−1)/p, c=binom(j,2)/p², at (2,1), (3,2), (3,1). Its inverse has corresponding entries −a, −b, ab−c. For j=1, b=1 and c=0, so the smallest entry valuation in each direction is −1. For 2≤j≤p−1, c and ab−c=j(j+2p−1)/(2p²) both have valuation −2. In a determinant-one 3×3 block the smallest exponent is the minimum entry valuation, the largest is minus the minimum inverse entry valuation, and their sum with the middle exponent is zero. Hence the exceptional block j=1 has (−1,0,+1); every other three-grade block has (−2,0,+2). For length two the same calculation uses just j/p.

The first two-digit loss occurs exactly at degree 2p, not 2p−1. At N=3(p−1) there are p−2 two-digit channels and one one-digit channel on **each** side. Both overlap quotients are abstractly (Z/p²)^(p−2) ⊕ Z/p, so each index is p^(2p−3), even though the comparison determinant is 1. For p=5 and N=12 this gives three two-digit channels and one one-digit channel in each direction.

## Independent replay

The following JavaScript checks the profile for 204 pairs (p,N), starting in the original T coordinate rather than constructing the residue blocks. It builds the exact truncated logarithm powers using a common denominator, then computes local pivot valuations by modular elimination.

```js
function verify(){
const gcd=(a,b)=>b?gcd(b,a%b):a;
const inv=(a,m)=>{let b=m,s=1n,t=0n;while(b){let q=a/b;[a,b]=[b,a%b];[s,t]=[t,s-q*t]}if(a!==1n)throw Error('nonunit');return (s%m+m)%m};
let cases=0;
for(const q of [3,5,7,11,13,17,19])for(let N=1;N<=3*(q-1);N++){
 const p=BigInt(q); let D=1n;for(let k=1n;k<=N;k++)D=D*k/gcd(D,k);
 const shift=D%p===0n?N:0, M=p**BigInt(shift+5), pow=Array.from({length:N+1},(_,i)=>D**BigInt(i)%M);
 const C=Array.from({length:N+1},()=>Array(N+1).fill(0n));
 let u=Array(N+1).fill(0n);u[0]=1n;for(let j=0;j<=N;j++){
 for(let i=0;i<=N;i++)C[i][j]=u[i]*pow[N-j]%M;
 let v=Array(N+1).fill(0n);for(let i=0;i<=N;i++)for(let k=1;k<=N-i;k++)v[i+k]=(v[i+k]+u[i]*(D/BigInt(k))*BigInt(k%2?1:-1))%M;
 u=v.map(x=>(x+M)%M);}
 const val=x=>{if(!x)return shift+5;let k=0;while(x%p===0n){k++;x/=p}return k;};
 let e=[];for(let j=0;j<=N;j++){
 let a=j,b=j;for(let i=j;i<=N;i++)for(let k=j;k<=N;k++)if(val(C[i][k])<val(C[a][b]))[a,b]=[i,k];
 [C[a],C[j]]=[C[j],C[a]];for(let i=j;i<=N;i++)[C[i][b],C[i][j]]=[C[i][j],C[i][b]];
 let v=val(C[j][j]), d=p**BigInt(v), m=M/d, z=inv(C[j][j]/d,m);e.push(v-shift);
 for(let i=j+1;i<=N;i++){let t=C[i][j]/d*z%m; for(let k=j+1;k<=N;k++)C[i][k]=((C[i][k]-t*C[j][k])%M+M)%M;}
 }
 let wanted=[0];for(let j=1;j<q&&j<=N;j++){let l=1+Math.floor((N-j)/(q-1));if(l===1)wanted.push(0);else if(l===2)wanted.push(-1,1);else if(j===1)wanted.push(-1,0,1);else wanted.push(-2,0,2);}
 wanted.sort((a,b)=>a-b);if(String(e)!==String(wanted))throw Error([q,N,e,wanted].join(':'));cases++;
}
return cases;}
console.log(verify());
```
