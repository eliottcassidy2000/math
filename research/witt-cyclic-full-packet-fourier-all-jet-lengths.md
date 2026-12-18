# Wild cyclic Hasse packets split into exact integral frequency blocks

Let p be any prime, P=p^v, and take centers 0 and Pζ for all (p−1)-st roots of unity ζ in Z_p. Put the same jet length h at every center and allow degree <ph. The complete Hasse matrix is integrally equivalent to h unit pivots and p−1 independent square matrices of size h:
```
B_r[j,d] = binom(d,j) P^(d−j),   0≤j<h,
with h≤d<ph and d ≡ r mod (p−1).
```
Thus at every prime and jet length the entire wild Smith profile is reconstructed from small binomial blocks. No assumption h<p is needed. This complements the [arbitrary-lift two-read theorem](https://github.com/eliottcassidy2000/math/blob/9ad2e39b4a4eb71b4746db13a7cf580e8f615f83/research/witt-full-residue-packet-first-jets-all-smith-exponents.md); for more than two reads here the symmetry assumption is on the actual lifted centers, not just their residues.

## Exact transforms
The origin reports yield the h coefficient pivots 0 through h−1. On nonzero centers, multiply the row of order j at Pζ by ζ^j, an integral unit. Its column d then has character ζ^d, with numerical coefficient binom(d,j)P^(d−j). Apply the cyclic Fourier transform to these rows, **separately for each j**. It and its inverse are integral over Z_p because p−1 is a unit. Character orthogonality produces precisely the indicated blocks; use the origin pivots to eliminate the columns d<h. Each residual character has h columns because the consecutive range has length (p−1)h. At p=2 the character group is trivial and the reduction still works.

For each block its normalized determinant, after stripping the row and column powers of P, is a unit even if h≥p: the functions binom(d,j) in the degree variable have leading coefficient 1/j!, and the column degrees lie in an arithmetic progression of step p−1. The Vandermonde product cancels the entire product of factorials, leaving (p−1)^(h(h−1)/2) up to sign. Hence the sums of the individual Smith profiles can also be checked without running elimination. At p=5 and v=1, with **three** reads at each center, the full profile is
```
0,0,0,1,2,4,5,6,7,8,9,11,12,12,13.
```

## More general exact symmetry
The same transform works for any subgroup of the (p−1)-st roots of unity and any union of its full nonzero orbits, even if different orbits have different jet lengths and different valuations. The length need only be constant *within* an orbit. First remove the origin pivots if present. For orbit representative a and order j, weight its rows by ζ^j, then take the orbit Fourier transform. The resulting row on character r has entries binom(d,j)a^(d−j) only for degrees congruent to r modulo the subgroup order; use zero for d<j. Some blocks can be rectangular. Their integral direct sum, not their separate projection to a chosen prime digit, recovers the original matrix. This is an exact separation of named arithmetic perspectives, not a construction of the global absolute shtuka.

Replay: modular Smith elimination on the full matrix and separately on the Fourier blocks agrees in all 75 cases (primes 2,3,5,7,11, lengths 1 to 5 and depths 1 to 3).

```js
console.log((()=>{
const binom=(n,k)=>{let c=1n;for(let j=1;j<=k;j++)c=c*BigInt(n-j+1)/BigInt(j);return c};
const pow=(a,b,m)=>{let r=1n;for(;b;b>>=1){if(b&1)r=r*a%m;a=a*a%m}return r};
const eg=(a,b)=>{let s=1n,t=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[s,t]=[t,s-q*t]}return s};
const ord=(a,p)=>{if(a===0n)return Infinity;let v=0;while(a%p===0n){a/=p;v++}return v};
const smith=(A,p,M)=>{const n=A.length,out=[],mod=x=>((x%M)+M)%M;for(let q=0;q<n;q++){
let r=q,s=q;for(let i=q;i<n;i++)for(let j=q;j<n;j++)if(ord(A[i][j],p)<ord(A[r][s],p)){r=i;s=j}
 [A[q],A[r]]=[A[r],A[q]];for(let i=q;i<n;i++)[A[i][s],A[i][q]]=[A[i][q],A[i][s]];
 let w=ord(A[q][q],p),P=p**BigInt(w), inv=eg(A[q][q]/P,M);out.push(w);
 for(let i=q+1;i<n;i++){let x=mod(A[i][q]/P*inv);for(let j=q;j<n;j++)A[i][j]=mod(A[i][j]-x*A[q][j]);}
}return out};
let cases=0;
for(const pn of [2,3,5,7,11])for(let h=1;h<=5;h++)for(let dep=1;dep<=3;dep++){
 const p=BigInt(pn),n=h*pn,M=p**BigInt(n*dep+8),c=p**BigInt(dep);
 let centers=[0n];for(let i=1;i<pn;i++){let u=BigInt(i);for(let k=0;k<n*dep+8;k++)u=pow(u,pn,M);centers.push(c*u%M)}
 const A=centers.flatMap(a=>Array.from({length:h},(_,j)=>Array.from({length:n},(_,d)=>d<j?0n:binom(d,j)*pow(a,d-j,M)%M)));
 const exact=smith(A,p,M),block=Array(h).fill(0);
 for(let r=0;r<pn-1;r++){
 const ds=Array.from({length:n-h},(_,i)=>i+h).filter(d=>d%(pn-1)===r);
 const B=Array.from({length:h},(_,j)=>ds.map(d=>binom(d,j)*pow(c,d-j,M)%M));
 block.push(...smith(B,p,M));
 }
 if(exact.sort((a,b)=>a-b).join()!==block.sort((a,b)=>a-b).join())throw Error(JSON.stringify({pn,h,dep,exact,block}));
 if(pn===5&&dep===1&&h===3)console.log(exact.join(","));
 cases++;
}
return cases;
})())
```
