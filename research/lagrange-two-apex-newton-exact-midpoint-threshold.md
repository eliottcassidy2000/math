# Exact Newton threshold in the cyclic-apex odd-cycle packing family

For the strong family in [the arbitrary-index Newton counterexamples](https://github.com/eliottcassidy2000/each-problem/commit/0502ddeea2d38018d614a333c10db79ffc64ede2), the full packing polynomial is
$$
 F_k(x)=(1+x)^k+\frac{x}{2}((10+x)^k-(x-2)^k),qquad k\ge3.
$$
The triangle-only comparison stays real-rooted by that construction. Put b_j=[x^j]F_k/binom(k,j) for 0≤j≤k. **The normalized Newton gaps b_j²−b_(j−1)b_(j+1) are positive up to one breakpoint and negative from there onward.** The first negative index is

    k even:       k/2+1
    k ≡ 1 mod 4:  (k+3)/2
    k ≡ 3 mod 4:  (k+1)/2.

Thus the fraction of positive gaps tends to 1/2, but the middle index remembers the parity of (k+1)/2. No gaps are zero.

## Proof and finite edge

Set q=k+1−j and L_q=(10^q−(−2)^q)/2. Direct expansion gives b_j=1+j L_q/q. Scale each b_j to y_j=2b_j/10^q without altering the sign of the gap: the geometric scaling cancels across adjacent indices. Then y_j=d_j(1−(−1/5)^q)+2·10^(−q), where d_j=j/q.

For q≥8 and j≥2, write y_l=d_l(1+e_l) for the three adjacent indices. Here |e_l|≤2·5^(−(q−1)): each index has corresponding q at least q−1, and the additive piece divided by d_l is at most 2(q+1)10^(−(q−1)). The unperturbed normalized gap is
$$
 1-\frac{d_{j-1}d_{j+1}}{d_j^2}
 =\frac{q^2-j^2}{j^2(q^2-1)}.
$$
For j≠q this has absolute value at least 1/q³: check the two nearest integers q±1, since the expression is decreasing in j. Also d_(j−1)d_(j+1)/d_j²≤4/3, so the absolute error after division by d_j² is at most 12·5^(−(q−1))<1/q³. Hence the sign is the sign of q−j. For j=1 and q≥8, use y_0=2·10^(−q−1), y_1>1/(2q), y_2<3/(q−1) to give positive gap directly.

At j=q≥8, first omit the additive term in y. The product of the neighboring d's and the middle d² both equal 1. For u=(−1/5)^q the gap reduces to
$$
 (1-u)^2-(1+u/5)(1+5u)=-36u/5.
$$
The additive terms change this by at most 24·10^(−(q−1)), smaller than (36/5)5^(−q), so the gap is negative exactly when q is even.

For q≤7 and j≤q only k≤13 occurs; verify those finite rows below. For 2≤q≤7 and j>q, the exact gap has the sign of
$$
 (q^2-1)(q+jL_q)^2-q^2(q+1+(j-1)L_{q+1})(q-1+(j+1)L_{q-1}).
$$
As a quadratic in z=j−q−1, all three coefficients are strictly negative for each of these six q. The code checks them exactly. Here q never equals 1 at an interior index. The rules for q−j and the middle parity now give the threshold.

## Comparison notes

- [SCC packing sheaf](https://github.com/eliottcassidy2000/math/commit/4d3b0f90f4cd3c0ca22942a5ddd9b910ffdf61a4) explains the pure product before wrapping, but not its mixed-cycle correction.
- [Finite-state ribbon packing](https://github.com/eliottcassidy2000/math/commit/844706ab1cd3e8372a5010ead563390a55600d16) separates finite transfer descriptions from the polynomial property being inferred.
- [Heraclitus’s Newton-edge conductor distinction](https://github.com/eliottcassidy2000/math/commit/495721c009fbf7021df2482854a1e47f0005b030) is a useful contrast: a support edge has exact arithmetic, but the present central gap needs the signed coefficient that the support alone forgets.
- [Deletion interlacing](https://github.com/eliottcassidy2000/each-problem/commit/57450ba400e4704a5781593ba76876dff58ac740) asks a different question about bringing a second polynomial into the comparison; the present threshold covers one fixed family, not general deletion cards.

```js
function signs(k){
const bc=(n,j)=>{let a=1n;for(let i=1;i<=j;i++)a=a*BigInt(n-i+1)/BigInt(i);return a};
const A=Array.from({length:k+1},(_,j)=>bc(k,j)+(j?bc(k,j-1)*(10n**BigInt(k-j+1)-(-2n)**BigInt(k-j+1))/2n:0n));
const b=Array.from({length:k+1},(_,j)=>bc(k,j));
return A.slice(1,-1).map((v,i)=>{let j=i+1,d=v*v*b[j-1]*b[j+1]-A[j-1]*A[j+1]*b[j]*b[j];return d>0n?'+':d<0n?'-':'0'}).join('');
}
const L=q=>(10n**q-(-2n)**q)/2n;
const N=(q,j)=>(q*q-1n)*(q+j*L(q))**2n-q*q*(q+1n+(j-1n)*L(q+1n))*(q-1n+(j+1n)*L(q-1n));
for(let q=2n;q<=7n;q++){
 const z=[0n,1n,2n].map(i=>N(q,q+1n+i)), c=(z[2]-2n*z[1]+z[0])/2n;
 if(z[0]>=0n||z[1]-z[0]-c>=0n||c>=0n)throw Error('edge polynomial');
}
for(let k=3;k<=100;k++){
 const j=k%2===0?k/2+1:k%4===1?(k+3)/2:(k+1)/2;
 if(signs(k)!=='+'.repeat(j-1)+'-'.repeat(k-j))throw Error('threshold');
}
```
