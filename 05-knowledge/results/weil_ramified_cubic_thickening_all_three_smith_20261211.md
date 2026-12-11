# All 3-primary Smith factors of the ramified cubic thickening

2026-12-11. [The equal-power common cubic ring](https://github.com/eliottcassidy2000/math/commit/ed405cf91930c0693af50021c287abf7497473ce) has known additive rank, size of torsion, and first Smith bands away from 3. Here is the full list at the exceptional prime 3, including when the clock has an arbitrary 3-part. It complements the reciprocal simple-root normalization, which describes a different local sector.

For \(3\mid N\), set \(k=v_3(N)\), \(n=m-1\ge1\), and \(y=X-1,\ D=y^2+3y+3\). Up to its free rank-two part, the 3-local group of \(\mathbb Z[X]/(X^N-1,D^m)\) has Smith index
\[
\begin{split}
 J_k(s,n)&=0\quad(s\le0),\\
 J_1(s,n)&=(s-n)_+\quad(s>0),\\
 J_k(s,n)&=J_{k-1}(s-1,n)+
    \big(2s\,3^{k-1}-2n+3^{k-1}-2\big)_+
    \quad(k\ge2,\ s\ge1).
\end{split}
\]
The number of factors of exponent at least \(s\) is
\[
 3^k-2-J_k(s,n)+J_k(s-1,n).
\]
Take successive differences for the exact multiplicities. For instance, \(v_3(N)=3,\ m=10\) gives eleven \(\mathbb Z/3\), one \(\mathbb Z/27\), five \(\mathbb Z/81\), and one \(\mathbb Z/3^{11}\). The largest exponent agrees with the reciprocal-bound result in the proof thread (\(n+v_3(N/3)\)); neither the maximal exponent nor the total length alone gives this list.

## Proof

As in the cubic section calculation, multiplication by \(D\) identifies the torsion with the common quotient by \(D^n\) and \((X^N-1)/D\). The prime-to-three part of \(N\) gives an invertible geometric sum in the 3-primary completion: all this torsion is supported at \(y=0\bmod3\). Hence write
\[
 G_k=y\prod_{j=2}^{k}\Phi_{3^j}(1+y),\qquad
 A_k=\mathbb Z_3[y]/G_k.
\]
The torsion is the cokernel of multiplication by \(D^n\) on \(A_k\). Put \(J_k(s,n)\) equal to the logarithm in base 3 of the index of the sublattice of inputs whose outputs are divisible by \(3^s\). Then \(J_k(s,n)=\sum_i(s-\alpha_i)_+\) for the Smith exponents \(\alpha_i\), including zeroes in a list of length \(\deg G_k=3^k-2\); the counting rule follows. At \(k=1\), \(y=0,D=3\) and the index is as stated.

For \(k\ge2\), put \(a=3^{k-1}-2,\ e=2\cdot3^{k-1}\). The top ring \(B=\mathbb Z_3[y]/\Phi_{3^k}(1+y)\) is a DVR with uniformizer \(y\), with \(v_y(3)=e\) and \(v_y(D)=2\): \((1+y)^3-1\) has valuation 3 and \(D=((1+y)^3-1)/y\). The ring \(A_k\) is the pullback of \(A=A_{k-1}\) and \(B\) over \(S=\mathbb F_3[y]/y^a\). Indeed the top factor is 3 in \(A\), and \(G_{k-1}\) has valuation \(a\) in \(B\) since it is monic of degree \(a<e\), with all lower coefficients divisible by 3. The intersection of the two monic ideals is their product by rational coprimeness. This is the same type of gluing as in [Euclid's stationary binomial proof](https://github.com/eliottcassidy2000/math/commit/8f537a69b015e766ddb50f9e9333f8b23a1b3dc2), but the level-1 cyclotomic branch is absent and the multiplier is quadratic.

**Weighted reduction on the lower ring.** Let \(e'=2\cdot3^{k-2}\). If \(w=u+2v\ge a\), then \(y^u D^v/3\) is integral in \(A\), with residue divisible by \(y^{\max(0,w-e')}\) in \(S\). For \(k=2\), use \(A=\mathbb Z_3\) with \(y=0\). For \(k\ge3\), the first term of \((G_{k-1}-y^a)/3\) mod 3 is in degree \(a-e'\): modulo 9, replace exactly one cyclotomic factor by its lower terms, and the lowest degree comes uniquely from the constant 3 of the largest factor. Thus \(y^w/3\) is integral and has residue in \((y^{w-e'})\). Expanding \(D=y^2+3(y+1)\) shows that the only other candidate term modulo 3 after dividing is \(v y^{w-2}(y+1)\), also in that ideal. More generally, if \(u+2v\ge s(a+1)\), split the factors of weights 1 and 2 into \(s\) packets of weight at least \(a\), greedily stopping each packet just upon reaching \(a\) or \(a+1\), and keep the unused factors. The same result shows \(y^uD^v/3^s\) is integral and has residue in \((y^{\max(0,u+2v-se')})\).

**If \(2n\ge se\).** Both multipliers \(D^n/3^s\) are now integral. Their orders on the common quotient are at least \(2n-se'\) below, and exactly \(2n-se\) above when not already zero. Since the inputs agree modulo the seam, agreeing outputs impose \((a-2n+se)_+\) digits on the common input. The lower \(J_{k-1}(s-1,n)\) is zero, giving the recursion.

**If \(2n<se\).** Put \(q=se-2n>0\). The top input must be \(y^q z\); the normalized output is \(Uz\) for the \(B\)-unit \(U=y^qD^n/3^s\). For a lower input \(b\), first require \(D^n b\in3^sA\). Output gluing then determines \(\bar z\) as \(\bar U^{-1}\) times the lower normalized output. Input gluing becomes
\[
 \bar b=\bar U^{-1}\overline{(y^qD^n/3^s)b}.
\]
The normalized scalar in \(A\) is integral by the weighted reduction, with residue in \((y^{s(e-e')})\); thus the equation is equivalent to \(\bar b=0\). The lower input now costs \(a+J_{k-1}(s-1,n)\) digits, the upper input costs \(q\) and the forced \(\bar z\) costs \(a\). Subtract the \(a\) digits for the index of \(A_k\) in \(A\oplus B\). The result is \(J_{k-1}(s-1,n)+q+a\), exactly the claim.

This is a Smith result for an integral common cubic ring at finite clock length and depth, not a canonical decomposition of its ring sectors or a global arithmetic gluing theorem.

## Three archive tests

- [Quarter traces on one elliptic curve](https://github.com/eliottcassidy2000/math/commit/e6c9d86440ad1da2721b86188f4c6a06225776e5) suggested treating the prime-three coefficient mark as a different carrier rather than moving to the étale cubic coordinates valid away from three.
- [Finite Laguerre exactness](https://github.com/eliottcassidy2000/math/commit/40ee8b46561563689bbe62eb97d5cc7a44703457) suggested retaining the exact multiplication operator on a smaller finite polynomial quotient; the replay uses the degree-\(2n\) truncated basis, not the pullback basis used in the proof.
- [The canonical nonsplit cyclotomic seam](https://github.com/eliottcassidy2000/math/commit/1c2769a4b86c013a053ca35c3c49fb75484943c2) suggested enforcing input and output compatibility separately. The lower input is forced into \(3A\) only on one side of the weighted threshold.

## Exact replay

Compare all invariant factors against direct modular Smith reduction of multiplication by \(G_k\) modulo \(D^n\) on 50 matrices spanning \(k=1,\dots,5\) and \(n\le32\).

```javascript
const addmul=(a,b)=>{const v=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)v[i+j]+=a[i]*b[j];return v;};
const pow=(a,n)=>{let s=[1n];while(n--)s=addmul(s,a);return s;};
const p=3n, mod=(a,m)=>(a%m+m)%m,assert=x=>{if(!x)throw Error("ramified Smith");};
function smith(k,n){
 const g=(3**k)/3, f=pow([3n,3n,1n],n),l=f.length-1, cap=(2*k-1)*n+2,Q=p**BigInt(cap);
 // G=y sum (1+y)^(3j), independent from cyclotomic pullback.
 let v=Array(3*g-1).fill(0n);
 for(let j=0;j<g;j++){let b=1n;for(let i=0;i<=3*j;i++){v[i+1]+=b;b=b*BigInt(3*j-i)/BigInt(i+1);}}
 for(let i=v.length-1;i>=l;i--)for(let j=0;j<l;j++)v[i-l+j]=mod(v[i-l+j]-v[i]*f[j],Q);
 v=Array.from({length:l},(_,i)=>mod(v[i]??0n,Q));
 const cols=[];
 for(let i=0;i<l;i++){cols.push(v);const a=v[l-1];v=[0n,...v.slice(0,-1)].map((w,j)=>mod(w-a*f[j],Q));}
 const A=cols.map((_,i)=>cols.map(v=>v[i])),out=[];
 const val=x=>{if(!x)return cap;let s=0;while(x%p===0n){s++;x/=p;}return s;};
 const inv=(a,m)=>{let b=m,x=1n,y=0n;while(b){let d=a/b;[a,b]=[b,a-d*b];[x,y]=[y,x-d*y];}return mod(x,m);};
 for(let i=0;i<l;i++){
   let w=i,z=i,m=cap;
   for(let j=i;j<l;j++)for(let v=i;v<l;v++){const t=val(A[j][v]);if(t<m){w=j;z=v;m=t;}}
   assert(m<cap);out.push(m);[A[i],A[w]]=[A[w],A[i]];for(const row of A)[row[i],row[z]]=[row[z],row[i]];
   const s=p**BigInt(m),u=inv(A[i][i]/s,Q/s);
   for(let j=i+1;j<l;j++){const t=mod(A[j][i]/s*u,Q/s);if(t)for(let v=i+1;v<l;v++)A[j][v]=mod(A[j][v]-t*A[i][v],Q);}
 }
 return out.filter(x=>x);
}
function J(k,s,n){
 if(s<=0)return 0;if(k===1)return Math.max(0,s-n);
 const a=3**(k-1)-2,e=2*3**(k-1);
 return J(k-1,s-1,n)+Math.max(0,s*e-2*n+a);
}
const check=[];
for(let k=1;k<=5;k++)for(const n of [1,2,3,4,6,9,12,17,24,32]){
 const ex=smith(k,n),P=3**k-2;
 assert(ex.reduce((x,y)=>x+y,0)===(2*k-1)*n);
 for(let s=1;s<=k+n+2;s++)assert(ex.filter(x=>x>=s).length===P-J(k,s,n)+J(k,s-1,n));
 if(k===3&&n===9)check.push(ex);
}
assert(String(check[0])==='1,1,1,1,1,1,1,1,1,1,1,3,4,4,4,4,4,11');
```
