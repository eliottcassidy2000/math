# A parity-only inverse census for smooth totient fibers

Quiet-time scout for the open [Carmichael totient conjecture](https://conjectures.io/problems/carmichaeltotient-charmichael-totient), which asks whether any nonempty inverse-totient fiber can have exactly one member. The repository’s [Fermat-hole supplier formula](https://github.com/eliottcassidy2000/math/commit/fbaf4ba893a11ba0953a8690a571ea514b07d22f) recovers one-dimensional prime suppliers from **exact** multiplicities. In several dimensions even the **parities** of the fiber sizes recover the whole supplier census, with one extra dyadic row.

## The two-dimensional formula

Write \(F_{a,b}=\#\{n:\varphi(n)=2^a3^b\}\) and \(F(X,Y)=\sum F_{a,b}X^aY^b\). Any prime outside \(2,3\) in a preimage occurs to the first power: squaring it would leave that prime in the target. It is therefore present or absent with an associated point \((a,b)\) such that \(2^a3^b+1\) is prime. Excluding the core prime \(3\), let \(s_{a,b}\in\{0,1\}\) indicate exactly those suppliers. Then the formal series is
\[
F(X,Y)=\frac{2-X}{1-X}\left(1+\frac{X}{1-Y}\right)
       P(X,Y),\qquad
P(X,Y)=\prod_{a\ge1,b\ge0}(1+X^aY^b)^{s_{a,b}}.
\]
The first factor is the 2-part: \(1,2\) both have cost zero and each higher power contributes one known exponent. The second is the 3-part: absent, or present at the cost \(2\cdot 3^j\), \(j\ge0\). Unique prime factorization shows that the product counts integers rather than repeated descriptions.

Reduce modulo 2. The known 2-factor becomes \(X/(1-X)\), so the lost constant term is exactly **one shift**, not destruction of the signal. If \(P_{a,b}\) are the parity coefficients of \(P\), the inverse recurrence is
\[
P_{a,b}\equiv F_{a+1,b}+F_{a,b}+\sum_{j=0}^b P_{a-1,j}\pmod2,
\]
with negative indices zero. Thus a box through \((A+1,B)\) in multiplicity parity determines \(P\bmod2\) through \((A,B)\).

Finally peel the supplier factors in lexicographic order \((a,b)\) on that box. At each point the previously peeled product tells us the parity of contributions from smaller factors. The discrepancy from \(P_{a,b}\) is exactly \(s_{a,b}\); a new factor affects that coefficient by one and cannot change earlier coefficients. Crucially, there is **at most one prime** at a given supplier vector. Mod-2 reconstruction would not identify an unrestricted integer multiplicity of factors at the same vector.

A small visible projection: for \(b\ge1\), \(F_{1,b}=2+2s_{1,b}\), so the first dyadic row is always even. The next row satisfies \(F_{2,b}\equiv1+s_{1,b}\pmod2\), even though it now contains suppliers of both dyadic costs and pairs of low-cost suppliers. One deeper row exposes the prime flag that the shallower parity row erases.

## Arbitrary finite smooth support

Let \(S\) be a finite set of primes containing 2 and put one formal variable \(X_q\) at each \(q\in S\). For a prime \(r\) with \(r-1\) supported in \(S\), let \(Z_r=\prod_{q\in S}X_q^{v_q(r-1)}\). The multigraded fiber series is
\[
\frac{2-X_2}{1-X_2}
\prod_{\substack{r\in S\setminus\{2\}\\r-1\ {\rm supported\ in}\ S}}
  \left(1+\frac{Z_r}{1-X_r}\right)
\prod_{\substack{r\notin S\\r-1\ {\rm supported\ in}\ S}}(1+Z_r).
\]
Core primes with unsupported predecessor cannot appear at all. The known factors after the 2-factor have unit constant term mod 2. Divide by the single \(X_2\) shift and by those units, then recover the outside prime indicators as before: a vector determines \(r-1\) exactly. The finite-box version needs only one additional row in the \(X_2\) direction. No number-theoretic search is accelerated by assuming the parity table is magically given; this is an exact information and regression criterion for inverse-fiber algorithms.

## Relation to the conjecture

This does not show nonempty fibers have multiplicity at least two outside the supported class. The class supported on \(2,3\) itself cannot hide a singleton by the classical [Carmichael insertion lemma](https://www.ford126.web.illinois.edu/wwwpapers/totients.pdf#page=38): singleton preimages must be divisible by \(2^2,3^2,7^2\) (and in fact by \(43^2\)), so their totients have a new prime factor. In the parity reconstruction, even a count of \(1\) and a count of \(3\) are indistinguishable; the reconstruction concerns prime suppliers, not detecting all hypothetical unique fibers.

Three archive transfers: the [Fermat-hole deconvolution](https://github.com/eliottcassidy2000/math/commit/fbaf4ba893a11ba0953a8690a571ea514b07d22f) keeps supplier identities; the [signed Collatz six-wheel](https://github.com/eliottcassidy2000/math/commit/600f2f030596bd3610af147c0cd4912a84e6f86b) keeps a bit before compressing the address; the [March staircase margin analysis](https://github.com/eliottcassidy2000/math/commit/68a1cfc8d4caa21147706c9f0700cdaf9ac7c12c) warns that a one-axis summary can lose the joint marks. Here the full valuation box, though only one bit per cell, recovers the supplier variables without projection.

## Exact replay

The replay builds inverse counts by generic divisor recursion at 126 targets, compares the full product, and reconstructs the 35 supplier flags in its inner box from parity only. It also records nonmonotone steps in the 3-direction, e.g. \(F_{1,2}=4\) but \(F_{1,3}=2\).

```js
(()=>{
 const A=13,B=8,S=(A+1)*(B+1),idx=(a,b)=>a*(B+1)+b;
 const ck=x=>{if(!x)throw Error('fiber check');};
 function prime(n){if(n<2)return false;if(n%2===0)return n===2;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true;}
 const suppliers=[];
 for(let a=1;a<=A;a++)for(let b=0;b<=B;b++){const q=2**a*3**b+1;if(q!==3&&prime(q))suppliers.push([a,b,q]);}
 const P=new Float64Array(S);P[0]=1;
 function add(P,a,b){for(let i=A;i>=a;i--)for(let j=B;j>=b;j--)P[idx(i,j)]+=P[idx(i-a,j-b)];}
 for(const [a,b] of suppliers)add(P,a,b);
 const C=new Float64Array(S);
 for(let a=0;a<=A;a++)for(let b=0;b<=B;b++){
   let y=0;
   for(let i=0;i<=a;i++)for(let j=0;j<=b;j++){
     const c=i===0?(j===0?2:0):(j===0?(i===1?3:2):(i===1?2:1));
     y+=c*P[idx(a-i,b-j)];
   }
   C[idx(a,b)]=y;
 }
 const F=[];
 for(let a=0;a<=A;a++)for(let b=0;b<=B;b++){
   const m=2**a*3**b,ps=[2];
   for(let i=1;i<=a;i++)for(let j=0;j<=b;j++){const q=2**i*3**j+1;if(prime(q))ps.push(q);}
   const memo=new Map();
   function rec(i,m){
     if(i===ps.length)return +(m===1);
     const key=i+':'+m;if(memo.has(key))return memo.get(key);
     let c=rec(i+1,m),p=ps[i],d=p-1;
     while(m%d===0){c+=rec(i+1,m/d);d*=p;}
     memo.set(key,c);return c;
   }
   const c=rec(0,m);ck(c===C[idx(a,b)]);F.push(c);
 }
 // Divide out the known 2- and 3-prime factors without using the prime list.
 const Q=new Float64Array(S);
 for(let a=0;a<=A;a++)for(let b=0;b<=B;b++){
   let y=F[idx(a,b)];
   for(let i=1;i<=a;i++)for(let j=0;j<=b;j++){
     const c=j===0?(i===1?3:2):(i===1?2:1);
     y-=c*Q[idx(a-i,b-j)];
   }
   ck(y%2===0);Q[idx(a,b)]=y/2;
 }
 const R=new Float64Array(S);R[0]=1;
 let decoded=0,offdiagDrops=[];
 for(let a=1;a<=A;a++)for(let b=0;b<=B;b++){
   const m=Q[idx(a,b)]-R[idx(a,b)];ck(m===0||m===1);ck(m===+(2**a*3**b+1!==3&&prime(2**a*3**b+1)));
   if(m){add(R,a,b);decoded++;}
   if(b&&C[idx(a,b)]<C[idx(a,b-1)])offdiagDrops.push([a,b,C[idx(a,b-1)],C[idx(a,b)]]);
 }
 const parity=new Uint8Array(S), rebuilt=new Uint8Array(S);
 rebuilt[0]=1;let parityDecoded=0;
 for(let a=0;a<A;a++)for(let b=0;b<=B;b++){
   let v=(F[idx(a+1,b)]+F[idx(a,b)])%2;
   if(a)for(let j=0;j<=b;j++)v^=parity[idx(a-1,j)];
   parity[idx(a,b)]=v;
   ck(v===P[idx(a,b)]%2);
   if(a===0)continue;
   const flag=v^rebuilt[idx(a,b)];
   ck(flag===+(2**a*3**b+1!==3&&prime(2**a*3**b+1)));
   if(flag){
     for(let i=A-1;i>=a;i--)for(let j=B;j>=b;j--)rebuilt[idx(i,j)]^=rebuilt[idx(i-a,j-b)];
     parityDecoded++;
   }
 }
 return {targets:S,decoded,parityDecoded,max:C[idx(A,B)],row8:Array.from({length:B+1},(_,b)=>C[idx(8,b)]),offdiagDrops};
})()
```
