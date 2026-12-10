# The S225 dyadic/septimal clocks have an exact first-arrival law

Dec 10, 2026. This is an archimedean complement to [Gauss's six-clock seed menu](gauss_chan_pak_two_seed_six_clock_full_lifts_20261210.md) and Euclid's nonresonant seven-clock calculation. We use the original four-vertex state \(x=(5,1,7,1)\) and the same S225 graft matrix \(K\). Let \(h_j=(K^jx)_1\), the genuine Hamilton count at graft depth j.

For arbitrary \(A\ge5\) (allowed to grow with n), draw a uniform odd residue modulo \(2^A\) and an independent uniform residue modulo \(7^n\). Write \(D=2^{A-1}\), \(T=3D7^n\). Let \(J\) be the first positive graft depth meeting both targets. As \(n\to\infty\),
\[
 \Pr(J/T>u)\longrightarrow (1-u)^3,\qquad 0\le u\le1.
\]
In particular the mean normalized depth tends to \(1/4\). Equivalently \(\log h_J/(T\log\lambda)\) has that same law, where \(\lambda\in(28,29)\) is the dominant graft eigenvalue. Therefore, even though every target can be lifted locally, a typical actual count first meeting the target is exponential in the joint modulus. This is a result for this graft and seed, not a lower bound on other ways to realize the target exactly.

## Stable dyadic phase and the three septimal branches

For \(j\ge\max(32,A)\) the first target selects exactly one depth modulo \(D\). At modulus 32, the sixteen depths starting at 32 give all odd residues, their full states recur after 16 modulo 32, and every output slope for that return is odd after division by 32. The matrix characteristic polynomial modulo 2 is \(X(X+1)^3\), giving a contractive primary part and a unit part. On the unit part \(K^{16}-I\) is divisible by 8 by \(K^{48}=K^{32}\bmod8\). On each base state its first power is divisible by 32 and subsequent powers gain at least three bits each. The binomial expansion after division by 32 is therefore an integral restricted power series, linear with unit slope modulo 2; it bijects each base phase onto its dyadic output stripe. Contributions of the contracting part vanish modulo \(2^A\) by the stated burn-in. This proves the phase claim without replacing the full-state return by the scalar one.

At 7, for each \(a\bmod6\), \(j=a+6t\) gives all seven outputs modulo 7 as \(t\bmod7\) varies. For each resulting \(j_0\bmod42\), \(K^{42}\equiv I\bmod7\) and the first output difference divided by 7 is a unit. Fix the target's units digit b. With y=b+7z, the branch \(j=j_0+42w\) gives
\[
H(w)=\big(h_{j_0+42w}-b\big)/7
\]
as a restricted power series over \(\mathbb Z_7\) via matrix binomial expansion. Every term of order at least two in the binomial expansion contributes coefficients divisible by 7, since \(7^{r-1}/r!\) is divisible by 7 for \(r\ge2\). Thus \(H(w)=c+uw+7R(w)\), \(u\) a unit, and it has a restricted integral inverse (successive substitution is contracting in coefficient supremum norm). The inverse depth is an analytic function \(F_a(z)=j_0+42H^{-1}(z)\) in \(\mathbb Z_7\); it gives the unique depth residue modulo \(7^n\) within branch a. Its reduction modulo \(7^n\) depends only on z modulo \(7^{n-1}\).

The fixed dyadic phase leaves three branches \(a=\epsilon,\epsilon+2,\epsilon+4\). For each, let \(r_a\bmod3D\) solve the dyadic phase and \(j\equiv a\bmod6\). The solution depth divided by T, modulo one, is
\[
 \frac{r_a}{T}+
 \frac{(F_a(z)-r_a)(3D)^{-1}\bmod7^n}{7^n}.
\]
Here \(r_a\) is chosen in [0,3D), and the inverse is modulo \(7^n\).

## The three branches are jointly equidistributed

It is not enough to count one seventh of each phase separately. The determinant of the three rows
\[
 (F_a(i)-F_a(0))_{a\in\{\epsilon,\epsilon+2,\epsilon+4\}},\quad i=1,2,3,
\]
has 7-adic valuation exactly 8, in all fourteen choices of \((\epsilon,b)\), by the replay below. Consequently no nontrivial integer linear combination of these three analytic functions is constant.

For a nonzero Fourier vector let \(G=\sum_a m_a F_a\). The nonzero analytic derivative \(G'\) has only finitely many zeros on \(\mathbb Z_7\) (the restricted power series zero theorem). Split the complete average over z modulo \(7^n\) into classes modulo \(7^{\lceil n/2\rceil}\). This gives the same mean as z modulo \(7^{n-1}\). In each class the Taylor expansion of G is affine mod \(7^n\); the residual complete digit average is zero unless \(v_7(G')\ge\lfloor n/2\rfloor\) at the class center. The exceptional proportion tends to zero by continuity and zero Haar mass of the finite zero set. Multiplication of the phase by the unit \((3D)^{-1}\) does not affect this bound, and subtraction of the three fixed residues contributes only a phase. The Weyl criterion now gives joint uniform measure on the three-dimensional real torus, uniformly in the chosen dyadic stripe and exponent. Taking the minimum gives the stated law. Positive representatives below burn-in may change the first allowed depth by one whole T, but are negligible: at most \(\max(32,A)\) of the \(D7^n\) target pairs can even have such a depth, and this proportion tends to zero uniformly in A. Also \(J/T\le1+\max(32,A)/T\), so convergence of the mean follows.

Finally \(\det(XI-K)=X^4-27X^3-37X^2+31X-8\); on \(|X|=3\) the cubic term alone dominates the other four, and the remaining root is the real root in (28,29). The polynomial is irreducible modulo 11 (no monic divisor of degree 1 or 2, replay below), so the scalar rational generating function with nonzero initial value has a nonzero coefficient at the dominant root: cancelling that conjugate root would cancel the full characteristic factor. The coefficient is positive since these are positive counts. It follows that \(\log h_j=j\log\lambda+O(1)\).

## Exact replay

```js
const K=[[5n,-5n,27n,-22n],[1n,-1n,6n,-6n],[5n,-4n,29n,-20n],[1n,-1n,7n,-6n]], x=[5n,1n,7n,1n];
const mod=(a,m)=>(a%m+m)%m;
const I=K.map((r,i)=>r.map((_,j)=>BigInt(i===j)));
const mul=(A,B,m)=>A.map(r=>r.map((_,j)=>mod(r.reduce((s,a,i)=>s+a*B[i][j],0n),m)));
function hit(j,m){let a=I,b=K;for(;j;j>>=1n,b=mul(b,b,m))if(j&1n)a=mul(a,b,m);return mod(a[0].reduce((s,z,i)=>s+z*x[i],0n),m);}
function lift(a,y,n) {
 let j=BigInt(a),q=1n,d=6n;
 for(let i=0;i<n;i++){let b=0n;for(;b<7n;++b)if(hit(j+d*b,q*7n)===mod(y,q*7n))break;
 if(b===7n)throw Error("no digit"); j+=d*b; d*=7n;q*=7n;}
 return mod(j,q);
}
const det=A=>A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])-A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])+A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]);
const val=(d,n)=>{const q=7n**BigInt(n);d=mod(d,q);if(!d)return n;let i=0;for(;d%7n===0n;d/=7n)i++;return i};
let vals=[];
for(let parity=0;parity<2;++parity){let row=[];for(let b=0;b<7;b++){
 const A=[1,2,3].map(i=>[0,1,2].map(a=>lift(parity+2*a,BigInt(b+7*i),10)-lift(parity+2*a,BigInt(b),10)));
 row.push(val(det(A),10));
}vals.push(row);}
const dy=Array.from({length:16},(_,j)=>[Number(hit(BigInt(32+j),32n)),Number(mod(hit(BigInt(48+j),64n)-hit(BigInt(32+j),64n),64n))]);
const eq=(U,V)=>U.every((r,i)=>r.every((z,j)=>z===V[i][j]));
const pw=(j,m)=>{let a=I,b=K;for(;j;j>>=1n,b=mul(b,b,m))if(j&1n)a=mul(a,b,m);return a;};
if (!eq(pw(42n,7n),I) || !eq(pw(48n,8n),pw(32n,8n))) throw Error("matrices");
for(let a=0;a<6;a++){
 const h=Array.from({length:7},(_,t)=>hit(BigInt(a+6*t),7n).toString());
 if(new Set(h).size!==7)throw Error("base seven");
 for(let t=0;t<7;t++){const j=BigInt(a+6*t);if(mod(hit(j+42n,49n)-hit(j,49n),49n)===0n)throw Error("slope seven");}
}
if(new Set(dy.map(r=>r[0])).size!==16||dy.some(([h,d])=>h%2!==1||d!==32))throw Error("base two");
function st(j,m){return pw(j,m).map(r=>mod(r.reduce((t,z,i)=>t+z*x[i],0n),m).toString()).join();}
for(let j=32n;j<48n;j++)if(st(j,32n)!==st(j+16n,32n))throw Error("dyadic state");
if(vals.flat().some(v=>v!==8))throw Error("finite differences");
const f=[-8,31,-37,-27,1], md=a=>(a%11+11)%11;
for(let r=0;r<11;r++)if(!md(f.reduceRight((s,x)=>s*r+x,0)))throw Error("linear factor");
for(let a=0;a<11;a++)for(let b=0;b<11;b++){let d=f.map(md);
 for(let i=4;i>=2;i--){const t=d[i]; d[i-1]=md(d[i-1]-t*a);d[i-2]=md(d[i-2]-t*b);}
 if(!d[0]&&!d[1])throw Error("quadratic factor");}
console.log(JSON.stringify({vals,dy}));
```

Archive transfers: [the Hamilton deletion–contraction archive](https://github.com/eliottcassidy2000/math/blob/c136da72a8fac6804d728b320a748271d6c02eaf/07-reflections/coloring-tutte-atlas-s682.md) motivates treating the three live time phases as three branches before combining counts, rather than multiplying marginal delays; [the shared-order Pell CRT replay](https://github.com/eliottcassidy2000/math/blob/fe3dfecd3f58e12cfb340e40a8786c16f7454712/04-computation/verify_pollock_pell_shared_order_four_thirds_20261210.js) motivates normalizing by the least joint period instead of the product of individual periods (a factor-two difference here); [the Ihara–Bass split archive](https://github.com/eliottcassidy2000/math/blob/f9d3b386daaa9aaa047ff06ab2f6e60a4521417b/05-knowledge/hypotheses/HYP-3728-bass-is-cut-cycle-ihara-ramanujan-meets-heegner.md) motivates separating the complex dominant growth mode from the small-prime unit-spectrum calculation. None of these analogies substitutes for the finite-difference determinant above.
