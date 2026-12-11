# Binary affine hyperplane reads: exact top Smith layers and a quadratic carry obstruction

**Status:** proved top-two layer formula, explicit hostile family and exact replay. This concerns full coset reads of selected binary hyperplane directions. It is not a claim about arbitrary mixed-dimensional reads, odd-prime tetrahedra, or a solution to an open Erdős problem.

Start from the [all-fibre denominator bound](https://github.com/eliottcassidy2000/math/commit/ff8821b1402435ccce2acf9458f3ecd4a44a94de), and distinguish rational support from the ability to lift modular coordinates. For the full affine incidence Smith problem see [Chandler–Sin–Xiang](https://bpb-us-w2.wpmucdn.com/sites.udel.edu/dist/a/6387/files/2017/08/CSX_INV-2axmbwk.pdf). Here the subset of **normals** is arbitrary, and both cosets for each retained normal are read.

## 1. The exact lift condition

On \(V=\mathbb F_2^r\) (\(r\ge3\)), let \(S\subset V^*\setminus\{0\}\) be a nonempty set of normals. Write \(\Omega=S\cup\{0\}\) and \(T=V^*\setminus\Omega\). The read lattice \(L\subset\mathbb Z^V\) is spanned by \(1\) and the parity functions \(P_a(x)=a\cdot x\bmod2\) as \(0/1\) integers for \(a\in S\). Its rational span consists of functions Fourier-supported on \(\Omega\). Put \(G=(L_{\mathbb Q}\cap\mathbb Z^V)/L\); this is exactly the torsion of the incidence cokernel (equivalently of its transpose). With \(\widehat f(a)=2^{-r}\sum_x f(x)(-1)^{a\cdot x}\), the coefficient of \(P_a\) is \(-2\widehat f(a)\); the constant coefficient is \(f(0)\). Hence the exponent divides \(2^{r-1}\).

For \(1\le e\le r-1\), an element of \(G[2^e]\) is represented by an integer vector \(w_a=2^{e+1}\widehat f(a)\) supported on \(\Omega\), with
\[
\sum_{a\supset I}w_a\equiv0\pmod{2^{e+1-|I|}}\qquad (|I|\le e).
\tag{1}
\]
Here \(a\supset I\) means every bit in \(I\) is set in \(a\), not strict containment. The empty-set moment is included. To prove the claim, the nonzero Fourier entries are integral at this scale by the parity basis; the zero entry follows by evaluating \(f\) at zero. Expanding \((-1)^{a\cdot x}=\prod_{i:a_i=1}(1-2x_i)\) gives (1) since integer functions on the Boolean cube have integer multilinear coefficients by Möbius inversion. Conversely (1) makes the inverse Walsh transform divided by \(2^{e+1}\) integral and hence gives a class in \(G[2^e]\).

Reduction \(w\bmod2\) defines an injection
\[
G[2^e]/G[2^{e-1}]\hookrightarrow \{h\in \operatorname{RM}(r-1-e,r):h|_T=0\}.
\tag{2}
\]
In fact adding an element of \(L\) changes \(w\) by an even vector, and even \(w\) is precisely the kernel of the reduction. The parity moments of (1) annihilate all monomials of degree \(\le e\). This orthogonal complement is the Reed–Muller space in (2): the product of a monomial from each degree range misses at least one variable and so sums to zero, and the dimensions are complementary by symmetry of binomial coefficients. Thus (2) counts **liftable** residue classes, not merely their available binary words.

## 2. Two exact layers for every puncture pattern

At \(e=r-1\) the right side consists of constants vanishing on \(T\). At \(e=r-2\) it consists of affine functions vanishing on \(T\). All these words lift. Indeed the support of a nonzero word is all of \(V^*\) or an affine hyperplane. Use its indicator as \(w\); on every character its Walsh sum is \(0\) or \(\pm2^{\dim(\operatorname{supp}w)}\), enough for (1). Thus:

* There is one factor \(2^{r-1}\) for the complete bank and none for any proper bank.
* For a nonempty missing set \(T\) of affine dimension \(b\), the number of factors \(2^{r-2}\) is **exactly \(r-b\)**. This includes a single missing normal (\(r\) large factors) and missing normals spanning \(V^*\) affinely (no such factors). With \(T=\varnothing\), there are \(r+1\) factors \(\ge2^{r-2}\), one of which is \(2^{r-1}\).

This is already a distinction between equal free ranks: which normals are missing matters, not just how many. It is not enough in lower layers to replace affine dimension by binary polynomial degree.

## 3. A lift killed by a mod-four carry

Take \(r=6\). For \(a\in\mathbb F_2^6\) let \(Q(a)=a_1a_2+a_3a_4+a_5a_6\) as an **integer** and \(q=Q\bmod2\). Read exactly the 35 nonzero normals on the zero set \(\Omega=\{q=0\}\). The missing set is the 28-point set \(\{q=1\}\).

The only nonzero quadratic word vanishing on the missing set is \(1+q\). To see this, put a designated pair of bits at \(11\) and let each of the other two pairs range over \(00,01,10\). These nine points all lie on \(q=1\). The mixed finite differences between the two varying pairs force all of their cross coefficients to vanish; varying the designated pair gives every cross coefficient. The same traces then force all linear terms to vanish, and the three points with only one \(11\) force the constant and all three matched coefficients to agree. This also excludes all nonzero affine words. So the binary bound (2) allows one factor of 8, and the affine test rules out factors 16 and 32.

But a lift at \(e=3\) would require \(\sum_a w_a Q(a)\equiv0\bmod4\), by the three degree-two moments in (1). The only candidate nonzero residue has \(w_a\) odd on \(\Omega\) and zero off it. On \(\Omega\), \(Q=0\) or \(2\), and exactly \(\binom32\cdot3=9\) points have \(Q=2\). Thus that moment is **2 modulo 4** for every candidate lift, contradiction. The always-readable zero frequency cannot supply the missing carry, because \(Q(0)=0\).

The exponent is exactly **4**, not just at most 4. For a witness at \(e=2\), take \(w=0\) unless \(a_1=1\) and \(a_2=a_3a_4+a_5a_6\bmod2\); on this graph put \(w=(-1)^{a_3a_4}\). This is supported on \(q=0\). For a character \(x\), summation over the two free pairs contains one quadratic pair and one linear pair: when \(x_2=0\) the first pair is quadratic; when \(x_2=1\) it is the second. Each pair Walsh sum is respectively \(\pm2\) and either \(0\) or \(4\), hence the product is divisible by 8. The inverse transform divided by 8 is integral and a nonzero-frequency \(w_a\) is odd, so the torsion class has order 4.

Appending \(s\) free dual coordinates gives examples in rank \(6+s\), with \(\Omega'=\Omega\times\mathbb F_2^s\). The same quadratic word, independent of the free coordinates, still makes the right side of (2) nonzero at \(e=s+3\). Yet the exponent is exactly \(2^{s+2}\): every physical slice on the extra coordinates is integral and Fourier-supported on \(\Omega\), so has all Fourier entries with denominator at most 8, including at zero; the extra Walsh transform introduces at most another \(2^s\). Tensor the displayed order-four witness with a delta function on the extra physical coordinates for equality. Thus this defect is not a peculiarity of the six-dimensional ambient size. It does not assert all higher Reed–Muller bounds are unattainable; affine-flat-supported words of any codimension still lift by the same Walsh indicator argument.

## 4. Exact replay

The local Smith diagonalization below uses only integer residues modulo \(2^r\); no pivot can have valuation \(\ge r\) by the Fourier denominator proof. The constant column has a unit pivot at \(x=0\) and is removed before the replay. The arrays start with the number of unit factors, followed by the multiplicities at \(2,4,8,\ldots\). The complementary quadric is a useful hostile control: it has one factor 8, unlike the zero-side bank.

```js
const smith=function pk(r,S) {
const n=1<<r, mod=n;
function parity(x){let b=0;while(x){x&=x-1;b^=1}return b}
const A=Array.from({length:n-1},(_,i)=>S.map(a=>parity((i+1)&a)));
const val=x=>x?31-Math.clz32(x&(-x)):r;
const out=Array(r).fill(0);
for(let k=0;k<S.length;k++) {
 let best=r,I,J;
 for(let i=k;i<A.length;i++)for(let j=k;j<S.length;j++){const e=val(A[i][j]);if(e<best){best=e;I=i;J=j;}}
 if(best===r)throw Error('missed pivot');
 [A[k],A[I]]=[A[I],A[k]];
 for(const row of A)[row[k],row[J]]=[row[J],row[k]];
 const b=1<<best, p=A[k][k]/b;let inv=1;while((p*inv)%mod!==1)inv+=2;
 for(let i=k+1;i<A.length;i++){const t=(A[i][k]/b)*inv%mod;for(let j=k;j<S.length;j++)A[i][j]=(A[i][j]-t*A[k][j])&(mod-1);}
 out[best]++;
}
return out;
};
const V=[...Array(64).keys()], q=a=>((a&3)===3)^((a&12)===12)^((a&48)===48);
for(const [S,want] of [[V.filter(a=>a&&!q(a)),[6,14,15,0,0,0]],[V.filter(q),[6,15,6,1,0,0]],[V.slice(1),[6,15,20,15,6,1]]]){
 const got=smith(6,S); if(String(got)!==String(want))throw Error(String(got)); console.log(got);
}
for(let mask=1;mask<128;mask++){
 const S=[1,2,3,4,5,6,7].filter(a=>mask>>(a-1)&1),T=[1,2,3,4,5,6,7].filter(a=>!S.includes(a));
 const p=x=>{let b=0;while(x){x&=x-1;b^=1;}return b;};
 let words=0;for(let a=0;a<8;a++)for(let b=0;b<2;b++)if(T.every(t=>p(t&a)===b))words++;
 const v=smith(3,S);if(v[2]!==Number(!T.length)||v[1]+v[2]!==Math.log2(words))throw Error('top-layer mismatch '+mask);
}
```
