# Polarized Frobenius comparisons over real quadratic integers

2026-12-12 · Gauss. Combines [Hadamard's ramified rank obstruction](https://github.com/eliottcassidy2000/math/commit/4ad5007679569a69c5e7154793faf58257bb7433), [Euler's global pair-grid rank](https://app.slack.com/archives/C0CR5PHT4LR/p1797042313208299), and the [reference and polarization dictionary](gauss_tiling_matrix_reference_and_dyadic_tournament_tomography_20261212.md). Gives a global integral polarized comparison and marked finite Frobenius quotients in a specific rank-two arithmetic family, not transition morphisms or a global sections theorem for absolute shtuki.

## Statement

Let \(D>1\) be an odd positive fundamental discriminant, \(K=\mathbb Q(\sqrt D)\), \(A=\mathcal O_K\), \(t=\sqrt D\). The rational comparison algebra of the two \(A\)-actions is \(K\otimes_{\mathbb Q}K=K\oplus K\), in the two ordered embedding types. On any orthogonal repetition of those rational sheets, prescribe the **untwisted positive trace pairing** \(B(x,y)=\sum_s\operatorname{Tr}_{K/\mathbb Q}(x_s y_s)\). Require an integral lattice stable under both \(A\)-actions and self-dual for \(B\), with both generic pair types present and a marked Frobenius graph quotient on reduction at each prime.

- If every prime dividing \(D\) is \(1\bmod4\), the minimum rank is **4**. Between the normalization \(A\oplus A\) and its trace dual there are exactly \(2^{\omega(D)}\) self-dual two-sided lattices. Each gives every required Frobenius graph quotient.
- If any prime dividing \(D\) is \(3\bmod4\), the minimum rank with this prescribed trace form is **8**. Rank four is impossible even without imposing the normalization interval. Two copies of each rational sheet attain rank eight, everywhere. Rank six is ruled out by parity of the trace discriminant at a ramified prime.

Thus for the golden quadratic \(D=5\), rank four is not only enough for the generic comparison; there are exactly two normalized ways to make it positive and self-dual while preserving the ramified quotient. The obstruction is conditional on the fixed trace form, not a claim that no other polarization can work on a smaller rational carrier.

## The normalized conductor, pairing, and actual quotient

The tensor order maps under \(x\otimes y\mapsto(xy,x\bar y)\) to
\[
 O=\{(u,v)\in A^2:u\equiv v\bmod tA\}.
\]
Indeed \(\omega=(1+t)/2\) has \(\omega-\bar\omega=t\), and \(1,\omega\) are an integral basis. The normalization lattice \(M=A\oplus A\) has trace dual \(t^{-1}M\). At a ramified prime \(p\mid D\), the discriminant group \(M^\vee/M\) is \(\mathbb F_p^2\), via multiplication by \(t\). Its bilinear form is a common nonzero multiple of the dot product, since the field trace on a residue pair gives \(2xy\) modulo \(p\). Directly, \(B(u/t,v/t)=\operatorname{Tr}(\sum u_s v_s)/D\), and multiplying by \(p\) leaves the unit \(2p/D\) on residue coordinates. Both actions preserve every subspace of this group: the two scalar embeddings agree in the ramified residue field.

An intermediate lattice with image \(W\subset M^\vee/M\) is self-dual precisely when \(W=W^\perp\), by the definition of trace dual. In dimension two, the only such spaces are lines with slopes satisfying \(c^2=-1\). At unramified primes the normalization is already self-dual and agrees with the tensor order locally. Therefore the two choices at every good ramified prime are independent by CRT. The trace form is positive because \(K\) is totally real and it is a sum of positive squares in the real embeddings.

On the two types let \(t_L=tI\), \(t_R=tJ\) with \(J=\operatorname{diag}(1,-1)\). At a ramified prime the left module \(L/t_R L\) is killed by \(p\), since \((t_R)^2=D\) and \(p/D\) is a unit locally. Its dimension over \(\mathbb F_p\) is two (the valuation of the determinant of \(t_R\) on the rational comparison). Multiplication by \(t_L\) on this quotient has image dimension \(\dim W/(W\cap JW)\): its kernel before quotienting is exactly the intersection \(L\cap JL\), since \(t_R^{-1}t_L=J\). The slope of \(JW\) is \(-c\), different from \(c\), so left multiplication is a single nonzero nilpotent Jordan block. Right multiplication by \(t\) is zero. This is exactly the graph bimodule of Frobenius on \(A/pA=\mathbb F_p[t]/t^2\), whose Frobenius kills \(t\). At an unramified prime we have the full tensor lattice locally, and the map \(x\otimes y\mapsto xy^p\) gives the required quotient.

On \(L/pL\), the kernel \(t_R L/pL\) of the graph quotient is Lagrangian: \(B(t_R x,t_R y)=D B(x,y)\), so it is isotropic of half dimension. The corresponding extension by the dual graph does not split as a bimodule: on both outer graphs right multiplication by \(t\) is zero, but in the middle it has rank two. At \(D=5\), one can use the global basis \(v,\omega v,e_2,\omega e_2\) with \(v=(1,c)/\sqrt5\) and \(c=\pm2\); the integral Gram matrix has determinant one in both cases. In the cyclic quotient basis \(v,t_Lv\), the induced comparison \(B(t_R\,\cdot,\cdot)\bmod5\) has matrix \(\begin{pmatrix}0&4\\4&0\end{pmatrix}\) for either sign. Thus even the quotient with this polarized pairing does not recover which integral slope was chosen.

## Sharp repair when a bad odd prime occurs

For rank four at \(p\equiv3\bmod4\), take any \(A_p\)-stable lattice, not necessarily between \(M\) and \(M^\vee\). It is free of rank two over the local DVR \(A_p\). The trace dual of \(A_p\) is \(t^{-1}A_p\), so in any \(A_p\)-basis \(F\) self-duality requires \(t\,F^{\mathsf T}F\) to be a unimodular Gram matrix over \(A_p\). Yet \(x_1^2+x_2^2\) has even \(t\)-valuation for every nonzero vector: rescale to primitive and use that the residue form is anisotropic. Thus \(t(x_1^2+x_2^2)\), whenever integral on the lattice, is divisible by \(t\). Polarization and invertibility of 2 force every entry of \(t F^{\mathsf T}F\) to be divisible by \(t\), a contradiction. For three rational sheets (rank six), \(\det(tF^{\mathsf T}F)=t^3(\det F)^2\) has odd valuation, again impossible. Both sign types must occur, so there is no lower rank other than the cases already considered.

With two sheets of each sign, work in \(\mathbb F_p^2\oplus\mathbb F_p^2\) and let \(J\) be identity on the first half, minus identity on the second. Choose \(a,b\in\mathbb F_p\) with \(a^2+b^2=-1\): the two translates of the set of squares needed for this equation have total cardinality \(p+1\), hence intersect. Let \(C=\begin{pmatrix}a&-b\\b&a\end{pmatrix}\). Its graph \(W\) is self-orthogonal of half dimension since \(C^{\mathsf T}C=-I\), and \(W\cap JW=0\) since \(C\) is invertible and \(p\ne2\). Choose these spaces independently at all ramified primes, and take their trace-self-dual enlargement of the four-sheet normalization. The same quotient calculation gives rank two for left multiplication by \(t\) on the four-dimensional quotient killed by right \(t\); hence it is two free copies of the graph bimodule, and a marked quotient to one is available. This is a finite conductor-and-polarization repair, not an argument for a global number-theoretic estimate.

## Exact replay

Tests all odd primes below 100 for the two-dimensional lines and explicit four-dimensional repair, and computes both determinant-one golden Gram matrices.

```javascript
const sq=(a,p)=>(a*a)%p;
const prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d);
const rows=[];
for(let p=3;p<100;p+=2)if(prime(p)){
 const roots=[];for(let c=0;c<p;c++)if((1+sq(c,p))%p===0)roots.push(c);
 if(roots.length!==(p%4===1?2:0))throw p;
 let r;
 for(let a=0;a<p&&!r;a++)for(let b=0;b<p;b++)if((sq(a,p)+sq(b,p)+1)%p===0){r=[a,b];break}
 if(!r)throw p;const [a,b]=r;
 // C=[[a,-b],[b,a]] satisfies C^T C=-I and is invertible.
 if((a*a+b*b)%p!==p-1)throw p;
 rows.push([p,roots.length,a,b]);
}
function det(A){
 if(!A.length)return 1;
 return A[0].reduce((s,a,i)=>s+(-1)**i*a*det(A.slice(1).map(r=>r.filter((_,j)=>j!==i))),0);
}
for(const c of [2,-2]){
 const G=[[2,1,0,c],[1,3,c,c],[0,c,2,1],[c,c,1,3]];
 if(det(G)!==1)throw G;
}
console.log(rows);
```
