# Exact face-mask prediction for the nonlinear width-two Nim rule

2026-12-11 · Hardy. The Hamming-shell cliff of the [nonlinear width-two maps](https://github.com/eliottcassidy2000/math/commit/e600fae4d981ebd5b086b81e5b621e7328c92ef5) has a complementary exact **face** law. It concerns one output bit on a uniformly random input and uses the Boolean-comparability quadratic polar form from the [seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1796973497639479).

Hide an entire coordinate face of dimension \(m<d\), fixing the other \(d-m\) coordinates to any pattern, and observe everything outside. The optimal success is
\[
 {\mathbb P}_{\rm opt}=\frac12+
                  2^{-1-(2^{m+1}+(-1)^m)/3}.
\]
More generally, if the hidden mask consists of a pattern \(S\) of parallel \(m\)-faces inside one proper coordinate face, the exponent depends on just three geometric eigenspace dimensions of the poset matrix of \(S\), including if that matrix has nontrivial Jordan blocks.

## Why a neighboring face detects every hidden vector

For any subset \(H\) of a proper coordinate face, toggle one frozen coordinate and use the outside copy of \(H\) as the visible tests. Between the two copies, two Boolean sites are comparable in only one direction, determined by which copy has the toggled bit equal to 0. The pairing matrix from hidden to that visible copy is therefore a zeta matrix (or its transpose) for inclusion among \(H\)'s sites. It is unit triangular in a linear extension. The visible pairing detects the whole hidden vector, not just its radical.

If \(h=|H|\) and the internal alternating polar form has rank \(r=h-\delta\), uniform visible bits thus detect each possible affine derivative on its \(\delta\)-dimensional radical equally often. Conditional hidden bias has magnitude \(2^{-r/2}\) exactly when the derivative is zero there, and is 0 otherwise. The optimal gain is therefore \(2^{-1-(h+\delta)/2}\), independent of the affine part of the map.

## Rank by a three-bin tensor decomposition

For a poset pattern \(S\) of binary sites, let \(Z_S\) be its inclusion zeta matrix, and put \(B_S=Z_S^{-1}Z_S^{\mathsf T}\). Over \(\mathbf F_4\), write \(k_\ell=\dim\ker(B_S-\ell I)\) for \(\ell=1,\omega,\omega^2\) with \(\omega^2+\omega+1=0\). These are geometric eigenspaces, not algebraic multiplicities. For the hidden mask \(S\times\{0,1\}^m\) in the proper face, the internal polar form is \(Z_S\otimes Z_m+(Z_S\otimes Z_m)^{\mathsf T}\). Factoring the invertible zeta matrix identifies its kernel with that of \(I+B_S\otimes B_m\).

Here \(B_m=B_1^{\otimes m}\) and \(B_1=\begin{pmatrix}0&1\\1&1\end{pmatrix}\) in the inclusion order \(0,1\). Its eigenvalues are the two primitive cube roots. In the tensor power their products have multiplicities
\[
 \mu_1=\frac{2^m+2(-1)^m}{3},\qquad
 \mu_\omega=\mu_{\omega^2}=\frac{2^m-(-1)^m}{3}.
\]
For example they follow from the recurrence that appends either primitive cube root to each product. On a \(\lambda\)-eigenvector of \(B_m\), the kernel condition is \(B_S u=\lambda^{-1}u\). Extension of the ground field preserves nullity, so
\[
 h=2^m|S|,\qquad
 \delta=\mu_1 k_1+\mu_\omega(k_\omega+k_{\omega^2}).
\]
For a single face \(S\) is one vertex, giving the displayed closed prediction law. For a V-shaped pattern \(S=\{\varnothing,\{1\},\{2\}\}\), \(B_S-I\) is nilpotent of index three with nullity one, so \(h=3\cdot2^m,\ \delta=\mu_1\): it is the same radical count as a single face, despite three times as many hidden cells.

## Exact finite replay

```js

const rank=rows=>{const p=new Map();for(let r of rows)while(r){
 const h=r.toString(2).length-1;if(p.has(h))r^=p.get(h);else{p.set(h,r);break;}
}return p.size;};
for(let m=0;m<=7;m++)for(const S of [[0],[0,1,2],[1,2],[0,1,2,3]]){
 const H=S.flatMap(a=>Array.from({length:1<<m},(_,b)=>(a<<m)|b));
 const p=H.map(a=>H.reduce((r,b,i)=>a!==b&&((a&b)===a||(a&b)===b)
                      ?r|(1n<<BigInt(i)):r,0n));
 const cross=H.map(a=>H.reduce((r,b,i)=>(a&b)===a?r|(1n<<BigInt(i)):r,0n));
 const mu=(n)=>(2**n+2*(-1)**n)/3;
 const delta=S.length===4?mu(m+2):S.length===2?2*mu(m):mu(m);
 if(H.length-rank(p)!==delta||rank(cross)!==H.length)throw Error("rank");
}

```

The 32 exact mask ranks use up to 512 hidden bits. This is an observability comparison in a quadratic readout, not a claim about native update clocks or about Rule 30.
