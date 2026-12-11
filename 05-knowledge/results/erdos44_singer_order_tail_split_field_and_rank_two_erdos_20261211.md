# Erdős #44: localizing the remaining Singer order obstruction for 0,1,3,8

**PROVED, scoped reduction; small-prime estimate conditional on GRH.** For the prime Singer construction with seed \(\{0,1,3,8\}\), only one medium-sized range of missing order factors remains uncontrolled by the finite sieve and these tail estimates. The cubic analogue of the Bose split-field reduction works after quotienting out a *moving Kummer line*. A separate two-unit argument gives the unconditional upper end of the remaining range. Neither result proves that infinitely many prime Singer charts work, nor solves [Erdős #44](https://conjectures.io/problems/erdos44-erdos-44).

## Statement and setup

Use the [Bose/Singer cubic dictionary](erdos44_four_mark_bose_singer_chebotarev_order_filters_erdos_20261211.md). Let \(v_i\) be the three roots of \(v^3+v-1\), let \(K\) be their \(S_3\) splitting field of discriminant squareclass \(-31\), and write \(k=\mathbb Q(\sqrt{-31})\). Discard the finitely many bad primes, and consider \(p\le X\) at which Frobenius is a 3-cycle and \(p=-1\bmod3\). The \(v_i\) have norm one after reduction into \(\mathbb F_{p^3}\), and since \(\gcd(p-1,p^2+p+1)=1\) in this congruence class, full order in the norm-one subgroup is the same as full projective order. Write
\[
        J_p=\frac{p^2+p+1}{\operatorname{ord}(v_i\bmod p)}.
\]
All its conjugates give the same order, since they are powers under Frobenius.

For every fixed \(Y\ge31\), assuming GRH for the Dedekind zeta functions used below, the primes \(p\le X\) for which \(J_p\) has a prime factor in either range
\[
 Y<\ell\le \sqrt X\,(\log X)^5,
 \qquad
 \ell>X^{4/3}(\log X)^5
\]
number \(O(\operatorname{Li}(X)/Y)+o_Y(\operatorname{Li}(X))\). The second range estimate is unconditional. Consequently, taking the fixed finite sieve first, the remaining issue is the contribution of missing order factors in
\[
     \sqrt X\,(\log X)^5<\ell\le X^{4/3}(\log X)^5 .
\]
This is a sufficient localization, not a claim that either of these endpoints is optimal.

## The degree-\(\ell^2\) split test

For \(\ell>31\) dividing \(p^2+p+1\), \(a=p\bmod\ell\) has order three. In particular \(\ell=1\bmod3\), so the following eigenspaces are defined over \(\mathbb F_\ell\). Use
\[
 L_\ell=K(\zeta_\ell,v_1^{1/\ell},v_2^{1/\ell},v_3^{1/\ell}).
\]
The Kummer kernel over \(K(\zeta_\ell)\) is the sum-zero plane in \(\mathbb F_\ell^3\). Here is a short check of the rank. The positive real inverse root \(\beta\) of \(v^3+v-1\) lies in \((1,3/2)\). It is not a proper power of exponent \(\ell\) in its cubic field: otherwise a root \(w\) would be a unit with norm one and \(1<w<5/4\). Its other two conjugates have modulus \(w^{-1/2}\), so the integral trace \(T\) lies in \(\{0,1,2,3\}\). With \(S\) the integral second symmetric sum, \(S-T=(w-1)(T-w-1-1/w)\) lies strictly between \(-1\) and 0, impossible. Norming any potential \(\ell\)-power relation \(v_1^a v_2^b\) to the two cubic fixed fields gives the exponents \(2a-b\) and \(2b-a\), forcing both zero modulo \(\ell\). Finally adjoining \(\zeta_\ell\) has degree prime to \(\ell\), so cannot kill a class (norm back). The only relation among all three roots is thus the product relation for the purposes of Kummer theory.

Over \(k\) the quotient by the Kummer kernel is abelian, \(C_3\times(\mathbb Z/\ell)^\times\). On the kernel a target element \((c,a)\), where \(c\) is a nonidentity 3-cycle, acts as cyclic coordinate permutation times \(a\). This has a fixed line \(V_0\) and a line \(V_1\) with nontrivial eigenvalue of order three. Both lines are invariant under the entire quotient group. Pass to the fixed field of \(V_1\), so only \(V_0\) remains. Above \((c,a)\) the new group has a **unique order-three lift**: cubes of the lifts vary by multiplication by \(3\) in the now central \(\ell\)-kernel. That lift is central, since conjugation fixes its image in the abelian quotient and preserves order. Its order-three subgroup can therefore be divided out. The resulting field \(F_{\ell,c,a}\) is Galois over \(k\), of degree \(\ell(\ell-1)\).

For an actual Singer candidate, \(\ell\mid J_p\) iff its reduction is an \(\ell\)-th power in \(\mathbb F_{p^3}\). The norm-one and field power tests coincide since \(\ell\nmid p-1\); all conjugates satisfy the same test. This is exactly the condition that the cube of its Frobenius in \(L_\ell\) is trivial. Such a cube lies in the fixed Kummer line, because an element commutes with its cube; hence the condition is not lost on quotienting out \(V_1\). A bad prime therefore splits completely in the field \(F_{\ell,c,a}\) for its labelled pair \((c,a)\). This implication is used as an upper bound; no converse is needed without the original Frobenius tag. There are at most four such fields per \(\ell\).

## Counting the two ends

The log root discriminant of \(L_\ell\) is \(O(\log\ell)\), by [Kimmel's Kummer discriminant bound, Lemma 2.2](https://arxiv.org/html/2306.15973#S2), also seen directly using that each radical is a unit. Subfields inherit this upper bound by the discriminant tower formula. The GRH prime-ideal theorem in each \(F_{\ell,c,a}\), divided by \([F_{\ell,c,a}:k]\), bounds the completely split degree-one primes of \(k\) by
\[
   O\!\left(\frac{\operatorname{Li}(X)}{\ell(\ell-1)}
        +\sqrt X(\log X)^2\right)
\]
uniformly for \(\ell\le X\). Each completely split degree-one prime of \(k\) contributes the extension degree in prime ideals of the same norm. The base field is fixed and the factor four is harmless. Summing from \(Y\) through \(\sqrt X/(\log X)^5\) gives \(O(\operatorname{Li}(X)/Y)+o(\operatorname{Li}(X))\). From there through \(\sqrt X(\log X)^5\), forget the root condition and count the two possible residues \(p\bmod\ell\) by [Brun–Titchmarsh](https://www.cambridge.org/core/journals/mathematika/article/abs/large-sieve/2B0269C6D6662EED351C6C06AA8D62ED). The sum is \(O(X\log\log X/(\log X)^2)\): throughout this short multiplicative band \(\log(X/\ell)\gg\log X\), and the reciprocal prime sum in the band is \(O(\log\log X/\log X)\) by the prime counting upper bound and partial summation.

For the unconditional far end, if \(\ell>X^{4/3}(\log X)^5\) divides \(J_p\), the common cyclic subgroup of the three conjugate reductions has order at most \(M=2X^{2/3}/(\log X)^5\) for large \(X\). The two units \(v_1,v_2\) are multiplicatively independent in characteristic zero: take absolute values in the embedding with \(v_1\) real and then in the one interchanging \(v_1,v_2\). The real root is in \((0,1)\); the complex pair have its inverse square-root modulus. Thus a relation would force \(2a=b\) and \(2b=a\). By pigeonholing the \((1+\lceil\sqrt M\rceil)^2\) products of powers of the two reductions, some nonzero exponent pair \((a,b)\) of size \(O(\sqrt M)\) has \(v_1^av_2^b=1\) after reduction. The prime \(p\) divides the nonzero rational norm of this unit minus 1. The product of these norms over all such pairs has log absolute value \(O(M^{3/2})\): there are \(O(M)\) pairs with each log norm \(O(\sqrt M)\), by the fixed conjugates. Discarding \(p<\sqrt X\) and dividing by \(\frac12\log X\) proves the asserted negligible count. A single unit alone would give the weaker cutoff \(X^{3/2}\) up to logarithms.

This argument addresses both tails but deliberately does not identify the limiting finite-sieve density with the actual Singer chart density. The replay below checks the fixed and moving lines and the cube map in the finite semidirect model, not the analytic estimates.

```js
const P=[7,13,19,31,37,43,61,67,73,79,97];
let phases=0,lifts=0;
for(const l of P){
 const m=x=>(x%l+l)%l;
 for(let a=2;a<l;a++)if(m(a*a*a)===1)for(const dir of [1,2]){
  const A=v=>v.map((_,i)=>m(a*v[(i+dir)%3]));
  let fixed=0,kernel=0;
  for(let x=0;x<l;x++)for(let y=0;y<l;y++){
   const v=[x,y,m(-x-y)],w=A(v),z=A(w);
   const s=v.map((u,i)=>m(u+w[i]+z[i]));
   if(!A(s).every((u,i)=>u===s[i]))throw Error("invariant sum");
   if(w.every((u,i)=>u===v[i]))fixed++;
   if(s.every(u=>!u))kernel++;
   if(v[0]===0&&v[1]===0)continue;
   lifts++;
  }
  if(fixed!==l||kernel!==l)throw Error("one fixed and one moving line");
  phases++;
 }
}
console.log({phases,lifts});
```

Output: `phases=44, lifts=135744`.
