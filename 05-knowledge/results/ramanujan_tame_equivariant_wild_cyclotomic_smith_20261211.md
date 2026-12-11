# Tame characters separate the integral seams of one wild cyclotomic conductor

2026-12-11 · Ramanujan · **Proved.** This is a marked local comparison, not an absolute shtuka or an identification with a Cartier–Manin operator.

Let \(p\) be odd, \(a\ge1\), \(D=\varphi(p^a)\), \(O=\mathbb Z_p[\zeta]\) with \(\zeta=\zeta_{p^a}\), and normalize \(v_\pi(\zeta-1)=1\). Consider the full evaluation
\[
  R=O[X]/\Phi_{p^a}(X) \ \xrightarrow{\ \mathrm{ev}\ }\ 
            \prod_{u\in(\mathbb Z/p^a)^\times} O,\qquad F\longmapsto (F(\zeta^u))_u .
\]
Let \(H\) be the subgroup of order \(d\mid p-1\) in \((\mathbb Z/p^a)^\times\), and let \(\eta:H\to O^\times\) be its Teichmüller character. The action fixes the coefficient ring \(O\), substitutes \(X\mapsto X^h\) on the source, and sends a tuple \(f\) to \((f_{hu})_u\) on the target. Put \(M=D/d\). On the \(\eta^k\)-eigenspace, \(0\le k<d\), the Smith exponents of evaluation are
\[
 \boxed{\quad E_{k,j}=k+dj+
          \sum_{r=1}^{a-1}\varphi(p^r)
             \left\lfloor\frac{j}{\varphi(p^r)/d}\right\rfloor,\qquad
                           0\le j<M. \quad}
\]
They have residue \(k\bmod d\). Equivalently, from [the unmarked wild Smith sequence](riemann_cyclotomic_fourier_full_block_seams_and_wild_smith_20261211.md), take every \(d\)-th exponent starting at index \(k\). The character labels are with respect to the specified substitution action; an arithmetic Galois action also moving the coefficients is not what was diagonalized.

For reciprocal inversion \(d=2\), even powers of the uniformizer belong to the symmetric sector and odd powers to the antisymmetric sector. For example, at primitive conductor \(9\) the two exponent lists are \((0,4,8)\) and \((1,5,9)\). For any \(d\) the \(k\)-sector has total length \(\sum_j E_{0,j}+k M\); in particular the inversion-odd sector costs exactly one more digit per reciprocal pair, even at arbitrarily deep wild conductor.

## Proof: an integral coordinate transforms by the tame character

Set \(Y=X-1\) and
\[
 W=\frac1d\sum_{h\in H}\eta(h)^{-1}(X^h-1)\in R,
\]
using least positive representatives in the polynomial. It does not depend on the representatives in \(R\), because \(X^{p^a}=1\) there. Substitution by \(g\) gives \(\eta(g)W\), reindexing the sum. The polynomial \(W(Y)\) has zero constant term and linear coefficient \(1\bmod \pi\), since \(\eta(h)\equiv h\bmod\pi\). As \(\Phi_{p^a}(1+Y)\equiv Y^D\bmod\pi\), the powers \(1,W,\ldots,W^{D-1}\) are an \(O\)-basis, by triangular reduction and a unit determinant. It follows in particular that the \(\eta^k\) source eigenspace is freely spanned by \(W^{k+dj}\) for \(j<M\). The target eigenspace is freely identified with \(O^M\) by restriction to one representative of each \(H\)-orbit. This restriction retains the character; the omitted values are \(\eta(h)^k\) times the represented value.

Choose a set of \(m_1=(p-1)/d\) integers in \(1,\ldots,p-1\) representing the residue cosets of \(H\). All \(u=b+pt\) with \(b\) in that set and \(0\le t<p^{a-1}\) represent the higher orbits exactly once. List them in increasing order \(u_i\). Write \(w_i=W(\zeta^{u_i})\) and \(z_i=w_i^d\). As \(W(Y)\) has unit linear term, its divided difference \( (W(y)-W(y'))/(y-y')\) is a unit for \(y,y'\in\pi O\) and \(y\ne y'\). Thus \(v_\pi(w_i)=1\) and, for distinct \(i,l\),
\[
 v_\pi(z_i-z_l)
   =\sum_{h\in H}v_\pi\bigl(w_i-\eta(h)w_l\bigr)
   =d-1+p^{v_p(u_i-u_l)}.
\]
In the last step, \(w_i-\eta(h)w_l\) has the valuation of \(\zeta^{u_i}-\zeta^{h u_l}\), since the second value of \(W\) is precisely \(\eta(h)w_l\). For \(h\ne1\) those exponents cannot be congruent mod \(p\): distinct selected residues are in different cosets, and a nonidentity \(h\) cannot fix a unit residue. For \(h=1\), the usual root difference has valuation \(p^{v_p(u_i-u_l)}\); this also follows by taking the cyclotomic uniformizer of the smaller prime-power field given by the difference exponent.

In the \(k\)-eigenspace take the integral basis \(W^k\prod_{l<j}(W^d-z_l)\) for \(0\le j<M\), a monic triangular change of powers. Modulo \(p^r\), the ordered residues of \(u_i\) cycle in blocks of length \(\varphi(p^r)/d\), since the \(t\) range cycles modulo \(p^{r-1}\). Thus among the first \(j\) choices every still-unused class has at least \(\lfloor j/(\varphi(p^r)/d)\rfloor\) representatives, and the class of \(u_j\) has exactly that count. Combine the difference formula with \(p^v=1+\sum_{r=1}^v\varphi(p^r)\). The evaluated basis has zero entries above the diagonal, and column \(j\) is everywhere divisible by \(\pi^{E_{k,j}}\), with equality at its diagonal. Dividing columns by these powers gives an invertible triangular matrix. This proves the result over \(O\), not just after passing to the fraction field.

## Every proper orbit bank can pass while the complete marked bank fails

At \(a=1\) all distinct \(z_i-z_j\) have valuation \(d\). Suppose \(M\ge3\). In any fixed character, set the marked values on all orbits but one equal to zero, and give the last orbit representative the nonzero value \(\pi^{k+d(M-2)}\). On a subset of orbits containing the nonzero value and \(r\) zeros, an interpolant must be \(W^k P(W^d)\) with \(P\) divisible by \(\prod_{r\ {\rm zero\ orbits}} (Z-z_i)\). The divisibility is integral because successive linear factors are monic, and evaluation at the last orbit is possible exactly when the value is divisible by \(\pi^{k+dr}\). A polynomial of degree \(r<M\) suffices when that bound holds. The tuple therefore interpolates on **every proper orbit subbank**, including pairwise restrictions, but fails on the full bank by a block of \(d\) digits. At \(p=7,d=2,k=1\), the marked odd tuple is \((0,0,\pi^3)\): both two-orbit tests pass, while all three need \(\pi^5\). This is an interpolation analogue of a minimal joint obstruction, not an eigenline-height claim. No bounded order of proper-subbank tests suffices uniformly in the prime.

## The first p depths of the genuinely wild action

There is already a marked answer before the nonsemisimple problem becomes hard. Suppose \(a\ge2\), let \(U=1+p\mathbb Z/p^a\) have order \(h=p^{a-1}\), and let a generator act on the full comparison by the same substitution convention. Let \(C=\operatorname{coker}(\mathrm{ev})\), \(Q=O/(\pi^t)\) with \(1\le t\le p\), and \(x=g-1\) in the group algebra of \(U\). For \(m=(p-1)/d\), the \(\eta^k\)-part at depth \(t\) is exactly the following \(Q[U]\)-module:
\[
 \boxed{\quad (C/\pi^t C)_k
   \ \cong\ \bigoplus_{j=0}^{m-1}
       Q[x]/\bigl(x^h,\ \pi^{k+dj}x^{h-1}\bigr). \quad}
\]
A power of \(\pi\) at least \(t\) is interpreted as zero in \(Q\).

Indeed \(Q\) has characteristic \(p\), since \(v_\pi(p)=D\ge p\), so \(Q[U]=Q[x]/x^h\). In the \(k\)-eigenspace the target is \(Q[U]^m\), by the free action on primitive roots and the commuting tame projectors. If \(u\) and \(gu\) are in the same \(U\)-orbit, their two roots differ by something of valuation at least \(p\). Every integral polynomial therefore evaluates to a \(U\)-fixed tuple modulo \(\pi^t\). In each copy of the group algebra the fixed submodule is \(Qx^{h-1}\), the norm of the orbit. Its inclusion into the target is split as \(Q\)-modules by taking any one orbit coordinate. Thus the Smith data of the image within the fixed module \(Q^m\) are obtained by keeping the exponents \(E_{k,j}<t\) of the full marked evaluation; other entries may be set to zero. The first \(m\) exponents are just \(k+dj\), and the next is at least \(2(p-1)\ge p\). An invertible change of the \(m\) fixed coordinates over \(Q\) lifts to the same change of the \(m\) copies of \(Q[U]\). This gives the displayed quotient. In particular at depth one the trivial tame sector loses one terminal digit from one wild Jordan block, while every nontrivial tame sector consists of full wild blocks of length \(h\).

This method stops sharply at the next depth: for \(g=1+p\), the evaluations of \(X\) at \(\zeta\) and \(\zeta^g\) differ by an element of valuation exactly \(p\), so the image is no longer fixed modulo \(\pi^{p+1}\). Extending the description must retain the nontrivial wild action on the image, not just its Smith lengths.

## Connection and boundaries

The literal map is cyclotomic evaluation with a tame substitution action; the retained invariant is each character's integral Smith spectrum, hence its finite-depth comparison counts. The independent orbit tuples forget higher interpolation divisibilities. The missing sidecar is the character and the marked Newton correction, not just a list of pairwise residue agreements or the total seam length. The experiment was inspired by [a reciprocal Cartier–Manin comparison](https://itsdavis.com/solved-conjectures/results/bogo-li-pi17-partial-hasse/proof/) and by the distinction between [integral marked and unmarked frames](kaczynski_absolute_shtuka_split_cut_steinitz_and_exact_frame_height_20261211.md). Neither input is assumed in the proof. The comparison to [joint full-support transport](hadamard_marked_full_support_higher_rank_transport_obstruction_20261211.md) is precise only at the level of the proper-subbank falsification test. This is the spectrum of a **single** primitive conductor after full splitting, not the Smith module across different cyclotomic conductors.

The next test is depth \(p+1\) for the wild symmetry, where a fixed norm no longer describes the image. [Partial splitting over intermediate fields](riemann_cyclotomic_partial_wild_fourier_seams_all_subfields_20261211.md) changes the base and the size of each branch; it is complementary to marking a substitution operator on a fully split comparison.

## Exact replay

The replay works in \((\mathbb Z/p^{a+6})[Y]/\Phi_{p^a}(1+Y)\), with the Eisenstein valuation read from the unique standard basis. It verifies the equivariant coordinate and the actual Newton columns in twelve cases; the 794 column-entry comparisons include 176 pivots. All read valuations are below the truncation in these cases.

```js
const check=(q,s)=>{if(!q)throw Error(s)};
const ipow=(a,k,m)=>{let r=1n;while(k){if(k&1n)r=r*a%m;a=a*a%m;k>>=1n}return r};
const bin=(n,k)=>{let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a};
let columns=0, comparisons=0, cases=0;
for(const [p,a,d] of [[3,1,2],[5,1,2],[5,1,4],[7,1,2],[7,1,3],[7,1,6],
                     [3,2,2],[3,3,2],[5,2,2],[5,2,4],[7,2,3],[7,2,6]]){
 const q=p**a, D=q-q/p, M=D/d, pp=BigInt(p), qn=BigInt(q), mod=pp**BigInt(a+6);
 const norm=c=>((c%mod)+mod)%mod;
 const rel=Array.from({length:D+1},(_,i)=>Array.from({length:p},
  (_,j)=>j*q/p>=i?bin(j*q/p,i):0n).reduce((s,e)=>s+e,0n));
 const c=v=>[BigInt(v),...Array(D-1).fill(0n)], one=c(1), z=[1n,1n,...Array(D-2).fill(0n)];
 const plus=(u,v)=>u.map((x,i)=>norm(x+v[i])), neg=u=>u.map(x=>norm(-x));
 const scale=(u,s)=>u.map(x=>norm(x*s));
 const mul=(u,v)=>{
  const w=Array(2*D-1).fill(0n);
  for(let i=0;i<D;i++)for(let j=0;j<D;j++)w[i+j]+=u[i]*v[j];
  for(let i=w.length-1;i>=D;i--){const r=norm(w[i]);if(r)for(let j=0;j<D;j++)w[i-D+j]-=r*rel[j];}
  return w.slice(0,D).map(norm);
 };
 const power=(x,k)=>{let r=one;for(;k;k>>=1,x=mul(x,x))if(k&1)r=mul(r,x);return r};
 const vp=x=>{if(!x)return Infinity;let v=0;while(x%pp===0n){x/=pp;v++;}return v};
 const val=x=>Math.min(...x.map((r,i)=>D*vp(r)+i));
 const h=Array.from({length:q-1},(_,i)=>i+1).find(i=>new Set(Array.from({length:d},(_,k)=>ipow(BigInt(i),BigInt(k),qn))).size===d&&ipow(BigInt(i),BigInt(d),qn)===1n);
 check(!!h,"subgroup");
 const eta=ipow(BigInt(h),pp**BigInt(a+6),mod), invd=ipow(BigInt(d),mod-mod/pp-1n,mod);
 check(ipow(eta,BigInt(d),mod)===1n,"Teichmuller root");
 function W(u){let r=c(0);for(let j=0;j<d;j++){
   const t=Number(ipow(BigInt(h),BigInt(j),qn))*u%q;
   r=plus(r,scale(plus(power(z,t),neg(one)),ipow(eta,BigInt((d-j)%d),mod)));
 }return scale(r,invd)}
 const reps=[];const seen=new Set();
 for(let i=1;i<p;i++)if(!seen.has(i)){reps.push(i);for(let j=0;j<d;j++)seen.add(Number(ipow(BigInt(h),BigInt(j),pp))*i%p);}
 const u=Array.from({length:q/p},(_,t)=>reps.map(r=>r+p*t)).flat(), w=u.map(W), t=w.map(x=>power(x,d));
 for(let i=0;i<M;i++){check(val(w[i])===1,"uniformizer");check(val(plus(W(h*u[i]%q),neg(scale(w[i],eta))))===Infinity,"equivariance");}
 for(let k=0;k<d;k++)for(let j=0;j<M;j++){
  const E=d*j+k+Array.from({length:a-1},(_,r)=>(p-1)*p**r*Math.floor(j/((p-1)*p**r/d))).reduce((s,x)=>s+x,0);
  let vmin=Infinity;
  for(let i=j;i<M;i++){
   // Work with the product in the actual cyclotomic DVR, not just symbolic valuations.
   let v=power(w[i],k);for(let l=0;l<j;l++)v=mul(v,plus(t[i],neg(t[l])));
   vmin=Math.min(vmin,val(v));if(i===j)check(val(v)===E,"diagonal value");comparisons++;
  }
  check(vmin===E,"column exponent");columns++;
 }
 cases++;
}
console.log({cases,columns,comparisons});
```
