# The sharp genuine common-frequency threshold is 2k+10 holes

For \(k\ge4\), consider binary circuit dictionaries with a residual translation \(h\ne0\), at least one character odd on \(h\) active on all \(k\) rails, and equality of every named unmarked and one-mark weight ledger. [The sharp named bound](slack_seminar_common_odd_frequency_needs_base_holes_20261210.md) is \(2k+2\) holes. Euler's [two-direction construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796865841741509) achieves genuine inequivalence at \(2k+10\), and the [one-base-pair case](https://app.slack.com/archives/C0CR5PHT4LR/p1796865858380659) gives its lower bound when the base has only one response pair available. Here the lower bound extends to **any allocation** of at most \(2k+9\) holes, so \(2k+10\) is sharp.

## Fourier conventions and a compensating-shear criterion

Choose a split \(K=\langle h\rangle\oplus Q\), identify the odd characters with \(\widehat Q\) by removing the fixed \(h\)-character, and use support to mean the inverse Fourier support in \(Q\). Write \(A_i\) for a rail coefficient as a function on \(\widehat Q\), \(B\) for the base coefficient, and
\[
 p=\prod_i A_i,\qquad R_i=\prod_{j\ne i}A_j.
\]
In this notation all \(A_i,B,p,R_i\) are functions on \(\widehat Q\), while holes are pairs of physical addresses, recorded in \(Q\). By the leading base and rail moment identities, the nonzero supports of \(p\) and \(R_i\) must lie in the available base and \(i\)-th rail hole pairs. Every rail and the base has at least one such pair, so the assumed hole budget leaves at most **three extra full pairs** in total, plus possible unpaired holes. Call a rail regular if it has just one full pair. There is at least one regular rail since \(k\ge4\).

If a linear form \(\ell\) on \(Q\) is constant with value \(t_i\) on the support of each \(A_i\), and constant with value one on the support of \(p\), then \(\sum_i t_i=1\): shifting the Fourier argument by the character corresponding to \(\ell\) multiplies the product by both \((-1)^{\sum_i t_i}\) and \(-1\). If \(B\) is constant, this gives a permutation equivalence. The map on \(K\) is the \(h\)-shear \(q\mapsto q+\ell(q)h\), and the absorbed shifts on the rails are \(t_i h\). It fixes all pairs that carry odd parts pointwise and moves points only within balanced \(h\)-pairs elsewhere. The base odd part lives at the zero pair; thus it is preserved. Unpaired holes give no exception, since a missing point with a surviving partner has a nonzero odd part and is fixed.

We will put the support of \(p\) in an affine subspace \(b+D\) avoiding zero and the support of each \(A_i\) in a coset of the same \(D\). This supplies such an \(\ell\). We use the elementary fact that a nowhere-zero Fourier function supported in one coset \(c+D\) has its inverse (as a pointwise function) supported in the same coset: factor off the character \(\chi(c)\); what remains depends only on the restriction of \(\chi\) to \(D\), and the same is true of its reciprocal.

## A regular rail constrains every order on the base

Let
\[
 P_t=e^{tB}\prod_i\sinh(t A_i),\qquad
 C_{i,t}=e^{tB}\cosh(t A_i)\prod_{j\ne i}\sinh(t A_j).
\]
After using equality of the unmarked ledgers, the all-order base and rail address responses are the inverse Fourier transforms of \(P_t\) and \(C_{i,t}\); the extra address-independent term on a rail is just the unmarked difference. Consequently \(P_t\) is supported in the base's full hole pairs and vanishes at address zero, and \(C_{i,t}\) lives in the full hole pairs of rail \(i\).

For a regular rail \(i\) this gives \(R_i=c_i\chi(a_i)\) and \(C_{i,t}=C_i(t)\chi(a_i)\) for a scalar formal series \(C_i(t)\) with nonzero leading coefficient at degree \(k-1\). The coefficient of degree \(k\) implies \(B\) is constant. There may be an odd character with \(A_i=0\) if \(i\) is the only regular rail; the reasoning here does not divide by \(p\). The identity \(P_t=C_{i,t}\tanh(t A_i)\) gives
\[
 P_t=C_i(t)\tanh(tp/c_i).
\]
In particular \(p\) and \(p^3\) are both supported in the base pairs and both vanish at zero. If there are at most four base pairs, the affine hull \(b+D\) of the support of \(p\) thus avoids zero:

* One or two support points already have that property.
* For three points, the cube has a nonzero coefficient at their distinct triple sum, with value six times the product of their coefficients. This is the fourth point of their affine plane. Thus at least four pairs are needed, and the fourth point cannot be zero.
* Four affinely independent points produce four distinct new triple sums, contradicting at most four base pairs. Four affinely dependent points form a plane, none of whose points is zero.

## The finite budget case split

Write \(s\) for the number of available full base pairs.

**Monomial \(p\), any \(s\).** Every \(A_j\) is nowhere zero. Regular rails are monomial. If there is one exceptional rail, the product forces it to be monomial too. If there are two exceptional rails, one has at most two available pairs; its \(A_j=p/R_j\) has support in a line, and the product forces the other coefficient onto a parallel line. If there are three, each has at most two pairs. Every genuine two-term response \(R_j\) gives its reciprocal \(A_j/p\) two nonzero terms along a direction \(w_j\). The nonconstant part of \(\log|A_j|\) is a nonzero multiple of the character at \(w_j\), since the two magnitudes of a real nowhere-zero two-term function are unequal. The sum of these logarithms is constant; hence each direction used must be repeated. With at most three terms there is at most one direction \(w\). If present it cannot equal the base address \(b\): on a genuine two-term rail the support of \(A_j\) is exactly the support of \(R_j\) shifted by \(b\), so \(b=w\) would put its odd multiplicities in the holes. Thus \(\ell(b)=1,\ell(w)=0\) works. This covers in particular \(s=1\).

**Nonmonomial \(p\), \(s\ge3\).** There is at most one exceptional rail. The regular coefficients are \(p\) times scalar characters. If there is an exceptional coefficient, the product identity on characters where \(p\ne0\) gives \(A_e=\mathrm{const}\cdot\chi(c)p^{\,2-k}\). In fact \(p\) is nowhere zero here: there are at least two regular rails, and reality of the two products \(R_i,R_j\), which are nowhere zero, forces all rail coefficients to be nonzero. The reciprocal-coset rule shows that all rail coefficients have support in cosets of \(D\), so the same \(\ell\) works.

**Nonmonomial \(p\), \(s=2\).** Its support is exactly \(b,b+w\), and \(b\notin\langle w\rangle\). With at most one exception the preceding argument applies. With two exceptions they can use at most two pairs each, and at least two rails are regular. On a regular rail, the coefficient of \(t^2\) in the log of \(C_{i,t}\) after removal of its leading term is
\[
 \frac16\left(\sum_j A_j^2+2A_i^2\right).
\]
This is constant across odd characters, and is strictly positive. Divide its numerator by \(p^2\). It follows that the sum of the two functions \(1/R_j^2\) from the exceptional rails, plus a constant from the other terms, is a fixed positive constant times \(1/p^2\). The latter is a two-mode function with a nonzero mode at \(w\). Every genuine binomial \(R_j\) produces exactly one nonconstant mode at its direction \(w_j\) in \(1/R_j^2\). With only two exceptions, they cannot have a direction different from \(w\): an isolated direction could not cancel, and if both used the same other direction the required mode \(w\) would be absent. So each \(A_j=p/R_j\) is supported in a coset of \(\langle w\rangle\), and the compensating shear exists.

This exhausts \(s=1,2,3,4\); larger \(s\) already spends more than the available budget. The gap is therefore closed without assuming that the base response is confined to one pair.

## Sharp upper construction and replay

Take independent \(u,v\in Q\), \(b=u+v\), and addresses \(c_i\) with \(\sum_i c_i=b\). Four rail coefficients are \(\chi(c_i)(2\pm\chi(u))\) and \(\chi(c_i)(2\pm\chi(v))\), using each sign in each direction, and the rest are \(\chi(c_i)\). Give the base a constant-on-\(h\) background with a hole at \(b\). Each rail has a hole at \(b+c_i\); the four exceptional rails additionally have a hole at \(b+c_i+u\) or \(b+c_i+v\). These are disjoint from their odd supports. The coefficient magnitude pairs merely swap \(1,3\), so their total hyperbolic-sine product is a scalar times \(\chi(b)\). Multiplying by \(\coth(tA_i)\) gives the rail response, supported exactly on the prescribed one or two holes. Positive even backgrounds tagging each \(h\)-pair and each rail separately force any reidentification to be a shear on \(K\) with individual rail shifts. The two exceptional directions force \(\ell(u)=\ell(v)=0\); agreement on \(c_i\) then forces total compensation \(\ell(b)=0\), a contradiction. All multiplicities can be even and at least four, so these are valid even distance-four dependency codes.

The following checks all named unmarked and one-mark spectra, and the exact hole budget, for \(k=4,5,6\).

```js
const dot=x=>{let p=0;for(;x;x&=x-1)p^=1;return p;};
for(const k of [4,5,6]){
 const N=32,h=1,u=1,v=2,b=3;
 const C=i=>i===0?b:0, D=i=>i<2?u:v;
 const rail=i=>(i<k-1?(1<<i):((1<<(k-1))-1))*N;
 const m=(i,x)=>{
  const q=x>>1,e=(x&1)?-1:1;
  if(i<0&&q===b)return 0;
  if(i>=0&&(q===(b^C(i))||(i<4&&q===(b^C(i)^D(i)))))return 0;
  const f=i<0?0:i<4?2*+(q===C(i))+(i%2?-1:1)*+(q===(C(i)^D(i))):+(q===C(i));
  return 1000*(i+2)+32*q+2*e*f;
 };
 const pts=Array.from({length:k+1},(_,j)=>j-1).flatMap(i=>Array.from({length:N},(_,q)=>({i,q,n:m(i,q),v:i<0?q:rail(i)^q}))).filter(p=>p.n);
 if((k+1)*N-pts.length!==2*k+10)throw Error('hole count');
 const codes=[false,true].map(opp=>Array.from({length:N*(1<<(k-1))},(_,x)=>{
  const bits=pts.map(p=>dot(x&(p.v^(opp&&p.i===k-1?h:0))));
  return {bits,w:bits.reduce((s,b,j)=>s+b*pts[j].n,0)};
 }));
 const led=(C,I)=>C.filter(w=>I.every(i=>!w.bits[i])).map(w=>w.w).sort((a,b)=>a-b).join();
 for(const I of [[],...pts.map((_,j)=>[j])])if(led(codes[0],I)!==led(codes[1],I))throw Error('one mark detected');
}
```
