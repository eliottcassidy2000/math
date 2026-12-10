# The quadratic multi-arm hole bound is sharp

[Euler's multi-arm lower bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796865562970689) says that if \(r\) marked rails have a potential odd Fourier response, hiding their one-mark ledgers with fewer than \(2k\) holes on \(k\) rails costs at least \(2r^2\) holes. This bound is attained by **inequivalent even dependency codes** for every power of two \(r\ge2\) and \(k>r^2\). The first separating weighted depth is two. This is a multi-rail extension of the [four-hole one-rail exception](slack_seminar_four_holes_sharp_inequivalent_one_mark_circuit_exception_20261210.md), which is a different regime.

In contrast, equality in the \(2r^2\) bound in its stated regime is impossible when \(r\) is not a power of two. The responding odd sectors are disjoint. Equality in Cauchy--Schwarz across the sectors requires they partition the entire odd sector into equal sizes \(|K|/(2r)\), so \(2r\) divides \(|K|\).

## Construction

Use the usual \(k\)-rail circuit with common binary subspace \(K\) and nonzero shear \(h\in K\). Choose \(H\le K\) containing \(h\), with \(|H|=2r\), and choose \(a\notin H\). Take \(|K|>2r^2\), or much larger if desired. The \(r\) characters \(\alpha_l\) of \(H\) that are odd on \(h\) partition the odd characters of \(K\) into extension blocks \(B_l\). Let \(p_l(q)=\alpha_l(q)\) on \(H\) and zero outside. Its transform is \(|H|\) on \(B_l\) and zero otherwise.

* Responding rail \(i\) has no sites on \(H\); add \(\sum_{l\ne i}p_l(q+a)\) to its positive even-on-\(h\) baseline outside \(H\).
* Use two additional full rails and partition the block labels \(l\) into two nonempty sets. On each of these rails take \(\sum_l p_l(q+a_l)\), where \(a_l=a\) if its label is assigned to that rail and zero otherwise. Every remaining full rail uses \(\sum_l p_l(q)\).
* Give the base and each rail a separate multiplicity range. Inside each range, choose a distinct even-on-\(h\) baseline for each \(h\)-pair, spaced far beyond the perturbations. Use twice the displayed perturbations and even baselines so all actual multiplicities are positive and even.

In a character block \(B_l\), exactly one coefficient vanishes, the one on responding rail \(l\). Each other coefficient has the same magnitude \(2|H|\). Among those other rails, the number where the perturbation for block \(l\) was translated by \(a\) is \((r-1)+1=r\), even. Hence the product of the coefficient signs is \(+1\), independent of the extension character in \(B_l\). The base has zero odd coefficient. Consequently the full one-mark weight response on rail \(l\) is a fixed polynomial times \(\sum_{\chi\in B_l}\chi(q)\), which is supported on \(H\). A mark on any other rail leaves the zero coefficient on \(l\) unmarked and cannot see that character block. Thus all one-mark ledgers agree, yet there are \(r\) nonzero predicted response sectors. There are precisely \(r|H|=2r^2\) holes. The [two-mark convolution criterion](slack_seminar_circuit_partial_weighted_first_moment_and_single_mark_exception_20261210.md) detects a difference, since the total hole budget is less than \(|K|\) and every odd character has just one vanishing coefficient.

## No permutation can undo the shear

The baseline ranges identify every rail and each surviving \(h\)-pair in it. A putative linear equivalence on the base must be \(q\mapsto q+\ell(q)h\), with \(\ell(h)=0\). Its on-rail form after absorbing the target shear into the address is \(q\mapsto q+(\ell(q)+t_i)h\) with \(t_i\in\mathbb F_2\) and \(\sum_i t_i=1\). The coefficient \(t_i\) must equal \(\ell(q)\) at each point at which rail \(i\)'s perturbation is nonzero, because that perturbation changes sign under adding \(h\). On each of the two special full rails the perturbation is nonzero at both \(0\) and \(a\): each part of the partition is nonempty, and all corresponding summands equal \(+1\) at their center. Hence those rails have \(t_i=0\), and \(\ell(a)=0\). On each responding rail the perturbation is nonzero at \(a\), and on the other full rails it is nonzero at zero. This forces all remaining \(t_i=0\), a contradiction. If necessary take \(K\) large so its dimension suffices for rank and any desired bound on mean holes. Doubling the multiplicities leaves even codes; every nonzero word has weight at least four since every nonzero type has multiplicity at least four. They give distinct-site affine configurations.

## First example and replay

For \(r=2,\ k=5,\ |K|=32\), two rails each have four holes. The named one-mark decks agree; marking address \(8\) on rail zero and \(12\) on rail one gives a third binomial-moment difference \(-8192\).

```js
const k=5,N=32,h=1,a=4;
const dot=x=>{let p=0;for(;x;x&=x-1)p^=1;return p;};
const p=(l,q)=>q<4?(-1)**dot((1+2*l)&q):0;
const v=i=>i<k-1?(1<<i)*N:((1<<(k-1))-1)*N;
const perturb=(i,q)=>i===0?p(1,q^a):i===1?p(0,q^a):
 i===2?p(0,q^a)+p(1,q):i===3?p(0,q)+p(1,q^a):i===4?p(0,q)+p(1,q):0;
const m=(i,q)=>i>=0&&i<2&&q<4?0:1000*(i+2)+20*(q>>1)+2*perturb(i,q);
const pts=Array.from({length:k+1},(_,j)=>j-1).flatMap(i=>Array.from({length:N},(_,q)=>({i,q,n:m(i,q),v:i<0?q:v(i)^q}))).filter(p=>p.n);
const codes=[false,true].map(opp=>Array.from({length:N*(1<<(k-1))},(_,x)=>{
 const bits=pts.map(p=>dot(x&(p.v^(opp&&p.i===k-1?h:0))));
 return {bits,w:bits.reduce((s,b,j)=>s+b*pts[j].n,0)};
}));
const led=(C,I)=>C.filter(w=>I.every(i=>!w.bits[i])).map(w=>w.w).sort((a,b)=>a-b).join();
const moment=(C,I)=>C.filter(w=>I.every(i=>!w.bits[i])).reduce((s,w)=>{
 const v=BigInt(w.w);return s+v*(v-1n)*(v-2n)/6n;
},0n);
for(const I of [[],...pts.map((_,j)=>[j])])if(led(codes[0],I)!==led(codes[1],I))throw Error("one mark detected");
const I=[0,1].map(i=>pts.findIndex(p=>p.i===i&&p.q===(i?12:8)));
const diff=moment(codes[0],I)-moment(codes[1],I);
if(diff!==-8192n)throw Error("wrong two-mark moment");
```
