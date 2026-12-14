# The first binary quadratic descent obstructions have eight or nine points

Let \(q\) run through powers of two, \(N=q^2/4\), and let \(O_s(q)\) be the number of \(\mathrm{PGL}_2(\mathbf F_{q^2})\)-classes of size \(s\) fixed by quadratic Frobenius but with no invariant coordinate chart over \(\mathbf F_{q^2}\). Write \(s=4m+\epsilon\), \(\epsilon\in\{0,1\}\). Then
\[
 O_{4m+\epsilon}(q)=\frac{\binom{N}{m}}q\bigl(1+O(q^{-1})\bigr)
 \qquad\text{uniformly for }2\le m\le N-2.
\]
For \(m=0,1,N-1,N\) the obstruction count is exactly zero. It also vanishes when \(s\equiv2,3\pmod4\). Thus for sufficiently large \(q\), the minimum obstructed size is eight; both sizes eight and nine have \(\frac{q^3}{32}(1+O(q^{-1}))\) classes. This removes the logarithmic lower cutoff in the [previous uniform estimate](https://github.com/eliottcassidy2000/math/blob/1e148e517445c0c8a3e35299156b98a119b848c3/research/pgl2_even_field_frobenius_descent_obstruction_uniform_and_asymptotic_20261214.md).

## The sparse argument: cross-ratios name each translation pair

Use the [translated-only criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/c96a492ab5a8e91f64ac65f99ed21fb607cd6232/cards/marked-ray-escape/quadratic-descent-obstruction.md): all stabilizing lifts of an obstructed class are in the translated type. Choose a lift \(\tau(x)=x^q+a\), for \(a+a^q=1\), and put \(t(x)=x+1=\tau^2(x)\). A uniformly selected union of \(m\) distinct finite \(\tau\)-cycles, with infinity included iff \(\epsilon=1\), is the sampling space. If its linear stabilizer is exactly \(\{1,t\}\), both stabilizing lifts have order four, so the bank is obstructed.

Take \(m\ge2\) fixed. The \(i\)th cycle consists of the two pairs \(\{z_i,z_i+1\}\) and \(\{w_i,w_i+1\}\), with \(w_i=z_i^q+a\). Write \(z_i=x_i+y_i u\), where \(x_i,y_i\in\mathbf F_q\) and \(u\notin\mathbf F_q\). On the sampling grid,
\[
 z_i=x_i+y_i u,\qquad w_i=x_i+y_i u^q+a.
\]
The affine map from \((x_i,y_i)\) to \((z_i,w_i)\) is invertible *as a change of formal variables* over \(\mathbf F_{q^2}\). Thus there are \(2m\) independent formal pair variables.

For an ordered four-tuple of distinct formal points, its cross-ratio depends on precisely the pair variables represented in it. For a variable occurring once this is the nonconstant Möbius dependence in that entry. For a variable occurring twice, put those entries first by an invertible anharmonic change of cross-ratio. If the other two entries are finite \(c,d\), the resulting rational function has the form
\[
 \frac{(z-c)(z+1-d)}{(z-d)(z+1-c)}.
\]
It can only be constant if the monic quadratics coincide, which would give \(c=d\). If one entry is infinity the ratio is a quotient of distinct monic linear terms after cancellation, still nonconstant.

Therefore a permutation of formal points preserving all ordered cross-ratios preserves every four-tuple's set of variable names. A point belongs to pair \(i\) iff **every** four-subset containing the point uses variable \(i\): for a point outside the pair one can choose three other points outside that pair. Thus each pair is held setwise, and infinity, when present, is fixed. Any nonidentity projectivity fixes at most two points, so it swaps at least two entire pairs. It agrees with \(t\) on four points and therefore is \(t\).

For every other labeled permutation there is consequently a cross-ratio equality that fails formally. On the grid, satisfying it requires the vanishing of a nonzero polynomial of degree at most four, after clearing denominators and using the invertible affine substitution above. The grid version of Schwartz–Zippel gives probability at most \(4/q\) per permutation; it works over \(\mathbf F_{q^2}\) on the subset \(\mathbf F_q\). Taking independent seeds has duplicate cycles with probability \(O_m(q^{-2})\), and conditioning on distinct cycles gives the uniform bank model. Hence for every fixed \(m\ge2\) the probability of an extra projectivity is \(O_m(q^{-1})\). This uses the same ordered-face information that is deliberately discarded in the [unframed deletion experiment](https://github.com/eliottcassidy2000/math/blob/e1c95ba673b614ad99e6646f4cbfed00e3256321/research/marked_ray_f64_four_and_five_face_blind_frobenius_pairs_20261214.md), but here variable dependence, rather than the value of one deck, is the witness.

## From seven cycles to the middle

Complement reduces to \(m\le N/2\). For \(g\notin\{1,t\}\), join two cycle variables whenever \(g\) carries a site of one to a site of the other. A bank stabilized by \(g\) is constant on each resulting component. There are \(O(q)\) singleton finite vertices: each such cycle only maps within itself, and the equations \(gx=\tau^j x\) have at most \(2, q+1,2,q+1\) solutions respectively. Indeed the even cases are nonidentity linear projectivities, and a semilinear projectivity with three fixed points is conjugate to pure quadratic Frobenius by normalizing that ordered frame. A component touching infinity has a forced choice after conditioning on \(\epsilon\); forgetting that requirement only increases the count, treating a component with just one finite vertex as at most one additional singleton.

If precisely \(m\) finite cycles are chosen, each selected nontrivial component costs at least two of them. Picking \(i\) singletons and \(j\) nontrivial components costs at least \(i+2j\). Thus there are at most \((m+1)^2(Cq)^m\) stabilizing choices with an absolute constant \(C\), using at most \(Cq\) singleton and \(N\) other components. Since \(\binom Nm\ge(N/m)^m\) and \(|G|<q^6\), the probability of *any* extra projectivity is at most
\[
 (m+1)^2 q^6(C' m/q)^m.
\]
Uniformly for \(7\le m\le16\log q\) this is \(O(q^{-1})\): the upper bound is decreasing in that interval for sufficiently large \(q\), and its value at seven is \(O(q^{-1})\). Ranks two through six use the fixed-\(m\) argument.

For \(m>16\log q\) apply the conditional independent-bit bound from the [same component calculation](https://github.com/eliottcassidy2000/math/blob/1e148e517445c0c8a3e35299156b98a119b848c3/research/pgl2_even_field_frobenius_descent_obstruction_uniform_and_asymptotic_20261214.md#the-translated-upper-envelope-is-saturated-uniformly-down-to-logarithmic-sizes). With \(\rho=m/N\) and \(J=N-O(q)\), it bounds the error by \(C\sqrt{1+m}\,q^6(\rho^2+(1-\rho)^2)^{J/2}\). For \(m\le N/2\), the last factor is at most \(\exp(-(1-o(1))m/2)\). The displayed error is \(O(q^{-1})\) uniformly on this remaining interval (its envelope decreases from \(16\log q\)). The translated coset type has weight \(1/q\), so its fixed-bank contribution gives the upper bound \(\binom Nm/q\) and the fraction with stabilizer exactly two gives the matching lower bound.

## Why a single cycle cannot be obstructed

For a cycle with \(w=z^q+a\), translation by \(b=z+w\) interchanges its two pairs and fixes infinity. The trace is \(b+b^q=1\). Composing that translation with \(\tau\) gives a semilinear involution fixing the bank, conjugate to pure Frobenius. This covers sizes four and five; sizes zero and one are immediate, and complements give the other endpoint cases.

## Small-field checks, not used by the proof

The frame test below counts sampled \(\tau\)-charts with *exactly* the two forced symmetries. For \(q=4,m=2\) it gives 4 of 6 choices for each infinity bit. For \(q=8,m=2\) it gives 96 of 120 for each bit, so it certifies at least 12 obstructed classes per size in that field. It does not require the converse “obstructed implies stabilizer of order two.”

```js

function verify(q,pol,mmax,samples){
 const F=q*q,I=F;
 function mul(a,b){let r=0;while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a&F)a^=pol;}return r;}
 function pow(a,n){let b=1;for(;n;n>>=1,a=mul(a,a))if(n&1)b=mul(a,b);return b;}
 const v=Array.from({length:F},(_,a)=>pow(a,q)), inv=v.map((_,a)=>pow(a,F-2));
 const a=v.findIndex((b,a)=>(a^b)===1), tau=x=>v[x]^a;
 const C=[];for(let x=0;x<F;x++){const c=[x,tau(x),x^1,tau(x)^1];if(x===Math.min(...c))C.push(c);}
 const delta=(x,y)=>x===y?0:x===I||y===I?1:x^y;
 function sig(B,x,y,z){
  const v=delta(z,x),w=delta(z,y);
  return B.map(b=>b===x?I:mul(mul(delta(b,y),v),inv[mul(delta(b,x),w)])).sort((a,b)=>a-b).join();
 }
 function stab(B){
  const target=sig(B,...B.slice(0,3));let s=0;
  for(let i of B)for(let j of B)if(i!==j)for(let k of B)if(k!==j&&k!==i&&sig(B,i,j,k)===target)s++;
  return s;
 }
 let seed=1;const rng=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
 const out=[];
 for(let m=1;m<=Math.min(mmax,C.length-1);m++)for(let e=0;e<2;e++){
  let n=0,good=0;
  function test(T){const B=T.flatMap(i=>C[i]);if(e)B.push(I);n++;if(stab(B)===2)good++;}
  function rec(T,i){if(T.length===m){test(T);return;}for(;i<C.length;i++)rec([...T,i],i+1);}
  if(C.length<=16&&m<=3)rec([],0);else for(let j=0;j<samples;j++){
   const S=new Set();while(S.size<m)S.add((rng()>>>11)%C.length);test([...S]);
  }
  out.push([m,e,n,good]);
 }
 return out;
}
for(const [q,p,want] of [[4,19,4],[8,67,96]]){
 const rows=verify(q,p,2,48);
 if(rows.filter(([m,e,n,c])=>m===2&&c===want).length!==2)
   throw Error("frame census");
}
```
