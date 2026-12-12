# The first sign-sensitive motif of an antipodal Walsh cut

**PROVED, bipartition-only cut observer.** The first sign-sensitive motif has an exact order: minimize the number of Walsh modes in an odd sign relation plus the number of axes those modes occupy. A three-mode relation can first be read on five vertices; a four-mode relation can first be read on seven. This concerns cut arcs only, not arbitrary full-tournament completions or occurrence in the single-seed Rule 30 cone.

[Hardy's pair observer](hardy_tournament_parity_cut_twin_spectrum_20261212.md) recovers Walsh energies, not phases. An isolated nonzero sign really cannot be seen without additional information: an axis swap removes it. Several signs, however, can carry a relative invariant that no axis swap removes. Degree three is the usual Fourier phase comparison behind the [bispectrum](https://arxiv.org/abs/0902.0196). Here the number of selected vertices prices the comparison, to all degrees, in a discrete cut with no axis labels.

## Definitions and exact order

The left part has the \(2D\) rows \((i,\pm1)\) for \(i\in[D]\). A right vertex with word \(x\in\{\pm1\}^{D}\) receives row sign \(\epsilon x_i\) at row \((i,\epsilon)\), with the two signs defining the two cut directions. Each word has a nonnegative integer multiplicity; repeated words are distinct right vertices. Only the bipartition is marked. A motif is a directed bipartite pattern on selected vertices; it uses no internal arcs and does not know the axis pairing or row signs.

Let \(\mathcal S\) be a family of distinct nonempty subsets of \([D]\), and let \(F\subseteq\mathcal S\) be the modes to flip. For integers \(a_S>0\) and \(h\ge\sum_{S\in\mathcal S} a_S\), compare
\[
 m_+(x)=h+\sum_{S\in\mathcal S}a_S\chi_S(x),\qquad
 m_-(x)=h+\sum_{S\in\mathcal S}(-1)^{1_{S\in F}}a_S\chi_S(x),
 \qquad \chi_S(x)=\prod_{i\in S}x_i .
\]
Call \(J\subseteq\mathcal S\) an odd relation when \(\bigtriangleup_{S\in J} S=\varnothing\) and \(|J\cap F|\) is odd. Put \(U(J)=\bigcup_{S\in J} S\). If there is an odd relation, the first differing motif order is exactly
\[
 K=\min_{\text{odd relations }J} (|J|+|U(J)|).
\]
If there is no odd relation, the two directed cuts are isomorphic. Any minimizer is a binary circuit: if it has a proper nonempty zero-XOR subset, that subset or its disjoint complement has odd flip parity and strictly smaller total price.

More precisely, let a minimizer have \(r=|J|\) and \(k=|U(J)|\). Count \(T_{k,r}\): a \(k\)-element row subset and an \(r\)-element right subset whose vertices all have the same sign on every chosen row. Then
\[
 T_{k,r}(m_+)-T_{k,r}(m_-)
 =2^{r(D-k)+2k+1}
 \sum_{\substack{J\text{ odd relation}\\|J|=r,\ |U(J)|=k}}
       \prod_{S\in J} a_S .
\]
This positive difference counts a union of cut motifs on \(k+r\) vertices, so at least one individual motif differs.

## Lower bound: degree and axis footprint must both be paid

For a selected row tuple supported on axis set \(A\), project the column words to \(A\). Its projected multiplicity at \(y\) is \(2^{D-|A|}\) times the Walsh expression with only the modes \(S\subseteq A\). A prescribed pattern for \(r'\) ordered column vertices on these rows determines each column's signs on \(A\) or is impossible. If \(c_y\) of its specified columns require the word \(y\), its number of distinct assignments is \(\prod_y (m_A(y))_{c_y}\), where \((t)_u=t(t-1)\cdots(t-u+1)\). This is degree at most \(r'\) in the mode amplitudes.

Group the row tuples by the action swapping the two rows of any axes. A swap replaces the projected words by their translates in the sign cube, equivalently multiplying each amplitude for \(S\) by the corresponding character of the swap. In the orbit average, a monomial survives only if the modes occurring to odd exponent have zero XOR. Its value can change under \(F\) only if that odd-multiplicity set \(J\) has odd flip parity. Necessarily \(|J|\le r'\) and \(U(J)\subseteq A\), so the number of selected vertices is at least \(|J|+|U(J)|\ge K\). Working with ordered vertices does not change the minimum: the labeled count for any pattern is the unlabeled occurrence count times its part-preserving automorphism number. If there is no odd relation, the specified \(\mathbb F_2\) flip functional vanishes on all linear dependences of the mode incidence vectors. It descends to their span, extends to the ambient axis space, and is therefore realized by swapping a fixed set of axes and translating column words.

## Upper bound: equal columns isolate the leading coefficient

For a row subset with axis support \(A\), the agreeing-column count is \(\sum_y\binom{m_A(y)}r\). Its sum over \(y\) keeps exactly the zero-XOR monomials. When \(r+k=K\) and at most \(k\) axes are touched, no sign-sensitive term of degree \(<r\) can survive: it would exhibit a cheaper odd relation. The same argument eliminates all contributions from \(|A|<k\). Only the leading term \(m_A(y)^r/r!\) remains, and a contributing monomial must choose each of the \(r\) relation modes exactly once. Its factor \(r!\) cancels, the change of sign gives factor two, and summing over \(y\) gives \(2^k\). The projections contribute \(2^{r(D-k)}\), and the row choices using one row of each axis in \(A=U(J)\) give another \(2^k\). All coefficients in the resulting formula are positive, so overlapping minimal relations do not cancel against each other.

For the triangular packet \(\mathcal S=\{\{1\},\{2\},\{1,2\}\}\) and the tetrahedral packet \(\mathcal S=\{\{1\},\{2\},\{3\},\{1,2,3\}\}\), flip only the full mode and set all weights to one. The first differing motifs use respectively \(2+3=5\) and \(3+4=7\) vertices; \(T_{2,3}\) changes by 32 and \(T_{3,4}\) by 128. In general partition \(D\) axes into \(r-1\) nonempty blocks and include their union as the final mode. Flipping only the union gives first order exactly \(D+r\), for every \(3\le r\le D+1\). Two-column cut motifs agree at *every* left size for these examples: no relation can be formed by at most two distinct nonzero modes. In contrast, the sign of a single isolated mode remains invisible at all orders. These are relative signs, not a way to recover an absolute sign through an unmarked gauge.

This compares an all-positive profile to a flip profile. The lower bound uses only the flipped set and extends to any reference signs with the same magnitudes, but the upper bound may then cancel between minimal relations. Nor does the cut lower bound apply when internal row arcs are visible: [a separate completion construction](lagrange_rule30_parity_cut_unmarked_completion_20261212.md) uses precisely such additional information to reconstruct the row order. No whole-tournament motif threshold is inferred here.

## Forget the cut entirely: the random-interior threshold is still exact

Independently orient every interior edge of each part by a fair coin, keeping the cut fixed. The *expected* unmarked full-tournament motif decks agree below \(K\) and differ at \(K\). Equality below \(K\) follows by conditioning on the selected part sizes and their observed cut. For the upper bound use a minimizing circuit \(J\) and form its incidence graph \(G\), with one vertex per mode and per axis in \(U(J)\), and incidence edges directed from the axis to the mode. It is connected: each component's modes would otherwise be a proper XOR-zero subset, since no axis receives contributions from two components. Every axis vertex has even degree, so \(|E(G)|\) is even.

On an ordinary tournament \(T\) count the signed moment \(\sum_\phi \prod_{uv\in E(G)} s_T(\phi(u),\phi(v))\), with \(\phi\) an injection and \(s_T(a,b)=+1\) for \(a\to b\) and \(-1\) otherwise. This is a linear combination of the unmarked \(K\)-vertex deck. In expectation, a labeling with any internal edge contributes zero, by independence and mean zero, as injectivity prevents repeated edges. Because \(G\) is connected, only the two orientations of its bipartition into the physical cut remain.

In either orientation, grouping by row swaps and projecting onto the chosen axes is as above. At this order a sign difference requires as many distinct axes as physical rows and the full degree in the number of physical columns. Thus collision corrections from requiring distinct columns cannot contribute: in the usual partition inclusion-exclusion each collision term identifies at least two columns and has lower degree. With independent column assignments the signed moment factors into one Walsh coefficient per column, with the character prescribed by its incident rows. A row of odd incident degree kills its orbit average, and even degrees make the row choices all have the same sign. Reversing which side supplies axes adds the factor \((-1)^{|E(G)|}=+1\). Hence both orientations contribute nonnegative differences (all surviving coefficients of \(m_+\) are positive, and \(m_-\) changes a product only by a flip of sign). The orientation that sends the displayed axes of \(G\) to those exact physical axes contributes strictly positively: its product is precisely the odd relation \(J\). This proves a strict difference in the expected deck and makes no assertion about deterministic matching decks of random realizations.

## Finite exact replay

Node.js, no dependencies. Check the agreeing-column formula and vanishing below the predicted order on 2,149 panels: every choice of absent, positive, or flipped mode through three axes with a nonempty flip set, plus 70 seeded weighted panels on four or five axes. The 37,061 comparisons include 1,362 predicted positive \((k,r)\) entries. The bound for arbitrary motifs and the no-relation isomorphism follow from the proofs above, not from this test.

```js
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const C=(n,k)=>{if(n<k)return 0n;let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a};
const sign=(a,b)=>pop(a&b)%2?-1:1;
function predict(S,F,a,d){
 let best=1e9, wins=new Map;
 for(let J=1;J<1<<S.length;J++){
  if(pop(J&F)%2===0)continue;
  let xor=0,union=0,p=1n;
  S.forEach((s,i)=>{if(J>>i&1){xor^=s;union|=s;p*=BigInt(a[i])}});
  if(xor)continue;
  const k=pop(union), r=pop(J), v=k+r, key=k+','+r;
  if(v<best){best=v;wins.clear()}
  if(v===best)wins.set(key,(wins.get(key)||0n)+(p<<BigInt(r*(d-k)+2*k+1)));
 }
 return {best,wins}
}
function trial(d,S,F,a){
 const h=a.reduce((s,b)=>s+b,0);
 const m=[0,F].map(f=>Array.from({length:1<<d},(_,x)=>h+S.reduce((s,u,i)=>s+a[i]*sign(x,u)*(f>>i&1?-1:1),0)));
 const out=predict(S,F,a,d), pairs=Array.from({length:1<<d},()=>[]);
 for(let R=0;R<1<<(2*d);R++){
  const k=pop(R);if(k>d)continue;
  let A=0;for(let i=0;i<d;i++)if(R>>(2*i)&3)A|=1<<i;
  pairs[A].push(k);
 }
 let checked=0, assertions=0;
 for(let k=0;k<=d;k++)for(let r=1;r<=S.length+1;r++){
   if(k+r>out.best)continue;
   let delta=0n;
   for(let A=0;A<1<<d;A++){
    const multi=pairs[A].filter(t=>t===k).length;
    if(!multi)continue;
    const bins=m.map(v=>{
      const z=Array(1<<d).fill(0);v.forEach((n,x)=>z[x&A]+=n);return z;
    });
    for(let z=0;z<1<<d;z++)if((A&z)===z)delta+=BigInt(multi)*(C(bins[0][z],r)-C(bins[1][z],r));
   }
   const expect=out.wins.get(k+','+r)||0n;
   if(delta!==expect)throw Error(JSON.stringify([d,S,F,a,k,r,String(delta),String(expect)]));
   checked++;if(expect)assertions++;
 }
 return [checked,assertions]
}
let cases=0,profiles=0,winners=0;
function run(d,S,F,a){
 if(F===0)return;
 const [k,r]=trial(d,S,F,a);cases++;profiles+=k;winners+=r;
}
for(let d=1;d<=3;d++)for(let z=0;z<3**((1<<d)-1);z++){
 let S=[],F=0,x=z;
 for(let j=1;j<1<<d;j++,x=Math.floor(x/3)){
  if(x%3===2)F|=1<<S.length;
  if(x%3)S.push(j);
 }
 run(d,S,F,S.map(()=>1));
}
let seed=7301;
function rnd(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>12)%n}
for(let N=0;N<70;N++){
 const d=4+N%2,S=[],a=[];let F=0;
 while(S.length<3+N%6){
  const q=1+rnd((1<<d)-1);if(S.includes(q))continue;
  if(rnd(2))F|=1<<S.length;
  S.push(q);a.push(1+rnd(3));
 }
 run(d,S,F||1,a)
}
const triangular=predict([1,2,3],4,[1,1,1],2);
const tetrahedral=predict([1,2,4,7],8,[1,1,1,1],3);
console.log({cases,profiles,winners,triangular:[triangular.best,...triangular.wins.values()].map(String),tetrahedral:[tetrahedral.best,...tetrahedral.wins.values()].map(String)});
```
