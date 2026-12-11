# One deletion accounts for every exceptional continuous chi-square shift

**PROVED (ordinary unlabelled tournaments).** For the rate-one-per-vertex replacement walk, write \(T\) for any order-\(n\) start and \(M=|\mathrm{Orb}(T)|\) for its labeled orbit size. Set
\[
 t_0=\frac{\binom n2\log2-\log M}{2n},\qquad
 D(T)=\sum_{v\in[n]}\#\{T'\in\mathrm{Orb}(T):T'|_{[n]\setminus v}=T|_{[n]\setminus v}\},
 \qquad B=D(T)M^{-1/n}2^{-(n-1)/2}.
\]
Let \(\Delta_T\ge0\) be the unique solution \(e^{-2n\Delta_T}(1+B e^{2\Delta_T})=1\). Then uniformly over starting tournaments, for each fixed \(c\),
\[
 \chi^2_T(t_0+\Delta_T+c/n)\longrightarrow e^{-2c}.
\]
In particular
\[
 0\le\Delta_T\le\tfrac14\log(3/2)+o(1),
\]
and this upper constant is attained along \(n=3^a+1\) by an explicit family. This is the maximal additional delay *relative to each orbit's own center*, not a claim about which orbit maximizes the absolute mixing time. It refines the [generic orbit window](tournament_dictionary_poissonized_replacement_chi_square_orbit_shift_20261211.md) and the [exceptional deletion-card example](palette_replacement_generic_quotient_window_exceptional_cards_20261211.md): the single-deletion layer alone is sufficient even for exceptional tournaments. Nothing here asserts the same for arbitrary palettes or switching quotients.

## Uniformly suppressing all larger deletions

By the return identity at time \(2t\), an untouched set \(U\) of size \(n-j\) contributes its probability times \(2^{\binom{n-j}{2}}\) times the orbit fraction agreeing on \(U\). Put \(A_T=|\mathrm{Aut}(T)|\). For a fixed \(U\), at most \(\binom nj\) target subsets are available as the image of its labeled card. Each isomorphism to a particular target card has at most \(j!\) full extensions, and the number of isomorphisms to an isomorphic card equals \(|\mathrm{Aut}(T|_U)|\). Dividing by \(A_T\), which is the number of permutations yielding each orbit representative, bounds the agreeing orbit size by
\[
 \frac{(n)_j}{A_T}|\mathrm{Aut}(T|_U)|
 \le \frac{(n)_j}{A_T}3^{(n-j-1)/2}.
\]
The last inequality is [Dixon's automorphism bound](https://doi.org/10.4153/CMB-1967-048-9); see also [Alspach's combinatorial proof](https://doi.org/10.4153/CMB-1968-078-3). This use of a theorem about ordinary tournaments is why we do not transfer the bound to all palettes.

At \(t=t_0+u\) with \(u\) bounded and \(u\ge-O(1/n)\), relative to the no-refresh contribution, the \(j\)-deletion term is bounded by
\[
 \binom nj (n)_j\,3^{(n-j-1)/2} M^{-j/n} 2^{-j(n-j)/2} e^{2uj}.
\]
We dropped \(A_T^{-1}\) and factors at most one. For \(2\le j\le C\log n\) its sum is exponentially small, since already \(j=2\) gives exponential rate at most \(\frac12\log3-\log2<0\), and the other factors grow at most \(\exp(O(j\log n))\). For \(j>C\log n\) with \(k=n-j\ge2\), use the trivial agreeing fraction at most one, as in the generic window, to bound the *absolute* contribution by \(\exp[-(\log2)k(n-k)/2+O(k\log n)]\), which sums to \(o(1)\) for large enough fixed \(C\). All bounds are uniform in the start. At \(k=0,1\) the conditional likelihood ratio is exactly one. The total probability \(K\ge2\) is \(o(1)\) at the relevant times, so subtracting the baseline affects the resulting positive terms by only \(o(1)\).

The terms at \(j=0,1\) are exactly \(e^{-2nu}\) and \(e^{-2nu}B e^{2u}(1-e^{-2t})\), respectively. At the centered time, \(\Delta_T=O(1)\), because \(D(T)\le n^2 3^{(n-2)/2}\) by the same card bound. Thus \(B\le\exp(\frac12n\log(3/2)+O(\log n))\), and the root equation gives \(\Delta_T=\log(1+B)/(2n)+O(1/n)\). The two leading terms at \(t_0+\Delta_T+c/n\) sum to \(e^{-2c}(1+o(1))\); all discarded terms above are uniform. This proves the profile and constant upper bound.

## A rigid two-color marker reaches the sharp delay

Use the iterated lexicographic product \(S_a=C_3[S_{a-1},S_{a-1},S_{a-1}]\) with \(S_0\) a singleton, on \(3^a\) vertices. Its automorphism group has order \(3^{(3^a-1)/2}\): the three top blocks are its maximal proper modules and can rotate, while internal automorphisms act independently. To see the module assertion, a module meeting two top blocks must meet the third or a vertex in that third block sees the two differently; if a proper module meets all three, an outside vertex sees its other two blocks differently. Inductively \(S_a\) has two inequivalent rigid binary decorations. At \(a=0\) take the two singleton colors. At the next level use two blocks with decoration 0 and one with decoration 1 for the first pattern, and two with decoration 1 and one with decoration 0 for the second. Unequal child types prevent nontrivial rotation and each child is rigid. The decorations remain inequivalent by their multiplicities of these two child types.

Attach a new vertex \(v\) with arrows to the decorated card prescribed by one rigid binary decoration. An automorphism fixing \(v\) must preserve the decoration and is trivial, so \(A_T\le n\) even if \(v\) is not intrinsically unique. Deleting \(v\) restores the whole automorphism group of \(S_a\); its extensions fixing \(v\) give at least \(3^{(n-2)/2}/A_T\) distinct orbit points agreeing on the card. Thus \(D(T)\) is at least that large, whereas \(M^{1/n}\le n\). This gives \(\log B/n\to\frac12\log(3/2)\), realizing the maximal additional delay.

## Absolute worst start: the largest automorphism group wins

Let \(A_{\max}(n)\) be the largest automorphism order of an \(n\)-vertex tournament. At
\[
 t_{\rm worst}(c)=\frac{\binom n2\log2-\log n!+\log A_{\max}(n)}{2n}+\frac cn
\]
the maximum chi-square distance over all starts tends to \(e^{-2c}\). In particular exceptional cards can delay their own orbit-centered profile sharply, but they do **not** delay this absolute worst window beyond the largest-automorphism center.

Indeed the no-refresh term here is \((A_T/A_{\max})e^{-2c}\). Multiply the one-deletion coefficient by this same ratio. The bound used above gives \(A_TD(T)\le n^2\,3^{(n-2)/2}\). Also \(A_{\max}\ge 3^{(n-O(\log n))/2}\) by taking an ordered sum of the iterated three-cycle tournaments according to the base-three digits of \(n\), with independent automorphisms inside each block. Thus \((A_T/A_{\max})B=2^{-(n-1)/2}\exp(O(\log n))=o(1)\) as an upper bound. The remaining time-offset factor is bounded, because \(\log A_{\max}=O(n)\). The previously uniform multi-deletion estimate applies at these bounded offsets. A starting chart attaining \(A_{\max}\) gives the matching lower bound through the no-refresh term. At leading plus constant order, this center is \((n-1)\log2/4-\tfrac12\log n+\tfrac12+\tfrac14\log3+o(1)\); the exact formula with \(A_{\max}\), not this coarser expansion, locates the width-\(1/n\) profile.

## Replay

Node; 1,098 labeled small tournaments independently verify the single-card incidence sum via counting distinct orbit configurations and via counting permutations modulo the stabilizer.

```js
const perm=a=>a.length?a.flatMap(x=>perm(a.filter(y=>x!==y)).map(s=>[x,...s])):[[]];
let checked=0;
for(let n=2;n<=5;n++){
 const E=[];for(let j=1;j<n;j++)for(let i=0;i<j;i++)E.push([i,j]);
 const P=perm(Array.from({length:n},(_,i)=>i));const size=1<<E.length;
 function code(t,p){let u=0;E.forEach(([i,j],k)=>{let x=p[i],y=p[j];let v=E.findIndex(([a,b])=>a===Math.min(x,y)&&b===Math.max(x,y));u|=(((t>>v)&1)^Number(x>y))<<k;});return u}
 for(let t=0;t<size;t++){
  const counts=new Map();for(const p of P){const x=code(t,p);counts.set(x,(counts.get(x)||0)+1);}
  const stabilizer=counts.get(t);let D=0,weighted=0;
  for(let v=0;v<n;v++){
    let mask=0;E.forEach(([a,b],k)=>{if(a!==v&&b!==v)mask|=1<<k;});
    for(const [x,a] of counts)if((x&mask)===(t&mask)){D++;weighted+=a;}
  }
  if(D*stabilizer!==weighted||D<n)throw Error([n,t,D,stabilizer,weighted]);checked++;
 }
}
console.log({checked});
```
