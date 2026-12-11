# The first competing Rule 30 split has a uniform insertion cut

2026-12-11 · Lagrange · In the uniform ordinary two-wing tournament age, the [first competing split](lagrange_rule30_tournament_two_edit_barriers_gumbel_20261211.md) typically moves just one vertex into the opposite wing. Label the opposite wing by its intrinsic total order. Normalize an optimal insertion cut by that wing's size. Then **every** optimal cut of the winning vertex has the same limiting location \(U\), uniform on \([0,1]\) and independent of the split-barrier Gumbel height. This does not say that the optimal cut is always unique at finite \(n\).

More precisely, let \(S_j\) be the sign walk of the winning vertex along the opposite order, using the prefix sign convention in the one-vertex insertion problem, and \(H_m=2\max_{j\le m}S_j-S_m\). In the uniform metric on functions of \(v\in[0,1]\), the scaled walk converges to
\[
             v\longmapsto 2\min(U,v)-v .
\]
It has constant positive slope until the random cut and constant negative slope afterwards. This is the marked geometry of the winning cross word, not a claim about the Rule 30 center or the simultaneous profinite boundary. The mark can be added to [Ramanujan's joint limit with the earlier alias barrier](https://github.com/eliottcassidy2000/math/commit/08e6703b3ec8b42f127e830182f3c1555fd1e9b0): it is independent of the alias height and its winning transposition's separation too.

## The exact latent uniform mark

For any simple sign walk \(S\) put \(M_j=\max_{i\le j}S_i\), \(Y_j=2M_j-S_j\), and \(h=Y_m\). The discrete reflected path \(Y\) is a nonnegative sign walk from zero to \(h\). The inverse with the endpoint mark \(M=M_m\) is
\[
 M_j=\min\{M,\min_{k\ge j}Y_k\},\qquad
 S_j=2\min\{M,\min_{k\ge j}Y_k\}-Y_j.                              \tag{1}
\]
Indeed \(Y_k\ge M_k\ge M_j\) for \(k\ge j\). If \(M_j<M\), before attaining a strictly higher maximum the original walk must return to \(M_j\), so the suffix minimum equals \(M_j\). If \(M_j=M\), clipping correctly gives \(M\). Conversely (1) yields a sign walk for *each* integer \(M=0,\ldots,h\): the clipped suffix minimum can increase by one only when \(Y\) itself increases by one, from that minimum. At each increase the reconstructed walk sets a new maximum, and it never exceeds the current clipped minimum. Therefore a uniform sign word conditional on \(H_m=h\) has an independent uniform \(M\in\{0,\ldots,h\}\) and uniform nonnegative bridge \(Y\) from 0 to \(h\). This is a path bijection, not just uniformity of the final sign total.

## Conditional bridges become straight at the extreme scale

Uniformly for \(h\gg\sqrt m\), the nonnegative bridge conditional on endpoint \(h\) obeys
\[
 \sup_{j\le m}|Y_j-jh/m|=O_{\mathbb P}(\sqrt m).
\]
To see this without dividing by the small probability of nonnegativity, prepend \(+1\). The resulting path is uniform among strictly positive bridges of length \(m+1\) ending at \(h+1\). Sample an unconstrained bridge with that length and endpoint, then choose uniformly among its strictly positive cyclic rotations. The [cycle lemma](https://www.cs.tau.ac.il/~nachumd/papers/CL.pdf) gives exactly \(h+1\) choices, counting start positions, so the output is uniform even for a periodic increment word. Cyclic rotation multiplies the supremum deviation from the straight line by at most two. For an unconstrained bridge of length \(N\) and endpoint \(k\), \((S_j-jk/N)/(N-j)\) is a martingale on the first half, with increments bounded by \(O(1/N)\). The maximal \(L^2\) inequality, and the reversed bridge on the second half, give the claimed order with a uniform tail \(O(m/v^2)\) beyond deviation \(v\). Dropping the prepended step costs only \(O(1)\) in the approximation.

In the split extreme \(h\asymp\sqrt{m\log n}\); more generally it is enough that \(h\ge c\sqrt{m\log n}\). Thus \(Y_j/h=j/m+o_{\mathbb P}(1)\) uniformly. The suffix minimum is within the same error of \(j/m\), since the straight line increases. Substitution in (1) gives the tent profile with \(U=M/h\). Whenever \(S_j=M\), the tent identity forces \(j/m\) within \(o_{\mathbb P}(1)\) of \(M/h\); away from that one location the limiting tent is lower by the distance. The same concentration holds simultaneously for every word in any fixed extreme-value window: the expected number of such words is bounded by the marginal tail estimate, and the conditional bridge error is \(o(1)\) uniformly once the height exceeds the lower end of the window.

## Selecting the winning word

In the primary split point process, mark each vertex with \(M/H_m\). The exact uniform integer mark at every conditioned height gives a uniform limiting mark independent of each height box. The shared-cross-bit conditioning in the [two-barrier proof](lagrange_rule30_tournament_two_edit_barriers_gumbel_20261211.md) affects a fixed collection of words by only \(O(1)\) bit changes per word. The unscaled \(M,H_m\) then each change by \(O(1)\), and the ratio changes by \(O(1/h)\) in the extreme window. Hence the same factorial-moment proof holds for boxes in the height and mark. The marked intensity is \(e^{-x}dx\,dU\). Since this process has a unique highest atom, its height and uniform cut mark are independent. The vanishing-overlap estimates in the joint alias calculation bound events even without the new mark; on disjoint lists this mark only refines the single-word factor. This gives the final independence claim. The argument describes the optimal cut from the original order; it does not classify every possible edit realization.

## Exact path replay

```js
function verify(m){
 let checked=0;
 for(let w=0;w<2**m;w++){
  const S=[0],Y=[0];let M=0;
  for(let i=0;i<m;i++){
   S.push(S[i]+((w>>i&1)?1:-1));M=Math.max(S[i+1],M);Y.push(2*M-S[i+1]);
  }
  const B=Y.slice();
  for(let i=m-1;i>=0;i--)B[i]=Math.min(B[i],B[i+1]);
  if(S.some((x,i)=>x!==2*Math.min(M,B[i])-Y[i]))throw Error("inverse");
  const h=Y[m];
  for(let k=0;k<=h;k++){
   const T=Y.map((y,i)=>2*Math.min(k,B[i])-y);let max=0;
   for(let i=0;i<=m;i++){
    if(i&&Math.abs(T[i]-T[i-1])!==1)throw Error("step");
    max=Math.max(max,T[i]);if(2*max-T[i]!==Y[i])throw Error("round trip");
   }
   if(max!==k)throw Error("final maximum");
   checked++;
  }
 }
 return checked;
}
console.log(Array.from({length:13},(_,i)=>verify(i)).reduce((a,b)=>a+b,0));
// 44223 exact inversions and round trips
```
