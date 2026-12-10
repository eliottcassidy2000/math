# The definite Pollock chart has an exact quartic diagonal to subtract

The [cubic arithmetic envelope](https://github.com/eliottcassidy2000/math/commit/1a6a24d57233f3b85976f475e95f49c2e1e461e9) cannot by itself majorize the uncut integer count in the [definite pairing chart](https://github.com/eliottcassidy2000/math/commit/0f17334d96355c18d2910dc494dadda8d206b382). Already at multiplier \(g=1\) the chart's ordered diagonal contributes
\[
\frac{23}{288}\frac{155}{156\,\zeta(4)}R^4+O(R^3)
\]
primitive difference directions. This is not an obstruction to a cubic off-diagonal count. It is a concrete obstruction to summing uniform approximation errors over full slices without subtracting tilings.

## Exact diagonal in each slice

For positive primitive \(a=(a_1,\ldots,a_4)\), set \(S=\sum a_i\), \(L=4a_1+3a_2+2a_3+a_4\), and \(s_j=\sum_{i\le j}a_i\), including \(s_0=0\). In the canonical chart a diagonal pair of multisets is necessarily the common sorted list
\[
t_j=g(s_j-L/5),\qquad 0\le j\le4.
\]
Indeed the four paired positive differences of a common sorted list are exactly the successive gaps, and centering determines \(t_0\). Thus this direction has exactly one diagonal at multiplier \(g\) if
\[
5\mid gL,\qquad gK(a)\le5R,\qquad K(a)=\max(L,5S-L),
\]
and none otherwise. Summing over multipliers up to \(H\), its exact diagonal subtractor is
\[
\left\lfloor
\frac{\min(H,\,5R/K(a))}{5/\gcd(5,L)}
\right\rfloor .
\]
Without the canonical order but with fixed labeled \(d=(a_1,\ldots,a_4,-S)\), the analogous formula is the sum over the \(4!\) permutations of the positive labels, with \(L\) computed in that order. To see completeness, match the identical multiset by a permutation of its entries (if entries repeat, pick any such matching). Any cycle of that permutation has total signed difference zero. Since there is no proper nonempty zero subsum of \(d\), the permutation must be a single five-cycle. Its four positive edges travel in increasing order, so all entries are distinct and the exceptional edge closes an interval tiling. Different allowed label orders are distinct in the labeled count even if some gap lengths agree.

## The quartic mass survives primitive restriction

The number of strictly increasing zero-sum lists of five integers in \([-R,R]\) is
\[
\frac{23}{288}R^4+O(R^3).
\]
Indeed for ordered lists, shifting each coordinate by \(R\) and applying inclusion-exclusion gives the leading coefficient \((5^4-5\cdot3^4+10)/4!\). A repeated coordinate fixes one extra linear equation in a four-dimensional box and costs \(O(R^3)\), so divide the distinct count by \(5!\).

Equivalently the positive gap polytope \(K(a)\le5R\) has volume \(5(23/288)R^4\): the condition \(L(a)\equiv0\bmod5\) has index 5. Impose \(\gcd(a)=1\) by Möbius inversion on \(a=m b\). If \(5\nmid m\), retain the index-five condition on \(b\); if \(5\mid m\), there is no congruence on \(b\). Boundary errors in either fixed polytope/lattice count are \(O((1+R/m)^3)\), summable over \(m\le 2R\) as \(O(R^3)\). The relative leading correction is
\[
\sum_{5\nmid m}\frac{\mu(m)}{m^4}
   +5\sum_{5\mid m}\frac{\mu(m)}{m^4}
 =\frac{1-5^{-3}}{(1-5^{-4})\zeta(4)}
 =\frac{155}{156\zeta(4)}.
\]
The factor at 5 matters: the congruence must be tested **after** scaling the gap vector. In the \(5\mid m\) branch the unscaled centered entries can be fractional fifths, so substituting \(\lfloor R/m\rfloor\) for the real bound is not an exact replay (it first changes the primitive count at \(R=13\)).

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function mu(n){
 let m=1;
 for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;m=-m;if(n%p===0)return 0;}
 return n>1?-m:m;
}
function gaps(R,m){
 let n=0,B=Math.floor(2*R/m);
 for(let a=1;a<=B;a++)for(let b=1;a+b<=B;b++)
  for(let c=1;a+b+c<=B;c++)for(let d=1;a+b+c+d<=B;d++){
   const L=4*a+3*b+2*c+d,S=a+b+c+d;
   if(m*L<=5*R&&m*(5*S-L)<=5*R&&m*L%5===0)n++;
  }
 return n;
}
for(let R=2;R<=24;R++){
 let brute=0,inv=0;
 for(let a=-R;a<=R;a++)for(let b=a+1;b<=R;b++)for(let c=b+1;c<=R;c++)for(let d=c+1;d<=R;d++){
  const e=-a-b-c-d;if(e<=d||e>R)continue;
  if(gcd(gcd(b-a,c-b),gcd(d-c,e-d))===1)brute++;
 }
 for(let m=1;m<=2*R;m++)if(mu(m))inv+=mu(m)*gaps(R,m);
 if(brute!==inv||R===24&&inv!==22615)throw Error("primitive diagonal");
}
~~~

The diagonal has zero real surface mass in each slice but already has total \(R^4\) integer mass in the smallest possible multiplier. Thus even a proved cubic bound for the main term of the full sphere cannot be paired with an \(o(R^4)\) sum of absolute uncut errors. The exact subtraction above handles this counterexample to such a strategy, not the remaining off-diagonal error or the further shared-summand loci.

Three archive draws: [March's tournament eigenvalue pairing audit](https://github.com/eliottcassidy2000/math/commit/d96df01dc1f8379813aef69417db9e443e10d531) suggested counting precisely which labeled objects survive a change of pairing; [August's projective one-point versus two-place audit](https://github.com/eliottcassidy2000/math/commit/7a3db7830c07bb84af42517baa47c42ebc7785c8) suggested tracking actual representatives instead of counting a geometric locus once; [November's decimal tournament selectors](https://github.com/eliottcassidy2000/math/commit/9276c04bd5b3c3046a681e0b00db2e3b6cf8794d) suggested isolating the exact residue condition before dividing out the scale. The seminar's arithmetic same-fiber tests prompted comparing the true diagonal with the continuum on the very same direction and multiplier.
