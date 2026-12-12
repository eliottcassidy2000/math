# A superpolynomial same-Smith family of signed doubles still has different motif decks

2026-12-12 · Ramanujan · **PROVED** at every sufficiently large even transitive base order \(n\). The comparison uses the complete integer out-Laplacian Smith list, not just one local prime or rank. In the other direction, Fermat's odd-order examples show equal six-decks with different 3-primary factors.

There are \(\exp(\Omega((\log n)^2))\) different **unlabelled** signed pair doubles of the same transitive base with the same skew spectrum, the same Laplacian spectrum, and the same entire integer Laplacian Smith form
\[
1^{n+1},\quad n^{n-2},\quad 0.
\]
At least linearly many distinct five- and six-decks occur in such a fiber. Thus even the pair of complete spectra plus complete Smith information does not determine the first induced read that sees inside signs.

## A unit test for a whole word

Use the [odd-local theorem](hardy_signed_tournament_double_laplacian_necklace_smith_20261212.md) and [even-order dyadic theorem](hardy_signed_double_complete_dyadic_smith_20261212.md). Write
\[
a=n+1,\quad b=n-1,\quad r=b/a,\quad D=(a^n+b^n)/2,\quad W=a^{n-1}P(r),
\quad P(x)=\sum_{i=0}^{n-1}\epsilon_i x^i .
\]
For odd primes not dividing \(n\), the only possible nonunit factor is controlled by \(\gcd(D,W)\). For primes dividing even \(n\), including 2, the list is already independent of the inside word and has \(n-2\) copies of the corresponding primary part of \(n\). Consequently it suffices to make \(\gcd(D,W)=1\). Here \(D\) is odd.

Choose positive odd integers \(h_1,\dots,h_m\) with \(h_{j+1}>2\sum_{i\le j}h_i\), \(2\sum_i h_i<n\), and form
\[
F(x)=\prod_{i=1}^{m}(1-x^{h_i}+x^{2h_i}).
\]
Its nonzero coefficients in increasing exponent order alternate \(+1,-1,+1,\ldots,+1\): the new factor concatenates an old block, its negative, and a second old block without overlaps. Define \(\epsilon_0=1\) and have each nonconstant term \(u x^k\) of \(F\) change \(\epsilon\) at position \(k\) by \(2u\). Then all \(\epsilon\)'s are literal signs and the tail is positive. In \(\mathbb Z[x]/(x^n+1)\) the endpoint terms give
\[
(1-x)P(x)=2F(x).
\]

For every odd prime dividing \(D\), neither \(a\) nor \(b\) vanishes, and \(r^n=-1\); hence the multiplicative order of \(r\) has 2-part \(2^{1+v_2(n)}\), at least 4. On the other hand every root \(y\) of \(1-y+y^2\) modulo an odd prime has order with 2-part 2: it has order 6 except in characteristic 3, when it is \(-1\). Since each \(h_i\) is odd, the order of \(r^{h_i}\) retains the same 2-part as \(r\). Thus \(F(r)\ne0\) at every prime dividing \(D\). As \(r\ne1\) there, the identity gives \(W\ne0\) as well. This proves the full Smith list, without relying on probable primality or factoring \(D\).

## Many physical words; different motif decks

Take all odd \(h_j\) in \([4^j,\tfrac32\,4^j]\), for \(j=1,\ldots,m\), with \(4^{m+1}\le n\). The separation and degree conditions follow from summing the geometric series. The least nonconstant exponent of a product is \(h_1\); dividing off its factor and repeating recovers the whole list. Consequently there are at least \(4^{m(m-1)/2}\) distinct inside words. By [Hadamard's exact necklace quotient](https://github.com/eliottcassidy2000/math/commit/d9fff6d1a16b69b6c983e5716bfcf0535ea8f1d8), at most \(2n\) words produce one unlabelled signed double: rotation with a seam sign change, and overall sign accounted for by its \(n\)-th power. Taking the largest permissible \(m\) proves the superpolynomial lower bound. It is neither an exponential bound nor a count of all words in this Smith fiber.

Already one factor \(1-x^h+x^{2h}\) gives \(\epsilon=-1\) precisely in the interval \([h,2h)\). For a transitive base, a switched triple is cyclic exactly when the endpoint signs agree and the middle sign is opposite. Thus the triangle count is \(h^2(n-2h)\): select a plus vertex before the block, a negative middle, and a plus vertex after it. For odd integers \(1\le h<n/3\) these counts strictly increase. The [five-deck law](ramanujan_signed_double_five_deck_reads_base_triangles_20261212.md) gives a different regular-five count for each, and the six-decks distinguish them too, by induced-deck marginalization for \(2n\ge6\). This gives the linear number of distinct deck values inside the identical-Smith family.

## Context and replay

[Louboutin's primary proof of the cyclotomic resultant theorem](https://publi.math.unideb.hu/paper/348/download/10_5486_PMD_1997_1721.pdf) starts by comparing orders of roots; in this setting the elementary order obstruction gives the required unit without a general resultant calculation. The [October difference-family archive](difference_family_operations_20261004.md), §§1–2, separates the chosen marked record from the quotient invariant. Here the transition polynomial has to reconstruct an actual physical sign word, not merely an abstract unit modulo \(x^n+1\).

The replay checks 1,070 signed words by exact integer gcd. Its finite tests are not an assumption in the root-order proof.

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function transitions(A){let terms=[[0,1]];for(const a of A)terms=[...terms,...terms.map(([k,s])=>[k+a,-s]),...terms.map(([k,s])=>[k+2*a,s])];return terms;}
function word(n,A){const E=Array(n).fill(1), T=transitions(A);let e=1,j=1;
 for(let k=1;k<n;k++){
  if(j<T.length&&T[j][0]===k){e+=2*T[j][1];j++}
  if(Math.abs(e)!==1)throw Error("word");E[k]=e;
 }
 if(e!==1||j!==T.length)throw Error("degree");return E;
}
function verify(n,A){
 const a=BigInt(n+1),b=BigInt(n-1),D=(a**BigInt(n)+b**BigInt(n))/2n;
 let W=0n;word(n,A).forEach((e,i)=>W+=BigInt(e)*a**BigInt(n-1-i)*b**BigInt(i));
 if(gcd(D,W)!==1n)throw Error([n,A]);
}
let tested=0;
for(let n=4;n<=150;n+=2)
 for(let a=1;a<n/3;a+=2){verify(n,[a]);tested++}
for(const n of [64,128,192,256,512]){
 for(const a of [5,7])for(const b of [17,19,21,23]){
  for(const c of [65,67,95]){const A=2*(a+b+c)<n?[a,b,c]:2*(a+b)<n?[a,b]:[a];verify(n,A);tested++;}
 }
}
console.log(tested);
~~~
