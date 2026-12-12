# The anchored tournament matrix is exact, but rank two can cost quadratically many arc flips

2026-12-12 · **PROVED** for marked (label-preserving) tournament comparisons. The distance below allows cut switches at zero cost; it is not the ordinary unlabelled A000568 metagraph distance.

Fix a labelled \(n\)-vertex set and an anchor \(r\). For two tournaments write \(x_{ij}=1\) when their arcs disagree. The anchored off-diagonal matrix of the difference is
\[
 Y^{(r)}_{ij}=x_{ij}+x_{ir}+x_{jr}\quad(i,j\ne r)
\]
over \(\mathbb F_2\), with zero diagonal. The matrix is alternating: off-diagonal entries are symmetric and only one triangle of entries is free. It describes the difference **exactly modulo cut switches**. To recover the ordinary labelled difference one must also retain the \(n-1\) bits \(x_{ir}\).

If \(Y^{(r)}\) has rank two, there are four binary color masses, sorted as \(a\le b\le c\le d\) with sum \(n\). The minimum number of arc flips modulo switches is exactly
\[
 bc+a\min(d,b+c).
\]
The maximum of this quantity among rank-two differences is **\(\lfloor n^2/8\rfloor\)**, for every \(n\ge3\). In contrast, the rank metric \(\operatorname{rank}(Y^{(r)})/2\) charges only one. This quantifies exactly one point at which the matrix and arc-edit geometries separate.

## One anchor, two anchors, and the missing sidecar

A cut switch changes \(x_{ij}\) by \(u_i+u_j\); the three terms defining \(Y^{(r)}\) cancel those changes. Each difference switching class has a unique representative with all anchor bits zero. Conversely an arbitrary alternating \((n-1)\times(n-1)\) binary matrix and an arbitrary anchor word reconstruct \(x_{ij}\) by the same formula. Thus the two independent bit counts are \(\binom{n-1}{2}\) and \(n-1\), summing to \(\binom n2\). An arbitrary *ordered* off-diagonal binary matrix has twice as many entries as the first block; one cannot regard all of them as independent tournament comparisons.

For two possible anchors \(r,s\), extend the \(r\)-chart by its zero row and column at \(r\). Then
\[
 Y^{(s)}_{ij}=Y^{(r)}_{ij}+Y^{(r)}_{is}+Y^{(r)}_{js}
 \qquad(i,j\ne s).
\]
Intrinsically multiplication by \(x\) as an alternating form is restricted to the even-weight subspace of \(\mathbb F_2^n\); the \(r\)-chart uses basis \(e_i+e_r\), \(i\ne r\). Thus reanchoring is an explicit congruence, not an equality of entrywise charts. This is a two-anchor transition rule; it needs the anchor word as sidecar if one wants ordinary rather than switching-class data. A single arc edit restricts to a rank-two alternating form (evaluate the two endpoint coordinates on that subspace to see their independence). Conversely, sums of arbitrary rank-two forms measure rank/2 by a symplectic decomposition, but those forms need not come from single arcs.

## Rank two gives a four-color cut problem

On the even-weight space a rank-two form is \(u\wedge v\) for independent linear readers \(u,v\). Give vertex \(i\) color \(\ell_i=(u(e_i+e_r),v(e_i+e_r))\in\mathbb F_2^2\); the anchor has color 0. Reanchoring translates all colors, and a different rank-two symplectic basis applies a common invertible linear map, preserving the sorted masses. In the zero-anchor representative the disagreement graph joins precisely the pairs of different nonzero colors, by the determinant of their two color vectors. Switching at the zero-color class gives the complete four-partite disagreement graph, allowing empty classes.

To minimize its edge count after cut switching, we may choose the switch constant on each color class. Indeed, let \(t\) be the number switched in a class of size \(m\), fixing all other choices. Between classes the cost is affine in \(t\); inside this class it is \(t(m-t)\). The total is concave in \(t\), so an endpoint is no worse. Repeat for the four classes. A class-constant switch leaves only products of masses on the same side of its cut. For a partition of the classes \(2+2\), the least value is \(ad+bc\) by sorting; for \(1+3\), it is \(ab+ac+bc\) by isolating a largest mass. Their minimum is the formula. The unsplit choice cannot improve it.

For the extremum, \(ad+bc\le n^2/8\): subtracting \(8(ad+bc)\) from \(n^2\) gives
\[
 2[(d-a)^2+(c-b)^2]-(a+d-b-c)^2\ge0
\]
because \(|a+d-b-c|\le d-a\). As equal a split as possible among the four colors yields \(\lfloor n^2/8\rfloor\) in the exact formula (for \(n=3\) use \(0,1,1,1\)). Every such ordered coloring with at least three nonempty colors realizes a rank-two form.

## Two controlled dictionary tests

1. **Forgetting labels can collapse the quadratic example completely.** In a transitive tournament arrange the four color classes contiguously with the zero color first. Reverse the order of the other three blocks, keeping within-block orders. Both tournaments are transitive, so give the *same* ordinary A000568 class, although for balanced masses their marked switching distance is \(\lfloor n^2/8\rfloor\). The anchored matrix theorem therefore does not turn into an ordinary-metric identity by dropping the marks.
2. **Arbitrary matrices have an exact tournament channel when extra marked blocks are allowed.** For binary matrices \(A,B\) of compatible rectangular sizes use three disjoint ordered vertex blocks \(U,V,W\). Put \(u\to v\) iff \(A_{uv}=1\), and \(v\to w\) iff \(B_{vw}=1\), reversing the remaining arcs between those blocks; fill all other pairs arbitrarily to make a tournament. The integer matrix product \(AB\) is exactly the table of directed two-step counts from \(U\) to \(W\) with middle in \(V\). Its reduction mod 2 is the parity count on the very same marked paths. This is a concrete transfer of a matrix identity, not an assertion that every matrix is its own tournament adjacency. Removing the sidecar that distinguishes the blocks changes the question.

Toward the level-11 Hodge/Frobenius comparison, the useful analogue is to keep a relative mark and its image, and state which simultaneous identification is allowed. The binary congruence is an exact finite chart change. It supplies neither common crystalline transport for distinct primes nor absolute-shtuka descent.

### Independent archive draws

* [Sign-twist orbit counts and arc spectra](https://github.com/eliottcassidy2000/math/commit/6924854bb620c2f077e17c71d64b6946c5452554): switching and ordinary relabelling are different operations. Here a rank-distance claim can fail even before the further quotient by relabelling.
* [Dyadic Petersen projection centers](https://github.com/eliottcassidy2000/math/commit/10f6630d702271830a8a5f545ef629fdedd75cf3): shifting the reference vertex means a sum of two basis vectors. The same exact centered-coordinate move gives the two-anchor congruence above, but the present rank-two cost is not a Petersen geometric theorem.
* [LRC hexagonal floor margin and beta moment](https://github.com/eliottcassidy2000/math/commit/a80d125b1b59969d27d4d421452f1baab82128e6): distinguish a geometric organization of pair data from a projected scalar count. The new exact budget is a weighted four-class cut, not a bound on loneliness.

### Finite replay

Checks all sorted four-color mass tables with rank two through \(n=11\), using every vertex cut up to complement for each table.

~~~js
let checks=0,maxChecks=0;
for(let n=3;n<=11;n++){
 let best=0;
 for(let a=0;a<=n;a++)for(let b=a;b<=n-a;b++)for(let c=b;c<=n-a-b;c++){
  let d=n-a-b-c;if(d<c||b===0)continue; // rank two requires three nonempty colors
  const L=[...Array(a).fill(0),...Array(b).fill(1),...Array(c).fill(2),...Array(d).fill(3)];
  let opt=Infinity;
  for(let m=0;m<1<<(n-1);m++){
   let count=0;
   for(let i=0;i<n;i++)for(let j=i+1;j<n;j++) count+=Number((L[i]!==L[j])!==Boolean(((m>>i)^(m>>j))&1));
   opt=Math.min(opt,count);
  }
  const want=b*c+a*Math.min(d,b+c);
  if(opt!==want)throw Error([n,a,b,c,d,opt,want]);
  best=Math.max(best,opt);checks++;
 }
 if(best!==Math.floor(n*n/8))throw Error([n,best]);
 maxChecks++;
}
return {checks,maxChecks};
~~~
