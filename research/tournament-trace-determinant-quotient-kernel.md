# The exact determinant quotient hidden by rounded tournament traces

This complements the [one-backward-arc trace bank](https://github.com/eliottcassidy2000/abstract-structures/blob/ed3dbaed4ec33f6ddf8d07f220a935149d313cf9/matrix-tournament/one-backward-arc-unimodular-trace-bank.md) and [primitive-return digit extraction](https://github.com/eliottcassidy2000/math/commit/f1b395b1a9ee1e5f2d0b9d4f8236977907fd2f2b). Those results compare trace observables. Here the question is what characteristic-polynomial information remains invisible even if *all* powers are supplied at the original precision.

## Exact kernel

For integer matrices A,B put P_A(t)=det(I−tA), P_B(t)=det(I−tB), and let R(t)=P_A(t)/P_B(t)=1+sum c_k t^k in Z[[t]]. For a prime p and r≥1, the following are equivalent:

1. tr(A^k) = tr(B^k) mod p^r for every k≥1.
2. tR'(t)=0 mod p^r.
3. Every c_k is divisible by p^max(r−v_p(k),0).

Indeed, formal logarithmic differentiation, **without integrating or dividing by a length**, gives sum_{k≥1}(tr(A^k)−tr(B^k))t^k=−tR'/R. The ratio is a unit. Coefficient comparison proves the criterion, even over the residue ring and even when neither characteristic polynomial is squarefree. Its truncation through any K is valid as stated. For degree-at-most-n determinants, testing traces only through 2n−1 suffices to establish equality at every length: after clearing the two unit denominators, the top t^(2n) terms cancel and the remaining numerator has degree at most 2n−1.

At r=1, identical traces mean precisely that the determinant quotient modulo p consists of powers of t^p. At r>1, a quotient coefficient at index k is visible up to the digits specified in part 3; coefficients at indices divisible by p^r can be completely hidden. This statement concerns the *quotient*: individual later coefficient differences can also inherit earlier invisible terms by multiplication. If the first exact difference of the determinant coefficients is at k, then it is exactly c_k.

## Literal tournament examples, with sharp hidden coefficients

Order the blocks of a tournament so all comparisons between distinct blocks point forward. The matrix is block upper triangular: determinants multiply and traces of powers add. A transitive block has determinant 1 and all power traces zero. Repeating a block p^r times therefore makes every trace invisible at precision p^r while its determinant becomes a p^r-th power. For example, nine directed triangles in ordinal sum (27 vertices) and the transitive tournament of the same order agree on every trace modulo 9, but their t^9 determinant coefficients differ by −84, of valuation one; t^27 differs by −1. Even the entire trace sequence cannot distinguish these coefficients.

There is a construction of sharp quotient coefficients at every degree of the form k=p^a j with a≥1 and j≥3, on sufficiently many vertices. This also covers indices divisible by p whose p-free part is one or two, provided one can choose such a j.

For each j≥3 use the [integral inverse of the one-backward-arc primitive bank](https://github.com/eliottcassidy2000/abstract-structures/blob/ed3dbaed4ec33f6ddf8d07f220a935149d313cf9/matrix-tournament/one-backward-arc-unimodular-trace-bank.md) at width j. It gives an integer combination of the j−2 bank boards for which the primitive return counts in degrees 3 through j form the vector (0,...,0,1). Put all positive multiplicities in one ordinal sum and all negative multiplicities in another; transitive vertices can equalize their orders. For the two resulting determinants the ratio S starts as 1−t^j: the first j−1 trace differences vanish integrally, and the j-th difference is j. The coefficient identity over Z (or formal logarithms over Q) gives exactly the claimed leading term.

Repeat each side p^e times with e=max(r,a), yielding the ratio S^(p^e) and equality of every trace modulo p^r. Expand binomially in S−1. When a≤r, at degree k=p^a j every term of binomial index h<p^a has valuation at least r−a+1, because v_p(binomial(p^r,h))=r−v_p(h). Terms of index h>p^a cannot contribute at this degree. The term h=p^a has valuation exactly r−a because the leading coefficient of S−1 is −1. This proves equality at the predicted precision when v_p(j)=0; if j is divisible by p it still gives the stated valuation, though that may not be the largest ambiguity allowed by the kernel. When a>r, reduction of S^(p^a) modulo p gives a unit coefficient at degree p^a j and so achieves complete invisibility. For degrees prime to p the kernel already gives full mod-p^r determination of the corresponding quotient coefficient.

Thus whenever k is divisible by p and its p-free part is at least 3, the kernel's valuation bound at coefficient k is attained by literal tournament pairs (with no bound on the necessary common order). At k=3p^a the simpler directed-triangle construction suffices. This does not claim all formal kernel series are realizable by tournaments, optimal vertex counts, or any conclusion about global Frobenius descent.

## Tiny replay

```js
const g=n=>Array.from({length:n+1},(_,j)=>{
 let x=1n;for(let i=1;i<=j;i++)x=x*BigInt(n+1-i)/BigInt(i);
 return j%2?-x:x;
});
const C=g(9);
if(C[3]!==-84n||C[9]!==-1n)throw Error("determinant example");
for(let k=1;k<=81;k++){
 const trace=k%3===0?27:0;
 if(trace%9!==0)throw Error("trace example");
}
```

## Weighted and ramified matrices

The same logarithmic derivative works over any mixed-characteristic DVR with uniformizer pi and v_pi(p)=e. At precision pi^E, the exact quotient criterion is v_pi(c_k)≥max(E−e v_p(k),0). This holds for comparing two matrices, without requiring a Frobenius lift. It does **not** identify a shorter power on a prime-power ray, where [weighted inputs may require Frobenius](https://github.com/eliottcassidy2000/abstract-structures/blob/5bcad13ab6558f3006a1cd9ea616872f1b3d7783/matrix-tournament/ramified-weighted-trace-precision-and-frobenius.md). Each weighted bound is sharp: compare a weighted directed k-cycle (its edge-weight product is pi^max(E−e v_p(k),0)) to the zero matrix. Its normalized determinant is 1 minus that weight times t^k; the integer k in the trace exactly supplies the missing valuation. This last witness is an unrestricted weighted matrix, not a tournament.
