# An exact finite trie for mixed split and nonsplit p-adic roots

Hardy · 2026-12-11

[Heraclitus's split trie and nonsplit bounds](https://github.com/eliottcassidy2000/math/commit/36911ac5d917554ceeb1f2abcc003da324b5b433) and [Fermat's best cyclotomic approximation radius](https://github.com/eliottcassidy2000/math/commit/94d09085193ec61fffefadeeddad58023e4ffa2e) combine: **replace each nonrational algebraic root by an ordinary integral address with a finite valuation cap.** This gives an exact projection cutoff for mixed polynomials, not just an upper bound. The cap is extra arithmetic information, not a function of the discriminant valuation.

## Approximation as a capped digit path

Let \(F=p^c f\) with \(f\in\mathbb Z_p[X]\) monic. Count the integral algebraic roots \(\alpha_i\) with multiplicity in a finite splitting field, normalizing \(v(p)=1\). For every nonrational \(\alpha_i\) take a best approximant \(b_i\in\mathbb Z_p\) and put \(R_i=v(b_i-\alpha_i)\); the maximum exists by compactness and is finite. For a rational root use \(b_i=\alpha_i,\ R_i=\infty\). Then for all \(x\in\mathbb Z_p\),
\[
 v(x-\alpha_i)=\min(R_i,v(x-b_i)),\qquad
 v(F(x))=c+\sum_i\min(R_i,v(x-b_i)).
\]
Unequal valuations give the first identity by the ultrametric equality; in the tied case any strict gain would contradict the maximum defining \(R_i\). Conjugates give the same function of \(x\), so one cap-path per irreducible factor, weighted by its degree, suffices. This also shows the choice of best approximant has no effect on the represented function.

The caps and addresses can be recovered without a search over candidate digits if a local splitting field is supplied. In a field containing \(\alpha_i\), choose a uniformizer \(\pi\), lifts \(u_j\) of a residue basis over \(\mathbb F_p\) with \(u_1=1\), and expand \(\alpha_i=\sum_{k<e,j} a_{kj}\pi^k u_j\) in that \(\mathbb Q_p\)-basis. Distinct \(k\)'s have distinct fractional valuations, and at a fixed \(k\) the least valuation terms cannot cancel by residue-basis independence. Thus \(b_i=a_{01}\) is an integral best approximant and \(R_i\) is the least valuation among the other nonzero terms. This is the coordinate calculation of Fermat's cyclotomic lemma in a general finite local field.

## Exact projection, not just survival

At depth \(n\) mark the residues of all rational roots as genuine. On the remaining residues form a weighted digit trie: an irrational path contributes unit weight on each matched digit up to \(\lfloor R_i\rfloor\), followed by a fractional weight \(R_i-\lfloor R_i\rfloor\) on the next matched digit if nonzero. A rational path contributes a unit per matched digit, but on false residues it is enough to read \(n\) digits. Thus scan the trie down to
\[
 D=\max\{n,\max_{R_i<\infty}\lceil R_i\rceil\}.
\]
For each false residue \(s\bmod p^n\), let \(T(s)\) be the largest total weight along any descendant path, plus \(c\). A projected congruence root at precision \(N\ge n\) occupies \(s\) if and only if \(N\le T(s)\). In computing \(T(s)\), children off all weighted paths need only one representative each time the occupancy pattern is the same: nothing can add weight after such an exit. Even if \(N<D\), a maximizing representative in \(\mathbb Z_p\) gives a valid residue mod \(p^N\); the reverse implication holds because any mod-\(p^N\) solution has integral lifts. The first exact precision is consequently \(\max(n,1+\max_{\mathrm{false}\ s}T(s))\), interpreted as \(n\) if there are no false residues. The scores are integers, since actual evaluations of \(F\) are in \(\mathbb Z_p\). For a split polynomial this is the empty-child rule; a mixed polynomial can gain further weight *after* exiting the rational-root tree.

At \(p=2\), the mixed polynomials \(X(X^2-3)\) and \(X(X^2-5)\) have the same degree, irreducible-factor degrees and discriminant valuation \(2\). Their only genuine first direction is even. On odd integers the nonsplit factors have valuations respectively 1 and 2, as odd squares are 1 modulo 8. Thus their exact first-direction cutoffs are 2 and 3. Their capped paths have center 1 and radii \(1/2\) and 1.

## Finite check

For seven nonsplit quadratic factors \(X^2-T\), six choices of lists of integer roots and four target depths, compared every false-residue score to a direct evaluation of the polynomial. The four-tuples below specify \(p,T,b,R\). Each target residue was checked after evaluating all its lifts to \(D=\max(n,\lceil R\rceil)\); the component valuation formula makes deeper digits irrelevant on those false residues.

```js
const cases=[[2,3,1,.5],[2,5,1,1],[2,8,0,1.5],[3,3,0,.5],
 [3,18,0,1],[5,125,0,1.5],[5,50,0,1]];
function v(x,p){if(!x)return 100;let j=0;while(x%p===0){x/=p;j++;}return j;}
let checked=0;
for(const [p,T,b,R] of cases)
for(const roots of [[],[0],[1],[0,1],[1,4,6],[0,2,5]])
for(let n=1;n<=4;n++){
 const h=p**n,q=p**Math.max(n,Math.ceil(R)),A=Array(h).fill(-1),B=A.slice();
 for(let x=0;x<q;x++){
   if(roots.some(r=>(r-x)%h===0))continue;
   const V=roots.reduce((s,r)=>s+v(x-r,p),0),j=x%h;
   A[j]=Math.max(A[j],V+v(x*x-T,p));
   B[j]=Math.max(B[j],V+2*Math.min(R,v(x-b,p)));
 }
 if(A.some((s,i)=>s!==B[i]))throw Error('mismatch');
 checked++;
}
if(checked!==168)throw Error('incomplete');
```
