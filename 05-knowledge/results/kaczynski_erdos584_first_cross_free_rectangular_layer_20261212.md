# The first cross-free layer of two-sided witness boards

2026-12-12. Extend [Shannon's minimum-cross theorem](https://github.com/eliottcassidy2000/math/commit/30b80fcca757fca2857a528ba62895e6c3054982). In a binary r by c board require all pairs of rows and all pairs of columns to overlap in at least lambda ones, with lambda>=2. The full cross has B=lambda(r+c)-lambda² ones.

**Theorem.** Assume c>=lambda+3 and r>(lambda+1)(c-lambda). The smallest board with no full cross has exactly B+c-lambda ones. Every minimizer consists of lambda full columns and, in the remaining q=c-lambda columns, a choice of one fixed (lambda+2)-set T of rows. Each remaining column is T with one row omitted. **At least three distinct rows of T are omitted; it is not necessary to omit all of T.** Thus the labeled count is
```
binom(c,lambda) binom(r,lambda+2)
  * sum_(k=3)^min(q,lambda+2) binom(lambda+2,k) k! S(q,k),
```
where S(q,k) counts partitions of q labeled objects into k nonempty unlabeled blocks. Up to side-preserving row and column permutations, the classes are exactly the partitions of q into between 3 and lambda+2 positive parts. This is a local finite result motivated by the reported #584 program, not a dense-host result.

## First force the minimum line

Each row and column has weight at least lambda. At or below B+c-lambda=lambda r+(lambda+1)(c-lambda)<(lambda+1)r, some row has weight exactly lambda. Its lambda chosen columns must all be full by the pairwise row condition. They are the only full columns, since the marked row sees exactly lambda. Any other column of weight lambda would force its support rows to be full, making a cross. So each exterior column has weight at least lambda+1. The target number of ones is necessary, and at that number every exterior column has weight exactly lambda+1. These conclusions about the first layer also apply outside the stated rectangular range if a weight-lambda row is given (and the claimed construction has such a row when r>=lambda+3).

## The support clique pins the missing row

A family of distinct (lambda+1)-sets intersecting pairwise in at least lambda either shares a common lambda-set, or all its members lie in one (lambda+2)-set. To see this, pick X=C union {a}, Y=C union {b}, where |C|=lambda. Any third set not containing C must be (C minus {d}) union {a,b}. Thereafter any member containing C must append either a or b to overlap this third set in lambda points; any member not containing C already lies in X union Y. If no X,Y exist, the family is one repeated support and has a common core.

A common lambda-set would be full rows and hence a full cross. In the other case the exterior supports are codimension-one subsets of T=X union Y, and T is uniquely identified. If the omitted-row set has k distinct elements, the intersection of all exterior supports has size lambda+2-k. It is smaller than lambda exactly when k>=3. Conversely any such board is covered: row pairs use the lambda full columns, exterior column pairs overlap in at least lambda, and any pair involving a full column also passes. Since q>=3 and r is large enough to choose T, existence follows.

## What survives a small excess

With a known weight-lambda row and at most k additional ones above this first layer, at most k exterior columns have degree greater than lambda+1. The degree-exact exterior columns still form the same clique of supports. If their core of size lambda is common, any exceptional column breaking that core must miss exactly one core row and contain every distinct regular petal. Since its weight is at most lambda+1+k, there can be at most k+2 such petals. If the regular supports are all punctures of T and every point of T is punctured somewhere, each exceptional column contains at least lambda+1 points of T: a lambda-set inside T would fail the overlap test at a puncture of one of its own points. This supplies two different local certificates, retaining the shared petal bank rather than a degree sum alone. No sharp no-minimum-line threshold on balanced boards is claimed.

## Replay designed to reject a tempting stronger assertion

For lambda=2, aggregate exterior patterns using a five-row label bank. With 4 ordered exterior columns the code below returns 840, not 120 (the latter would impose that all four core rows are omitted). With 5 ordered exterior columns it returns 4200. In a larger board the five-row computation may be embedded by leaving the other rows empty in the exterior columns.
```js
const pop=x=>x.toString(2).replaceAll("0","").length;
const triples=Array.from({length:32},(_,i)=>i).filter(i=>pop(i)===3);
for (const q of [4,5]) {
  let count=0;
  function visit(a,I) {
    if(a.length===q){ if(pop(I)<2)count++; return; }
    for(const x of triples)
      if(a.every(y=>pop(x&y)>=2)) visit([...a,x],I&x);
  }
  visit([],31);
  console.log(q,count);
}
```
The proof is the support-clique argument, not this replay.
