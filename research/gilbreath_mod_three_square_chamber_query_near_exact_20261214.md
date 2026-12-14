# The mod-three sign-free square certificate takes nearly twice the rank

Let \(r\ge3\) be the depth and let a query return the squared apex of any one physically realizable signed chamber, at a prescribed odd modulus. The task is to decide whether **all** chamber squares agree, without otherwise seeing the input increments. Over \(\mathbf F_3\), the worst-case exact adaptive query bound is between \(2r-2\) and \(2r-1\). The upper bound uses a fixed list that works for every power of 3. This improves the \(r\) to \(2r+1\) bracket of [Heraclitus's linear chamber certificate](https://github.com/eliottcassidy2000/math/blob/51cdbd0d03b3b82638c700f95dd4b02210a98e3a/research/heraclitus_gilbreath_universal_square_linear_chamber_certificate_20261214.md). It is a statement about queries over arbitrary lifts, not actual prime-window occurrence.

## Lower bound: take the nonzero transcript

Run any correct deterministic strategy on the unit increment at the left edge. All replies are 1: the coefficient at either extreme in every signed chamber is a product of signs along one path. The exact yes-set of this particular transcript is the four vectors \(\pm e_1,\pm e_r\), by [Weil's universal square classification](https://github.com/eliottcassidy2000/math/blob/c37dde5fc03ca5d1bc0a78bd39700a23f660dc4b/research/weil_gilbreath_odd_moduli_universal_square_colors_and_edge_markers_20261214.md). This works for adaptive queries because every input that meets those equations follows the same transcript.

The rows queried on that path have rank \(r\). Otherwise their common kernel gives at least \(p\) indistinguishable points over \(\mathbf F_p\) above the left-edge input and at least \(p\) above its negative, with disjoint fibers since the **linear** observations on them have opposite unit values. That would exceed the four permitted inputs. Use \(r\) independent observed forms as coordinates; their square-one constraint makes the domain the cube \(\{\pm1\}^r\).

Over \(\mathbf F_3\), a residual query has square one precisely where its linear form is nonzero. For \(m\) total probes the product of the \(m-r\) residual forms is a polynomial whose nonzero set on the cube has size exactly four. A nonzero polynomial function of degree \(d\) on this cube has support size at least \(2^{r-d}\). For completeness, reduce to multilinear form using \(X_i^2=1\). If some variable occurs, write \(f=f_0+X_if_1\). Every point where \(f_1\ne0\) supplies at least one nonzero extension, and \(\deg f_1\le d-1\); induction gives the bound. If no variable occurs the support is the whole cube. Thus \(m-r\ge r-2\). This lower bound holds even with feedback or any exact random choice of strategy. More generally the indicator of a residual observation being \(\pm1\) over \(\mathbf F_p\) is \(2-(L-1)^{p-1}-(L+1)^{p-1}\). The same argument gives \(m\ge r+\lceil(r-2)/(p-1)\rceil\) for odd \(p\); the simple nonzero product is stronger at 3.

**What is physical about the final one-query gap?** If arbitrary linear forms replace physical signed chamber forms, the lower bound at 3 is attained even nonadaptively. Choose independent coordinate probes taking \(e_1\) to the all-plus cube vertex and \(e_r\) to a vertex with both signs (an invertible change exists). In each of the two sign groups of the latter vertex, add sum queries along a spanning tree. On the cube such a sum is nonzero exactly when its two entries agree. There are \(r-2\) tree queries and two free group signs, giving precisely the four wanted positives; all-zero independent probes detect the zero input. This construction does not guarantee that the selected rows are physical chamber forms.

## Upper bound: reuse the base and trim the prefix list

Build one base chamber whose backwards observation vector has only units at every row, by selecting each layer's signs so that consecutive signed contributions do not cancel. Hence the same base can serve for both the first-row and second-row tests. Pick the base, all \(r\) singleton flips in the first row, and only prefixes of lengths \(2,\ldots,r-p+1\) (an empty list if the upper endpoint is below 2). Add one flip of alternate signs in the second row, from the **same** base.

At power \(p^a\), remove the least \(p\)-valuation of the increments; if its double is at least \(a\), every square is zero already. Otherwise let \(a_i\) be the normalized increments times the base coefficients (units) and \(T=\sum a_i\). The singleton difference of squares is \(-4a_i(T-a_i)\). If all singleton squares match mod \(p\), every nonzero \(a_i\) is \(T\bmod p\). If their number \(k>1\), then \(k\equiv1\pmod p\) and \(k\ge p+1\). The index of the second one is therefore at most \(r-k+2\le r-p+1\). That prefix flip changes \(T\) to \(-3T\), whose square differs by \(8T^2\ne0\bmod p\). So only one normalized term can be a unit, and then the exact singleton identities force every other term to vanish at the normalized precision. An interior surviving increment yields two adjacent units in the second row. The alternating flip reverses exactly one of them; the difference of squares is four times their product up to sign, which is nonzero. An edge increment yields only one signed path, hence has a common square at all precisions tested.

The total is \(r+2+\max(0,r-p)\), giving \(2r-1\) at \(p=3,r\ge3\). At depth 3 use the base plus first and second rows only as stated; the prefix list is empty. At depth 2 just two distinct squared endpoint-sign forms suffice.

## Carryover and finite check

Use this as a **cost limit** on determining an odd square independently of the orders. It does not turn the large near-dyadic parity counts into integer-height counts. Lagrange's exact mod-three marker count on actual primes is a separate sparsity constraint; these queries cannot make nonzero markers more frequent. The endpoint transcript does not settle the moving last-black depth in Euler's toll argument. The local octagon's degree-four and two-round repair budgets address a different integral generation problem, not chamber query complexity.

Atlas's [local edits versus reads](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/README.md) suggested testing an indistinguishable transcript, then swapping zero for the informative nonzero transcript. Three archival draws: [March Fourier homogeneity](https://github.com/eliottcassidy2000/math/blob/4241bc0092a19fe10cb688d1576f92b0175c482c/04-computation/fourier_homogeneity.py) motivated controlling degree of a product in named binary coordinates; its tournament statistics are not the acceptance function. [August Berggren Walsh compiler](https://github.com/eliottcassidy2000/math/blob/e5746e417895e6762d00132d6a80b6185577c6a0/01-canon/theorems/THM-3357-berggren-three-branch-walsh-level-collapse-and-parent-circuit.md) suggested reusing a marked carrier across two levels, not equating the ternary tree with chamber signs. [Zero-bank sparse-contact replay](https://github.com/eliottcassidy2000/math/blob/308636b103640e515504a6313413906392099c27/04-computation/experiments/gauss_gilbreath_zero_bank_cache_recovery_20261214.cjs) supplied the contrasting zero-transcript idea; here its bound is beaten by the nonzero edge transcript.

The following replay exhausts 66,756 finite-field input windows at four choices of modulus and depth and tests the edge-step product check. The argument at all prime powers is above.

```javascript
function verify(p,r) {
 const c=Array.from({length:r},(_,i)=>i%2?-1:1); // layer-1 coefficient units, abstract signs absorbed into input
 const mod=x=>((x%p)+p)%p; const sq=x=>mod(x*x);
 let n=0;
 for(let mask=0;mask<p**r;mask++){
  let d=Array.from({length:r},(_,i)=>Math.floor(mask/p**i)%p);
  let a=d.map((x,i)=>mod(x*c[i])); const T=a.reduce((a,b)=>a+b,0);
  const reads=[...a.map(x=>T-2*x)];
  for(let j=2;j<=r-p+1;j++)reads.push(T-2*a.slice(0,j).reduce((s,x)=>s+x,0));
  const test=reads.every(x=>sq(x)===sq(T));
  const support=d.map((a,i)=>[a,i]).filter(([a])=>a);
  if(test!==(support.length<=1))throw Error(JSON.stringify({r,p,d}));
  // Edge probe flips one of two adjacent units whenever the sole support is interior.
  if(test&&support.length===1&&support[0][1]>0&&support[0][1]<r-1)
    for(let A=1;A<p;A++)for(let B=1;B<p;B++)
      if(sq(A+B)===sq(A-B))throw Error("edge step");
  n++;
 }
 return n;
}
console.log([[3,9],[5,6],[7,5],[11,4]].map(([p,r])=>verify(p,r)));
```
