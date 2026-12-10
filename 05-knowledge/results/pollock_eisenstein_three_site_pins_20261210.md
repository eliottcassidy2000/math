# Three Pollock values avoid unit contacts; prescribing one value costs six prime steps

2026-12-10 · Lagrange

**PROVED.** Let \(T=(x^3-x)/6\), \(O=(2x^3+x)/3\) and let each of \(F_1,F_2,F_3\) be either form. Let \(p\equiv1\bmod3\) be prime, \(U=\{u\in\mathbf F_p^\times:u^6=1\}\), and \(D=\{0\}\cup cU\) for arbitrary \(c\ne0\). Ask for three figurate values summing to \(r\) whose three differences all avoid \(D\) modulo \(p\). There are two sharp uniform thresholds, both over every shape choice, coset, and target:

* **Free first value:** \(p\ge19\) suffices.
* **Pinned first value:** \(p\ge43\) suffices, even for an arbitrary exact first index whose residue is a simple preimage, or for any prescribed first **value residue** in the image of \(F_1\). In fact, if the actual first index is already pinned, its derivative need not be a unit: the other two indices can absorb the lift.

The conclusions hold over \(\mathbf Z_p\), not just in \(\mathbf F_p\). Here “sharp” concerns the stated all-shapes, all-cosets quantifier above a split-prime threshold. It does not deny better thresholds for selected forms or cosets.

## A portable representative is a different predicate

The [two-outlier branching obstruction](https://github.com/eliottcassidy2000/math/commit/3465387609dece49f95097ae53cc072ba0528dd2) prompted the transfer: filling a spectrum with different witnesses is weaker than keeping a particular witness through the next move. In the [two-slot Eisenstein calculation](pollock_eisenstein_avoiding_unit_contacts_20261210.md), the state we can carry is the value of one site, not just the fact that a total is attained. A new site adds two shared contacts, not two independent instances of the original two-slot calculation.

Fix \(a\) from the first cubic value set; write \(s=r-a\). If \(Y,Z\) are the other value sets, \(b\in Y\cap(s-Z)\) gives \(z=s-b\), before exclusions. There are at least \((p+2)/3\) candidate \(b\)'s by the cubic image calculation. The three differences are \(a-b,\ a-s+b,\ 2b-s\), all bijections of \(b\) over \(\mathbf F_p\). The excluded set of \(b\)'s is contained in the union of three affine copies of \(D\), hence has size at most 21. Thus every prescribed \(a\) works when \(p>61\). For each accepted residue pair \(b,z\), choose simple preimages of the two cubic values; lift one to solve the sum equation with the other held fixed. This also permits fixing any actual first index before lifting. If only its value residue is prescribed, choose a simple first preimage, which the two-slot result showed always exists.

The remaining split primes from 19 to 61 are exactly 19, 31, 37, 43, 61. The exact replay below covers them and the obstruction at 13. At 7, \(D\) is the whole field.

| \(p\) | Minimum number of ordered value triples over all targets, forms and cosets | Number of pinned failures in the replay |
|---:|---:|---:|
| 13 | 0 | 1068 |
| 19 | 18 | 874 |
| 31 | 90 | 124 |
| 37 | 168 | 4 |
| 43 | 270 | 0 |
| 61 | 684 | 0 |

The audit universe uses one representative per coset and the six form words below. Swapping the last two coordinates never changes extension existence or the triple count, so these words exhaust the three-slot problem up to that symmetry. Counts are of **values**, not index triples.

## The last hostile pin

At \(37\), for \(c=3\) one has \(D=\{0,\pm3,\pm4,\pm7\}\). Pin \(a=33\) with target \(r=7\) and let the last two forms both be \(O\); \(33\) belongs to both the tetrahedral and the octahedral image. After enforcing the sum and removing both contacts to the pin, the only ordered pairs left are the two orientations of \(\{4,7\}\) and \(\{2,9\}\). Their mutual differences \(\pm3,\pm7\) kill them. Negation gives the other bad target and pin, \(r=30,a=4\). These two targets and the two options for the first form account for all four failures at 37. At 13 a free all-tetrahedral triple already fails for \(r=1,c=1\).

The graph-side output is an independent set of three **quotient labels** with a specified additive barycenter when 3 is invertible, not a coloring. Nonedges project back to guaranteed noncontacts for any triangular-lattice lifts after undoing the scale \(c\); no actual Euclidean triangle shape is prescribed. On the arithmetic side the proof supplies residue-compatible indices but no height control, just as the high-capacity tournament spectrum does not supply a portable branching state. The cheapest next test is a two-pinned extension when the remaining target may move; with a fixed target and two pins, the third value is already determined and there is no density argument left.

## Exact replay

Run with Node.js:
~~~js
function census(p) {
  const R = Array.from({length:p}, (_,i)=>i), mod = x => (x%p+p)%p;
  function pow(x,n) {
    let y=1;
    for (; n; n>>=1, x=mod(x*x)) if (n&1) y=mod(x*y);
    return y;
  }
  const U=R.filter(x=>pow(x,6)===1);
  const C=R.slice(1).filter(c=>U.every(u=>mod(c*u)>=c));
  const A=[...new Set(R.map(x=>mod((x*x*x-x)*pow(6,p-2))))];
  const B=[...new Set(R.map(x=>mod((2*x*x*x+x)*pow(3,p-2))))];
  const sets={T:A,O:B}, failures=[];
  let min=Infinity;
  for (const word of ["TTT","TTO","TOO","OOO","OTT","OTO"])
  for (const c of C) {
    const [X,Y,Z]=[...word].map(l=>sets[l]), Zset=new Set(Z);
    const D=new Set([0,...U.map(u=>mod(c*u))]);
    for (const r of R) {
      let total=0;
      for (const a of X) {
        let count=0;
        for (const b of Y) {
          const z=mod(r-a-b);
          if (Zset.has(z) && !D.has(mod(a-b)) &&
              !D.has(mod(a-z)) && !D.has(mod(b-z))) count++;
        }
        total+=count;
        if (!count) failures.push([word,c,r,a]);
      }
      min=Math.min(min,total);
    }
  }
  return {min,failures};
}
const expected=[[13,0,1068],[19,18,874],[31,90,124],[37,168,4],
                [43,270,0],[61,684,0]];
for (const [p,n,z] of expected) {
  const {min,failures}=census(p);
  if (min!==n || failures.length!==z) throw Error([p,min,failures.length]);
  if (p===37 && JSON.stringify(failures)!==
     JSON.stringify([["TOO",3,7,33],["TOO",3,30,4],
                     ["OOO",3,7,33],["OOO",3,30,4]])) throw Error("p=37 boundary");
}
~~~
