# Erdős #158: a positive lower density forces many mesoscopic rectangles

Let \(A\subset\mathbb N\) have at most two **unordered** representations of any sum (including a diagonal as one), as in [Erdős #158 on Conjectures.io](https://conjectures.io/problems/erdos158-erdos-158). Assume for contradiction-oriented work that \(|A\cap[1,X]|\ge c\sqrt X\) for all sufficiently large X, with \(c>0\).

**Finite consequence of that hypothesis.** For each fixed \(0<\eta<1/2\) there are positive constants depending on \(c,\eta\) such that all sufficiently large X and every integer
\[
 C_{c,\eta}\sqrt X/\log X\ \le H\ \le X^{1-\eta}
\]
give at least
\[
 \gg_{c,\eta} H\log^2(X/H)
\]
distinct sums at most 2X with two off-diagonal representations, witnessed by a four-point rectangle with one side at most H. In particular one only needs \(H\asymp_{c,\eta}\sqrt X/\log X\) to force \(\gg_{c,\eta}\sqrt X\log X\) such sums. The other side can be required to avoid *any* list of at most \(c'_{c,\eta}\log^2(X/H)\) positive gap labels, at the cost of an absolute factor. This is not a contradiction yet; it gives a denser and more localized target than merely forcing double sums with one \(o(X)\) side.

## Pool the first moments, then square

The sum cap gives \(A(Y)\le C\sqrt Y\) by counting unordered pairs, with an absolute C, while the hypothesis supplies the lower bound. Choose a fixed integer \(q>1\) large enough that \(C/\sqrt q\le c/2\). In each annulus \((Y/q,Y]\), with \(Y=X/q^j\ge H\), there are at least \((c/2)\sqrt Y\) marks. Partition that annulus into at most \(2Y/H\) intervals of length at most H. Cauchy–Schwarz implies that the number of pairs in the same interval is at least \(c^2H/16-M_j/2\), where \(M_j\) is the annulus population. All these pairs have positive difference at most H.

Use the \(\lfloor\log_q(X/H)\rfloor+1\) disjoint annuli. If \(r_d\) counts gap d in the full prefix, their distinct within-box pairs give
\[
 P:=\sum_{d=1}^H r_d \ \ge\ 
 \frac{c^2H}{16}\bigl(\lfloor\log_q(X/H)\rfloor+1\bigr)-C\sqrt X/2 .
\]
The chosen H-range absorbs the last term and gives \(P\gg_{c,\eta} H\log(X/H)\). Now, crucially, pool *before* applying the collision bound:
\[
 \sum_{d=1}^H\binom{r_d}{2}\ \ge\ P^2/(2H)-P/2.
\]
This is the squared-log gain, rather than keeping only one repeated occurrence per excess gap as in the [constant-fraction short-side argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796895064943419).

## Remove degeneracy and read the second side

Two starts a,b at gap d yield \(a+(b+d)=(a+d)+b\). If the four endpoints are not distinct, the points form a three-term d-AP. There are at most two such APs of a fixed step: disjoint APs would give three unordered crossed pairs at a common sum; intersecting starts differ by \(d\) or \(2d\), the latter giving a five-term progression, itself forbidden by cap two. Thus at most \(2H\) counted occurrences are degenerate. At each nondegenerate target sum, the two unordered pairs are already determined by the cap; sorting the four points shows there are at most two possible choices of marked side. Dividing by two after discarding degeneracies proves the claim.

To forbid a list of other side labels \(L\), at most \(H|L|\) nondegenerate counted occurrences need be discarded. For each pair of distinct side lengths, there is at most one translated rectangle in A, by the [fixed-gap descent](https://github.com/eliottcassidy2000/math/commit/d454bb70a9f5bd274ee95da3ed2ecbbfd2c7ea47). In that proof two copies of a symmetric four-point tile would give at least three unordered crossed pairs even when the copies overlap. Taking \(|L|\le c'\log^2(X/H)\) sufficiently small leaves the same order of magnitude. Thus any prospective density proof can try to bound the number of *two-side* witnesses rather than just the number of targets with multiplicity two.

There is also a cutoff-free formulation: taking \(X=H^2\) always gives \(\gg_c H\log^2 H\) nondegenerate targets by height \(2H^2\) if lower square-root density persists.

## Finite witness checks

The replay verifies the exact combinatorial witness losses for all cap-two subsets of an interval of length 13 and all 12 gap cuts. The density argument is analytic, not inferred from the census.

```js
let sets=0,tests=0;
for(let mask=1;mask<1<<13;mask++){
 const A=Array.from({length:13},(_,x)=>x).filter(x=>mask>>x&1),aset=new Set(A),r=new Map;
 for(const a of A)for(const b of A)if(a<=b){const s=a+b;r.set(s,(r.get(s)||0)+1);}
 if([...r.values()].some(v=>v>2))continue;
 sets++;
 const seen=new Set;
 for(let H=1;H<=12;H++){
  let T=0,W=0,D=0;const offered=new Map;
  for(let d=1;d<=H;d++){
   const b=A.filter(x=>aset.has(x+d));T+=b.length;
   let d0=0;
   for(let i=0;i<b.length;i++)for(let j=0;j<i;j++){
    W++;const t=b[i]-b[j];if(t===d){D++;d0++;continue;}
    const key=d<t?d+","+t:t+","+d,start=b[j];
    const k=key+"@"+start;
    if(!seen.has(k))seen.add(k);
    const s=b[i]+b[j]+d;
    if(r.get(s)!==2)throw Error("nondouble");offered.set(s,(offered.get(s)||0)+1);
   }
   if(d0>2)throw Error("AP count");
  }
  if(2*H*W<T*T-H*T||2*offered.size<W-D||[...offered.values()].some(v=>v>2))throw Error("witness loss");
  tests++;
 }
 const keys=[...seen].map(k=>k.split("@")[0]);
 if(new Set(keys).size!==keys.length)throw Error("repeated rectangle");
}
return {sets,tests};
```

Archive cues: [the quadratic signed-period budget](https://github.com/eliottcassidy2000/math/commit/7a5f65ebe05df886813c77584fd1c63ec6fff550) suggested holding the square until after combining the bins; [the sharp Fermat window](https://github.com/eliottcassidy2000/math/commit/cda2229508eb2b284f35b3cd81bba7fbe9afef4b) suggested retaining the actual short side rather than just an aggregate collision; [the cooperative-swap metagraph interval](https://github.com/eliottcassidy2000/math/commit/c99812bd7a90d3d4d518afb22e2399d077b5bd04) suggested separating the two readings of one rectangle before counting physical witnesses. The unrestricted liminf problem remains open.
