# Every disjoint balanced Pollock collision has a definite pairing

Every two disjoint zero-sum five-tuples with equal second and third moments admit, after possibly swapping the tuples, the **same rule** for pairing: pair the least entry of the first tuple with the greatest of the second, and pair the remaining entries in order. The four ordered differences are then positive and the exceptional difference is negative. Consequently all disjoint collisions can be counted on **positive-definite ternary slices**; there is no need to choose an isotropic or square-discriminant ray after making this pairing. This is a change in the difference variable, not an estimate on the original sorted-coordinate difference gcd.

Moreover every fixed positive direction in this pairing supports \(\Theta_d(H^2)\) disjoint collisions through multiplier \(H\), with no height cutoff needed beyond a fixed constant times \(H\). If the four positive coordinates are distinct, the count still has this order after excluding shared pair sums and pair gaps. This does not give constants uniform in the direction.

## From three moments to one exceptional pairing

Sort each list increasingly, writing \(x_1\le\cdots\le x_5,\ y_1\le\cdots\le y_5\), and put \(F(t)=\#\{x_i\le t\}-\#\{y_i\le t\}\). Equality of moments of degrees 1, 2 and 3 means \(F\) is orthogonal under integration to every polynomial of degree at most 2. Thus \(F\) has at least three sign changes after ignoring zeros: otherwise a polynomial with roots only in its at most two sign-change gaps has the same sign and a strictly positive integral against \(F\).

Refine ties within each color arbitrarily into unit steps. There are ten steps from 0 back to 0. Each of the at least four sign runs needs at least two steps, and any run reaching magnitude 2 needs two extra steps. Thus the walk cannot visit both \(+2\) and \(-2\): that would need at least twelve steps. Interchanging colors if necessary gives \(F\le1\). (The same upper bound at each refined step follows inside a tied same-color batch by monotonicity.) In turn \(y_i<x_{i+1}\) for \(1\le i\le4\), since when the \((i+1)\)-st \(x\) is read, at least \(i\) entries of the other color precede it. Disjointness makes the inequalities strict. The remaining difference \(x_1-y_5\) must be negative by equality of first moments. If both orientations work, a fixed lexicographic rule makes the encoding unique.

For distinct entries the same argument enumerates the five previously observed real order cells without numerical feasibility: either five length-two excursions with at least four sign runs, or four alternating excursions, one of length four. This gives 18 words, five orbits under reversal and color swap, as in the [order census](https://app.slack.com/archives/C0CR5PHT4LR/p1796920907869719). The extra point is the constructive definite pairing in all of them, also for repeated entries within one tuple.

## Explicit weighted variance and real scale

In the paired indexing let \(d=(a_1,a_2,a_3,a_4,-S)\), all \(a_i>0\), \(S=\sum a_i\), and \(x-y=gd\). Let \(w=x+y\) in this indexing and \(b_i=w_i-w_5\) for \(i\le4\). The moments are equivalent to
\[
\sum_i a_i b_i=0,\qquad
\sum_i a_i b_i^2=Ng^2,\qquad
N=\frac{S^3-\sum_i a_i^3}{3}>0.
\]
Indeed the quadratic moment gives \(\sum a_iw_i=S w_5\), so \(q_d(w)=\sum a_i(w_i-w_5)^2\). The zero-sum midpoint determines \(w_5=-\sum_i b_i/5\). This proves definiteness and gives an ellipsoid on the three-dimensional weighted plane. All parity conditions remain in the exact conversion \(x=(w+gd)/2,\ y=(w-gd)/2\).

For the canonical order, the exceptional pair is literally the first \(x\) and last \(y\). Their distance \(gS\) bounds their two absolute values since \(x_1\le0\le y_5\). Centering implies every entry in either list has absolute value at most \(4gS\). In particular the canonical direction does not create a hidden near-diagonal region in which \(x,y\) have height much bigger than the difference scale. This explains why the [\(R\log R\) fixed-fiber examples under other pairings](https://github.com/eliottcassidy2000/math/commit/cfcf2b500f2f980a9f793aef83fd0b46336fbee2) can coexist with these definite rays: the changed pairing can spread the examples over different directions.

## Sharp fixed-ray count

The homogeneous quadratic form in \((w,g)\) on the indicated four-dimensional lattice has signature \((3,1)\), hence negative nonsquare determinant. The lattice imposes \(\sum w_i=d\cdot w=0\) and \(w_i\equiv gd_i\bmod2\). Because it has full rank in the rational constraint space, using a lattice basis converts the problem to an integral four-variable quadratic form of the same signature. For any fixed \(d\), the height bound (or the positive-definite ellipsoid) bounds the lattice coordinates by \(O_d(H)\).

There is always a nonzero rational zero: tile an interval by four consecutive subintervals of lengths \(a_1,\ldots,a_4\), with endpoints \(t_0<\cdots<t_4\). The two paired lists \((t_1,t_2,t_3,t_4,t_0)\) and \((t_0,t_1,t_2,t_3,t_4)\) give \(g=1\), identical multisets, and the desired direction. Translate to center them. Both lists have the required strict **within-list** order for the canonical pairing, which therefore persists in an open real neighborhood on the normalized ellipsoid. The rational point also establishes nontrivial solubility over every \(\mathbb Q_p\) for the form in the lattice basis.

Discard the finitely many hyperplane sections giving a shared entry or a shared two-term sum. None is identically the whole ellipsoid. A nonzero midpoint coefficient in such an equality is supported in at most four coordinates and has coordinate sum zero. If it annihilated the midpoint space it would have to be a multiple of \(d\), which has five nonzero coordinates. For a zero coefficient, the only cases are the same index or the same index pair; their difference is a nonempty proper subsum of \(d\), never zero. The same reasoning applies to shared positive gaps after orienting each pair, except that a zero coefficient now gives \(d_i-d_j\). Thus all four distinct positive \(a_i\) suffice to exclude gaps on a nonempty open patch (and a repeated positive \(a_i\) forces a shared gap throughout its fiber).

Apply [Heath-Brown's nonsquare quaternary theorem, Theorem 6](https://ora.ox.ac.uk/objects/uuid%3Abbd3c62f-f010-44b5-8be5-87e903fb0084/files/m7ec02df6e1b8303a66e7a6015ecb6044#page=9) in the integral lattice basis. A nonnegative smooth weight positive at a real point in the retained patch, with \(g/H\) in a compact subinterval of \((0,1)\), has positive singular integral; the rational tiling point gives positive local factors regardless of the real patch. The main term has order \(H^2\) and error \(O_{d,\varepsilon}(H^{3/2+\varepsilon})\). Dropping the real restrictions and using a smooth annular majorant followed by a dyadic sum gives \(O_d(H^2)\). The theorem here counts integer points, not just primitive points; no assumption about the common entry gcd is needed. Combining yields the stated \(\Theta_d(H^2)\) counts.

## Replay and next bound

The following checks the purely combinatorial part, the 18 words and five orbits, and the explicit variance formula on a disjoint collision. The archived contact-free pair can be checked in either color orientation according to the sorted rule.

~~~js
const rev=s=>[...s].reverse().join(""), sw=s=>s.replaceAll("X","_").replaceAll("Y","X").replaceAll("_","Y");
let n=0;const orb=new Set();
for(let m=0;m<1024;m++){
 let F=0,X=0,lo=0,hi=0,s="",runs=[];
 for(let i=0;i<10;i++){
  const x=(m>>i)&1; X+=x; F+=x?1:-1; s+=x?"X":"Y";
  lo=Math.min(lo,F);hi=Math.max(hi,F);
  if(F&&runs.at(-1)!==Math.sign(F))runs.push(Math.sign(F));
 }
 if(X!==5||runs.length<4)continue;
 if(hi>1&&lo< -1)throw Error("no definite orientation");
 n++;orb.add([s,rev(s),sw(s),rev(sw(s))].sort()[0]);
}
if(n!==18||orb.size!==5)throw Error("order census");
const X=[-34,-23,14,16,27], Y=[-36,-19,7,22,26], sum=a=>a.reduce((s,x)=>s+x,0);
const x=[...X.slice(1),X[0]], a=x.slice(0,4).map((v,i)=>v-Y[i]);
const S=sum(a), w=x.map((v,i)=>v+Y[i]), b=w.slice(0,4).map(v=>v-w[4]);
if(a.some(v=>v<=0)||Y[4]-X[0]!==S||sum(a.map((v,i)=>v*b[i]))!==0
 ||sum(a.map((v,i)=>v*b[i]**2))!==(S**3-sum(a.map(v=>v**3)))/3)throw Error("weighted variance");
~~~

Three archive draws: [March's parity/tournament synthesis](https://github.com/eliottcassidy2000/math/commit/866fe560d1a9af167247c48891a5badc47684ffb) suggested avoiding cancellation by reducing to a combinatorial walk; [August's Berggren inverse-cone audit](https://github.com/eliottcassidy2000/math/commit/145f4eef416db9031ad93e929024ef805208414e) suggested specifying a deterministic forward pairing and its exact lattice reconstruction; [November's marked matching trade](https://github.com/eliottcassidy2000/math/commit/e13903a0ae5f096b3e3bd129bbc10af11be88b8f) suggested retaining the exceptional paired edge instead of losing it in an unlabeled signature. The recent seminar's exact local-vs-joint distinctions motivated choosing a pairing from the entire sign walk, not an arbitrary locally optimal pairing.

**Next:** sum in the four positive coefficients with their weight-dependent determinant and exact order region. Uniformly bounding each quadratic slice by its fixed-direction rate alone cannot close the Pollock critical collision bound.
