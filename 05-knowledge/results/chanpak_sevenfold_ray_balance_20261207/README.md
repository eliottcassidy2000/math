# The prime and sevenfold axes become a slope and a one-component gap

December 7, 2026. Companion [physical ray, phase, and quotient arithmetic](RAYS.md). This builds on the [proper-divisor classification \(F=U+S\)](../duck_primes_20260925.md) and the [three balanced height tests](../chanpak_ternary_buckets_20261122/DIVISOR-TYPES.md). It is an all-order reduction, not proof of universal Chan–Pak coverage.

## 1. Why the repeated prime matters

In the mixed case \(p^2qr\), \(F=10,S=7,U=3\); those are numbers of divisors in overlapping categories, not factor sizes. On the fixed support \(\{3,7,p\}\), more is true geometrically. For \(21p^2\), a tournament with three nonsingleton strongly connected components must distribute four prime occurrences over three positive strong heights. Since 7 and 21 are not heights, the only multiset is \(\{3,p,7p\}\). Conversely three such components can be joined in order. The inherited tests at \(63p\) and \(147p\) isolate respective sides. **The repeated copy of \(p\) is exactly what lets one component test \(p\) while another consumes \(7p\).** Testing positivity of the total without the component condition would miss the point.

The finite first two quotient pairs from [RAYS](RAYS.md) supply examples at \(p=103,463\) by ordinary joins of a triangle and the two witnessed axes. Putting a \(+2\) mark on this joined object is a different task: the older component-locality result already prohibits a single reversal to coprime height from such three-component witnesses.

## 2. A growing version: slope versus intercept

Fix an odd prime \(p\ne3,7\), and let \(C(a,b)\) be the largest number of nonsingleton strongly connected components among tournaments of height \(N_{a,b}=3^a7p^b\). Put \(C=-\infty\) if no tournament has that height. Assume \(a,b\ge2\). The following row laws hold at **every** size:

| Axis availability | Maximal number or bound |
|---|---|
| Both \(p\) and \(7p\) occur | \(C(a,b)=a+b\) |
| \(p\) occurs, \(7p\) does not | \(C(a,b)=a+b-1\) |
| \(p\) missing, \(7p\) occurs | \(C(a,b)\le a+\lceil b/2\rceil\) |
| Both missing | \(C(a,b)\le a+\lfloor b/2\rfloor\) |

Thus the prime axis is a **density of separate components** (slope 1 versus at most \(1/2\) as \(b\) grows with \(a\) fixed). Once that axis is present, the sevenfold axis is **one exact component of difference**, not a change in slope.

Proof: total prime multiplicity is \(\Omega=a+b+1\); the loss from \(\Omega\) is the sum over nontrivial components of their individual multiplicity minus one. A loss of one can only use one double component; it must absorb the sole 7 and can be neither a single 7 nor \(3\cdot7\). Thus it is \(7p\), with \(a\) ordinary triangles and \(b-1\) copies of a \(p\)-component. If \(p\) exists but \(7p\) does not, the loss is at least two; a 63-component, \(a-2\) triangles and \(b\) copies of the \(p\)-component attain exactly two.

If \(p\) is absent, an ordinary component carrying \(d\) occurrences of \(p\) loses at least \(d/2\): for \(d=1\) it needs another prime factor, and otherwise \(d-1\ge d/2\). Let the single component with 7 carry \(c\) occurrences of \(p\). Its loss is at least \(c\) when \(c\ge2\). For \(c=0\) it loses at least two, because both 7 and 21 are excluded. For \(c=1\) it loses at least one if \(7p\) exists and at least two otherwise. Adding the other components' loss, at least \(\lceil(b-c)/2\rceil\), gives the last two rows. For example when \(7p\) and \(p^2\) exist but \(p\) does not, the third row is sharp at odd \(b\) by joining one \(7p\), \((b-1)/2\) copies of \(p^2\), and \(a\) triangles. No assumption that \(p^2\) always occurs is used.

### Exact next lane of strong-component classes

If \(p\) exists and \(7p\) does not, **all** top-grade words for \(N_{a,b}\) now have one of the three special components \(63,\ 21p,\ 7p^2\), with the remaining components of heights 3 or \(p\). This follows because loss two could arise from two double components or a single triple component. The former cannot absorb 7 legally. These three triples are exhaustive. Writing \(B_h(z)\) for the order polynomial of the strong components of height \(h>1\), the singleton-free top grade is thus exactly the sum
\[
 \sum_{(u,v,h)\in\{(a-2,b,63),(a-1,b-1,21p),(a,b-2,7p^2)\}}
 \frac{(u+v+1)!}{u!\,v!}\,(z^3)^u B_p(z)^v B_h(z).
\]
Omit negative exponents if using the formula outside \(a,b\ge2\). The ordinary top grade including singleton components multiplies it by \((1-z)^{-(a+b)}\) because there are \(a+b\) gaps. This exact hierarchy says which strong cores could absorb the first missing \(7p\) unit; knowing that the aggregate height occurs cannot substitute for producing that core.

## 3. What the mod-seven phase supplies to this picture

In the literal clone lattice, the correct sevenfold phase supplies a strong component at \(7q\) whenever the quotient \(q\) happens to be prime, but the quotient itself lies off the original unit-anchor rail. The return \(q\mapsto8q-1\) is the concrete changing-source problem exposed by comparing axes. Conversely the physical \(3h-2\) step from \(h=7q\) goes to \(21q-2\), coprime to \(7q\), not to the simultaneous partner of a scaled prime. This is why a perfect residue selector and a good stock of \(p^2qr\) totals do not close Chan–Pak: the component count must stay visible while the construction changes its physical source chart.
