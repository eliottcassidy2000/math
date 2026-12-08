# Primitive triangles give three different choices for a Chan–Pak target

Read alongside the [Moore primitive ray and its physical detour](../moore_chanpak_primitive_chain_20261207/PRIMITIVE-CHAIN.md), the [Gaussian sevenfold atlas](../moore_chanpak_primitive_chain_20261207/GAUSSIAN-CHAINS.md), and the older [ternary-address and signed gap atlas](../chanpak_ternary_buckets_20261122/BERGGREN.md). The uploaded Joseph Ayoub article, *Periods and the conjectures of Grothendieck and Kontsevich–Zagier*, suggests an important discipline: retain the precise marked representation and justify the change of coordinates, rather than infer new relations from numerically coincident evaluations. Everything below about periods is elementary for these rational arctangents; no conjecture about motives or periods is assumed or proved.

## 1. For an odd leg, minimizing and maximizing pick different geometries

An odd leg \(h>1\) arises from every factorization \(h=uv\), \(1\le u<v\), \((u,v)=1\), using parameters \(m=(v+u)/2,n=(v-u)/2\). This lists all primitive triangles with odd leg \(h\). There are exactly \(2^{\omega(h)-1}\); each complete prime power belongs on one side, and the unmarked factor-pair swap is the only symmetry. Their hypotenuses are
\[
c(u)=\tfrac12\big(u^2+(h/u)^2\big).
\]
This is strictly decreasing for real \(1\le u<\sqrt h\). The closest **coprime** factor pair is the unique shortest-hypotenuse choice, equivalently the geometry with largest \(\arctan(n/m)\). In contrast, the **largest** hypotenuse occurs at \(u=1\): it is the consecutive-parameter Moore line. Hence the choice of which representative is “natural” genuinely depends on which observable is meant to remain small.

For an odd prime \(p>7\), the optimal geometries of the prime and its sevenfold partner are
\[
 \left(p,\frac{p^2-1}2,\frac{p^2+1}2\right),\qquad
 \left(7p,\frac{p^2-49}2,\frac{p^2+49}2\right).
\]
In fact these give primitive triangles for any odd \(p>7\) coprime to seven, although for composite \(p\) they need not minimize. The sevenfold leg increases by a multiplicative change, while the other two sides change by **\(-24,+24\)**. This is an exact geometric 24-window, not a prediction that the two hypotenuses are counts. It is the result of keeping the parameter sum \(p\) fixed and changing the parameter difference from 1 to 7. The signed angular separation is another exact read:
\[
\arctan\frac{p-1}{p+1}-\arctan\frac{p-7}{p+7}
=\arctan\frac{6p}{p^2+7}.
\]
At \(p=1,3\) the odd legs 7 and 21 still have primitive representations (e.g. \((7,24,25)\), \((21,20,29)\)); the geometry by itself cannot account for the tournament exclusions. On the certified Mersenne subchain the left hypotenuse already has the nested one-apex tournament of the earlier note. A physical \(+24\) repair at the prescribed right height is a new, narrower open target, not supplied by the geometry.

## 2. For a hypotenuse, choose Gaussian signs by actual data

The [Gaussian atlas](../moore_chanpak_primitive_chain_20261207/GAUSSIAN-CHAINS.md) realizes each norm \(C=5^a13^b113^c>1\) and its \(7C\) partner. At a fixed norm the allowed sign sheets correspond to choices of conjugates of the Gaussian prime factors, modulo one global conjugation. Unlike simply choosing a representative by numerical angle, one can retain the exact period read. For any list of distinct split rational primes choose nonassociate Gaussian primes \(\pi_p\), and put \(\theta_p=\arg\pi_p\pmod{\pi/2}\). For integer coefficients,
\[
 \sum k_p\theta_p\in\pi\mathbb Q\quad\Longrightarrow\quad k_p=0\text{ for all }p.
\]
Indeed \(\prod(\pi_p/\bar\pi_p)^{k_p}\) would be a root of unity, so Gaussian valuations at \(\pi_p\) are zero; those valuations are \(k_p\). Thus the rational integrals \(\arctan(n/m)=\int_0^{n/m}dx/(1+x^2)\), reduced up to the declared units and conjugation, retain the free signed exponent vector. The arctangent change of variables is certified here by complex multiplication, not inferred from period analogy. Ordered singleton markers in the physical tournament atlas record those same sign choices without changing \(H\). The [path-mass law](PATH-MASS.md) below gives a different, intrinsic choice for deciding *which* component carries the \(7p\) replacement: its limiting probability depends on the actual strong-core inventory.

## 3. For a tree address, choose whether to preserve rank or mass

The [older Berggren word map](../chanpak_ternary_buckets_20261122/BERGGREN.md) sends two adjacent leading-digit sheets to each primitive triangle. Appended tripling is physical along any known seed through ordinal joining. But swapping the two leading digits can pair an absent count with a realized count (the 7/13 and 21/39 examples), so the geometric orbit can be exact while the count-level read is not injective. The [strong marked construction](../chanpak_berggren_square_bridge_20261117/root/PROOF.md) does retain an entire ternary address, but its count outputs then form a sparse different set. Updating one chart does not silently update the other.

An alternative when the desired scalar is already realized is to preserve that scalar and store the geometric choice in padding. Start with an ordered list of \(r\ge1\) strong nontrivial components of total order \(L\) and Hamilton product \(h\). At order \(n\) its \(\binom{n-L+r}{r}\) singleton-gap allocations give pairwise nonisomorphic boards, all with count \(h\). Rank the \(2^{\omega(h)-1}\) leg triangles by increasing hypotenuse and inject them in lexicographic order into gap allocations once the binomial capacity is large enough. This makes the geometric selector and the cost in extra sites explicit, without using this encoding to claim a witness at a missing \(h\). At the same \(n\), SCC lists with more nontrivial components supply more padding choices and, eventually, most of the class or path mass within a fixed target fibre.

The three choices are different: shortest hypotenuse on the leg axis, sign-labelled factorization on the Gaussian axis, and preserving or reading the leading digit on the tree axis. They give real partial constructions and a precise repair question, not a universal selector or a solution of Chan–Pak.
