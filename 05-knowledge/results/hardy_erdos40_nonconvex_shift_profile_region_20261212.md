# Erdős #40: a seven-shift overlap region is not convex

[Lagrange's local profile principle](./lagrange_erdos40_mesoscopic_half_cap_shift_profile_20261212.md) identifies the convex hull of limiting short-shift profiles with the hull for finite half-cap patterns. [Kaczynski's recurrent-cluster test](https://github.com/eliottcassidy2000/math/commit/f8cc5cdd119adb17cce1c95e26304e592eaed97c) explains which patterns can be mixed in one set. Combining these without taking the global convex hull gives an exact finite region for ordered caps 4 and 5. The region is already nonconvex for $S=\{1,2,3,4,5,6,9\}$, contrasting with [Parmenides's exact two-shift quadrilateral](https://app.slack.com/archives/C0CR5PHT4LR/p1797039873873119).

For a nonempty finite set $P$, write $q_P(t)=|P\cap(P-t)|/|P|$. For an infinite subset of the positive integers use $q_{A\cap[1,X]}(t)$ and consider its subsequential limits on the chosen finite shift bank $S$. The cap bounds *ordered* representations of every sum.

**Finite profile theorem.** For cap 4 or 5 and a bank of $m$ distinct positive shifts, let the finite list of tiles consist of the normalized Sidon sets connected by their $S$-edges, with at most $m+1$ points and diameter at most $m\max S$. Join two tiles when the maximum of their cross-sum convolution is at most two. The set of limiting profiles is exactly the **union of the convex hulls of individual cliques** in this graph. It is a finite union of rational polytopes; taking the convex hull across incompatible cliques may introduce false profiles. Every point of the union is attainable as an ordinary limit, not merely a subsequential limit.

## Why the finite overlap region is exact

Fix an infinite cap-$R$ set $A$ for $R=4$ or 5, and a block length $B$. Partition by translates of a $B$-site interval. Normalize the finitely many possible nonempty block shapes by translation. A shape that is not realized infinitely often as a translated subset of $A$ contributes only finitely many blocks, negligible in growing prefixes. For any two recurrent shapes, possibly the same shape twice, choose disjoint copies. A cross-sum peak of three would give at least six ordered representations of one sum, so the peak is at most two. In particular each surviving shape is Sidon. This compatibility holds across blocks at different partition offsets as well; it depends only on occurrence in $A$.

For each recurring shape, split its graph of $S$-edges into components. Each positive difference occurs at most once in a Sidon set, so there are at most $m$ edges in total, and each component has at most $m+1$ vertices and diameter at most $m\max S$. The components still form a compatible bank, by containment. Their point-weighted mixtures give exactly the original shape's profile on $S$, since every counted pair lies wholly within one component.

For a fixed $B$, compute the profile using only pairs contained in one partition block, then average over all $B$ offsets. The average at shift $t$ equals $(1-t/B)_+q_{A\cap[1,X]}(t)$, since exactly that fraction of block offsets keep a pair together. Its distance to the hull of the compatible recurring components tends to zero: the only deleted mass is the contribution of finitely occurring shapes and the final partial block. Hence the weighted version of any limiting profile lies in the asserted union of hulls. Let $B$ grow. The union is finite and closed, so removing the weights keeps the profile in that same union.

Conversely choose one compatible finite bank and any point-weighted mixture of its profiles. Place copies at anchors $D4^j$ with $D$ larger than twice the largest diameter, assigning each tile a frequency proportional to its desired point-weight divided by its size. Distinct unordered anchor pairs, including doubles, give distinct sum bands. A cross-tile pair contributes at most four ordered representations by compatibility, and a single tile contributes at most two. For any fixed shift, only finitely many pairs cross separated blocks. The prescribed point frequencies thus produce the desired ordinary limit, with at most one partial tile at each prefix endpoint.

Erdős independently obtained the [finite compatible-tile atlas for every cap](https://github.com/eliottcassidy2000/math/commit/b36b4c40cef502183c2f95116e10aedd0818275b). The example below shows why retaining the individual cliques matters even at cap four.

## Explicit missing midpoint at seven shifts

Take the Sidon tiles $P=\{0,1,4,6\}$ and $Q=\{0,3,4,9\}$. Their respective positive difference lists are $\{1,2,3,4,5,6\}$ and $\{1,3,4,5,6,9\}$. Both profiles are attainable by repeating their respective tile alone. Their midpoint has five entries $1/4$ at $1,3,4,5,6$, two entries $1/8$ at $2,9$.

Suppose a compatible mixture realized this midpoint. A tile with at most three points contributes total profile mass at most one on the bank. A tile with at least five points contributes at most $7/5$, because only seven distinct bank differences are measured and a Sidon tile has each at most once. The midpoint has total mass $3/2$. Every tile therefore has four points and attains $3/2$, so all six pair differences lie in the bank. Each of the five coordinates equal to $1/4$ forces every tile to contain that difference, because no remaining tile can exceed it. The only possible full lists are consequently the two displayed above. Each has exactly one realization up to translation and reflection: this can be checked by taking $0$ and enumerating the other three points in $\{1,\ldots,9\}$, as below.

Both types must occur to give positive coordinates at 2 and 9. But whichever reflections are chosen, their cross convolution has a peak of three (attained at sums $4,6,9,11$ in the four choices). Thus their ordered sum count in a disjoint placement would be six. No compatible mixture realizes the midpoint. This is a restriction on profiles, not a density theorem for additive bases.

```js

const P=[0,1,4,6], Q=[0,3,4,9], S=[1,2,3,4,5,6,9];
function diff(A){return A.flatMap((x,i)=>A.slice(i+1).map(y=>y-x)).sort((a,b)=>a-b)}
function reflect(A){return A.map(x=>A.at(-1)-x).reverse()}
function hist(A,B){const m=new Map();for(const a of A)for(const b of B)m.set(a+b,1+(m.get(a+b)||0));return m}
const positive=[...new Set([...diff(P),...diff(Q)])],common=diff(P).filter(x=>diff(Q).includes(x));let groups=[];
for(const H of [P,Q]){
 const want=String(diff(H));let found=[];
 for(let i=1;i<10;i++)for(let j=i+1;j<10;j++)for(let k=j+1;k<10;k++){
  const X=[0,i,j,k];if(String(diff(X))===want)found.push(String(X))
 }
 const expected=[String(H),String(reflect(H))].sort();
 if(String(found.sort())!==String(expected))throw Error([H,found]);
 groups.push([H,reflect(H)]);
}
for(const A of groups[0])for(const B of groups[1]){
 if(Math.max(...hist(A,B).values())!==3)throw Error([A,B]);
}
if(positive.length!==7||common.length!==5)throw Error([positive,common]);
```


## Exact distance to the region and a finite-prefix certificate

The missing midpoint has exactly **$1/8$ distance in $\ell^1$** from the attainable region. Write $C$ for the sum of the five common coordinates and $x_2,x_9$ for the exclusive coordinates. Every compatible clique omits either every realization of the $P$ type or every realization of the $Q$ type. If it omits $Q$, every Sidon tile in the clique satisfies $C+x_9\le5/4$: for four sites the only way to count all six selected distances would be exactly type $Q$, for five or more sites the bound is at most $6/5$, and for up to three sites it is at most one. The other case gives $C+x_2\le5/4$. At the midpoint each linear form is $11/8$, and each has $\ell^\infty$ dual norm one. For equality take the half-mixture of $P$ and $P'=\{0,1,4,9\}$. Their cross peak is two, and the normalized difference from the forbidden midpoint is exactly $-1/8$ in the coordinate 6 and zero elsewhere.

There is also a quantitative version for full finite profiles, not just energy. For any ordered cap $R\ge2$, fixed bank of positive shifts with maximum $T$, and finite set $A$ of size $M$, its profile lies within
~~~
O_R(T^(2 floor(R/4)+3)/M)
~~~
in $\ell^\infty$ of the *true* compatible-tile region, not merely its convex hull. To see this, build the graph of measured shifts on all of $A$. A component of $n$ vertices has diameter at most $(n-1)T$. Since it has $n^2$ ordered pairs and at most $2(n-1)T+1$ possible sums, $n^2\le R[2(n-1)T+1]\le2RTn$, so $n\le2RT$. Call a component bad if an internal sum has more than $\lfloor R/2\rfloor$ representations. Any such sum is measured by [Lagrange's local witness count](https://github.com/eliottcassidy2000/math/commit/83ed775365de145381ff3cbfa6e39495f17f36e4) with short distance at most $2RT^2$. Choosing one witness sum per bad component is injective, since two such disjoint components at the same sum would together violate the global cap. Thus the number of bad components is $O_R(T^{2\lfloor R/4\rfloor+2})$, and their total point mass is $O_R(T^{2\lfloor R/4\rfloor+3})$.

All remaining components are pairwise compatible: disjoint components with a cross peak above the half-cap would already violate $R$ in both orders. Replace the discarded component point mass by a singleton profile. The only lost counted pairs are internal to those discarded components, at most their total point mass for any individual shift. Their resulting mixture is a genuine limiting profile under separated placement. For the seven-shift example this gives a finite obstruction to approximating the midpoint arbitrarily closely as $M$ grows. The quantitative range here is weaker than the mesoscopic *energy* bounds, but it retains nonconvex information.

```js
// Uses P, Q, S, diff and hist from the preceding check.
const PP=[0,1,4,9];
if(Math.max(...hist(P,PP).values())!==2||new Set(diff(PP)).size!==6)throw Error("nearest compatible pair");
if(String(S.map(t=>Number(diff(PP).includes(t))-Number(diff(Q).includes(t))))!==String([0,0,0,0,0,-1,0]))throw Error("distance");
```
