---
status: PROVED (finite counting and gluing identities, plus a Roth proof using the classical density increment)
scope: Root-change size transfer, a Fermat phase test and elliptic-torsion Roth; no construction of an absolute shtuka
date: 2026-12-11
---

# From rooted tournament perspectives to elliptic pants tests

## 1. What 4 → 12 counted, and how to cross sizes

A perspective is a vertex orbit, as in the
[original census](https://github.com/eliottcassidy2000/math/commit/ec22f2c30bef2f4733957226953e60af3669a2f6)
and [rooted extension theorem](https://github.com/eliottcassidy2000/math/commit/272a409d3e599a7f4d25e367e6279336b6b523b1).
Let \(U_n\) count isomorphism classes and \(P_n\) count pointed
classes. At \(n=3,4,5,6\) these rows are
\[
 (U_n)=(2,4,12,56),\qquad (P_n)=(4,12,48,296).
\]
So \(P_n=U_{n+1}\) fails already at \(n=5\), with \(48\ne56\).
Marking an arriving vertex produces \(P_{n+1}\), not \(U_{n+1}\).

Here is an operational size-transfer metric. Use states
\((T,[S])\): \(T\) is an unpointed old core and \([S]\) is an
automorphism orbit of a binary attachment word on its vertices.
Write the pointed child as \(T+v\).
Give cost zero to replacing the mark \(v\) by any old vertex \(w\):
delete \(w\) to read the new core, and retain its whole attachment word.
Give cost one to any single arc reversal, with the current mark kept.
Every zero component is exactly one unpointed child class. The
quotient metric is exactly the ordinary unlabeled arc-flip metric:
projection removes zero moves, and every unlabeled flip can be
realized on a representative, carrying its mark along and re-rooting
at zero cost when necessary. To count distinct children of \(T\),
count the zero components meeting the states with core \(T\).
The reverse incidence count of a child is the number of distinct
cores among its vertex-deletion cards. This separates re-rooting,
an actual edit, and passage between sizes.

There is also a numerical transfer that never constructs the full
child list. For an odd partition \(\pi\), set
\[
 e(\pi)=\sum_{d\in\pi}(d-1)/2+\sum_{i<j}\gcd(\pi_i,\pi_j),
 \qquad z_\pi=\prod_d d^{m_d}m_d!.
\]
A permutation with an even cycle reverses a diametrically opposite
arc after half a turn, so fixes no tournament. On odd cycles the
internal edge orbits have sizes indexed by the \((d-1)/2\)
unordered nonzero differences up to sign. Between cycles of lengths
\(d,e\) there are \(\gcd(d,e)\) edge orbits. Thus it fixes
\(2^{e(\pi)}\) tournaments. The classical Burnside sum weight is
\(2^{e(\pi)}/z_\pi\); additionally marking a fixed vertex gives
\(P_n\). Now mark one permutation cycle and one position in it,
rather than requiring the mark to be fixed. The exact recurrence is
\[
 nU_n=
 \sum_{\substack{1\le d\le n\\d\ {\rm odd}}}
 2^{(d-1)/2}
 \sum_{\substack{\pi\vdash n-d\\\pi\ {\rm odd}}}
 \frac{2^{e(\pi)}}{z_\pi}\prod_{b\in\pi}2^{\gcd(d,b)}.
\]
Indeed one can choose any of the \(n\) positions, and marking
one position in a \(d\)-cycle cancels its cycle-length denominator.
If several \(d\)-cycles are present, the choice of marked cycle
also cancels the appropriate multiplicity factor. Only the \(d=1\)
summand is \(P_n\); the others give the exact mass lost to a
fixed-vertex-only read. All inner lists have smaller sizes.

A second transfer is topological. Let \(M(n,k)\) count tournaments
with an unordered marked \(k\)-subset of vertices. For each unpointed
tournament, take the simplex on its vertices. The orbits of
nonempty faces are exactly its subset marks. The automorphism
group is odd: a nontrivial involution would swap an arc's endpoints.
Thus its action never reverses an oriented face; equivalently every
permutation cycle is odd. Averaging the signed nonempty face sum
over group elements gives \(1\) (a fixed subset is a union of cycles,
and each cycle has odd weight). Summing over tournaments:
\[
 U_n=\sum_{k=1}^n(-1)^{k-1}M(n,k).
\]
For even \(n\), this gives \(2U_n\) as the alternating sum over
proper, nonempty cuts alone. For odd \(n\), complementary cuts
cancel, so this particular read has a genuine parity blind spot.
A proper cut is computed by taking its two smaller tournaments
and their full binary seam matrix modulo their independent
relabelings. For internal permutation cycles of lengths \(a,b\)
there are exactly \(\gcd(a,b)\) independent seam bits. In small even
orders the proper-cut rows are \((12,16,12)\) at \(n=4\) and
\((296,704,928,704,296)\) at \(n=6\), giving 4 and 56.

## 2. The relative pants phase, and what Fermat orders retain

Use the [marked pants model](https://github.com/eliottcassidy2000/math/commit/812ba29cd0171c527da6653d0a38236765a830ca)
as a gluing test. Let the middle block be a tournament \(B\)
with group \(G\). Attach a left and a right singleton, given
distinct colors, fix their mutual arrow, and let each singleton
point to exactly one vertex of \(B\). Individual seam views only
know the two one-point orbits. The glued view is the diagonal orbit
of the *ordered pair* of target vertices. If the one-point
orbits are fixed with stabilizers \(H,K\), the missing data are
exactly the double cosets \(H\backslash G/K\): move the first
target to its representative and quotient the second by its stabilizer.
For a directed triangle all one-point views agree, while the relative
displacements \(0,1,2\) give three distinct gluings.

More generally a transitive automorphism group of prime
degree \(p\) is affine unless it is doubly transitive
([Burnside prime-degree theorem](https://arxiv.org/abs/math/0310200));
the latter is impossible for a tournament because an arc cannot
be carried to its reverse. In the affine description, write \(h\)
for the order of the multiplier subgroup. Translation sets the first
target to \(0\). The allowed multipliers act freely on the \(p-1\)
remaining offsets, giving exactly \(1+(p-1)/h\) glued views.
This puts the repo’s
[rigid-circulant Fermat-prime criterion](https://github.com/eliottcassidy2000/math/commit/e399906e950d179f6a618d2ef2ca902a78aeccf5)
into a marked phase test. At a Fermat prime \(p\), \(p-1\) is a
power of two and oddness forces \(h=1\), so all \(p\) phases survive
for every vertex-transitive middle block. If the odd part of
\(p-1\) is \(h_0>1\), take its multiplicative subgroup and choose
one of each pair of opposite cosets to be the forward differences.
This gives a vertex-transitive tournament with \(h=h_0\)
and collapsed phases. No assertion is made that the five known
Fermat primes are the only ones.

## 3. Roth on elliptic torsion, and an exact tournament read

Here Roth means the [three-term progression theorem](https://doi.org/10.1112/jlms/s1-28.1.104).
In a complex elliptic curve \(E\), choose a point of odd order \(m\).
Its cyclic subgroup carries the additive law of \(\mathbb Z/m\).
The three boundary loops on a pair of pants have product one;
in this abelian target the assignment
\((X,Z,-[2]Y)\) extends precisely when \(X+Z=[2]Y\).
In the cubic model this is the usual chord-tangent collinearity,
including intersection multiplicity.

For fixed \(Y\), the involution \(i_Y(X)=[2]Y-X\) has only the
fixed point \(Y\) on the odd-order subgroup. Let \(K_Y\) be its
permutation matrix compressed to a subset \(A\) (delete rows and
columns outside \(A\)). The determinant is
\[
 \det(I-tK_Y)=(1-t)^{1_A(Y)}(1-t^2)^{c_Y},
\]
where \(c_Y\) counts internal two-cycles. Basis vectors whose image
leaves \(A\) give zero blocks. When \(Y\in A\), exactly those
two-cycles are nontrivial progressions with midpoint \(Y\).
The ordinary fixed-point trace is blind to them.

There is a tournament read of the same counts. Use uniformly
random signs \(\varepsilon(d)\) on one representative of each
\(\{\pm d\}\), extending by \(\varepsilon(-d)=-\varepsilon(d)\);
orient \(x\to x+d\) when \(\varepsilon(d)=1\). Let \(T_3(A)\)
be the number of directed triangles induced by \(A\), and let
\(R(A)\) count nontrivial unordered endpoint pairs in \(A\)
with a specified midpoint in \(A\). Then
\[
 4\,{\bf E}T_3(A)-\binom{|A|}{3}=R(A).
\]
For a triple of distinct vertices take its successive differences
\(u,v,w\) around the triangle, so \(u+v+w=0\).
The directed-cycle indicator is
\((1+\varepsilon(u)\varepsilon(v)+\varepsilon(v)\varepsilon(w)
+\varepsilon(w)\varepsilon(u))/4\).
Opposite differences cannot occur in this triple. Two equal
differences are exactly one specified midpoint, so the mixed
averages count these midpoints, including the three possible
ones on a 3-torsion triple. Only pairwise orthogonality is needed: label the \(K=(m-1)/2\)
sign-pairs by distinct vectors in \(\mathbb F_2^r\) (zero allowed),
and sample signs using one uniform dot-product seed. At every
Fermat modulus \(K\) is a power of two, so exactly \(K\) seeds
suffice, and fewer cannot give \(K\) nonzero orthogonal columns. The triangle count itself is readable from the unmarked
outdegree histogram as \(\binom{|A|}{3}-\sum_x\binom{d^+(x)}2\).
One such histogram alone does not certify the expectation.

There is an exact Fermat constraint on any single orientation.
For an ordered centered progression with step \(d\), its triangle
is directed exactly when \(\varepsilon(2d)=-\varepsilon(d)\).
Take \(m=F_j=2^{2^j}+1\), even when composite, and \(L=2^j\).
For every nonzero \(d\), its additive order is an odd divisor of
\(m\), so its doubling orbit has length exactly \(2L\) and reaches
\(-d\) halfway. If \(j\ge1\), \(L\) is even: perfect alternation
through the first half would give the same sign at \(-d\), contrary
to skewness. At least one step per half fails, and exactly one
per half is attainable (choose a position for the defect and
alternate everywhere else). The optimal fraction is \(1-1/L\);
for \(j=0\) it is \(1\). Varying the defect position gives two
optimizers whose failures are disjoint, so together they detect every
progression. This arithmetic test works at unbounded Fermat moduli
without presuming new Fermat primes.

There is also a local Frobenius test. If a cyclic odd torsion
line over a finite field is stable under Frobenius, a choice
of generator reads its action as a unit \(\alpha\bmod m\).
A marked skew circulant orientation is invariant under that action
if and only if no multiplication orbit contains \(d\) and \(-d\).
Equivalently, \(\alpha\) has odd order modulo each prime divisor
of \(m\): an even order at \(p\) gives \(-1\) at halfway on the
elements of additive order \(p\); conversely the order stays odd
on lifting to odd prime powers. At a Fermat prime only
\(\alpha=1\) passes. At any Fermat modulus, doubling acts on
the marked sign tables with full orbit length \(2L\):
every proper period would imply invariance under \(2^L=-1\).
After forgetting the additive label it acts merely by
relabeling, so the unmarked class cannot see this obstruction.

### The forcing step: a density increment

The identities above reorganize the problem; the following proof
uses Roth’s classical Fourier density increment to force a
two-cycle. On \(I=[1,N]\subset G=\mathbb Z/(2N+1)\), write
\(B=1_A\), \(\delta=|A|/N\), \(f=B-\delta1_I\), \(M=2N+1\).
There is no wraparound for progressions with all points in \(I\).
The pants trilinear form is
\(\Lambda(F,G_0,H)=\mathbb E_{x,z} F(x)G_0((x+z)/2)H(z)\);
Fourier expansion gives
\(\sum_r\widehat F(r)\widehat G_0(-2r)\widehat H(r)\).
If \(A\) is progression-free then \(\Lambda(B,B,B)\le1/M\)
while \(\Lambda(1_I,1_I,1_I)\ge N^2/(2M^2)\ge1/18\)
by counting same-parity endpoint pairs.
Telescope the three substitutions \(B\mapsto\delta1_I\).
Each difference contributes at most \(\|\widehat f\|_\infty\),
by Parseval and Cauchy–Schwarz (doubling permutes frequencies).
When \(M\ge36\delta^{-3}\) this gives a coefficient of magnitude
at least \(\eta=\delta^3/108\). Its frequency is nonzero.

By Dirichlet choose \(1\le d\le Q=\lfloor\sqrt M\rfloor\) with
\(\|rd/M\|\le1/Q\). In each residue class modulo \(d\),
partition \(I\) into progression blocks of lengths in \([L,2L]\),
where \(L=\lfloor\eta Q/(16\pi)\rfloor\). This is possible for
large \(N\): every residue chain has length at least \(L\);
split into length \(L\) blocks and attach the final remainder.
The phase differs from its initial value by at most
\(2\pi(2L)/Q\le \eta/4\) in each block.
Approximating the Fourier coefficient by those constant phases
shows \(\sum_P|\sum_{x\in P} f(x)|\ge3\eta M/4\),
using \(|f|\le1\). Since \(\sum_x f(x)=0\), at least half that
mass is positive. Some block therefore has relative density at least
\(\delta+\eta/2\) (the block lengths sum to \(N\)).
Pull back along that progression. Its length grows without bound
as \(N\) does, uniformly for fixed starting density. Iterate; each
increment is bounded below by a positive constant depending on the
initial density, so for sufficiently large initial \(N\) the
procedure contradicts density at most one. This proves qualitative Roth
without claiming a new quantitative bound.

## 4. Next absolute-shtuka test

The finite construction distinguishes three reads which a geometric
bridge would have to respect: fixed vertices versus marked cycles;
the two individual seam orbits versus their relative orbit; and local
reflection fixed points versus two-cycle incidence. The existing
[level-11 marked elliptic test](https://github.com/eliottcassidy2000/math/commit/470cbc4c1fbfbfb423434305b197a026c1db4322)
also separates marginal traces from a relative trace plus an oriented
bracket, and records why bounded torsion depth misses integral
degeneration. A tractable next target is to transport the *relative*
torsion marking through an actual good-to-bad-reduction comparison
on a named curve, with the small Fermat moduli as tests and with
local integral data retained. None of the finite identities builds
an absolute shtuka or certifies Collatz descent.

## Replay

The first exact replay checks the marked-cycle transfer and independent
cut formula for sizes 2 through 9. The second exhausts 680 subsets
over four small odd cyclic groups and all skew circulant signs.

~~~javascript
const fact=n=>n<2?1n:BigInt(n)*fact(n-1);
function* odd(n,min=1){if(!n){yield [];return;}for(let d=min;d<=n;d+=2)for(const p of odd(n-d,d))yield [d,...p];}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function Z(p){let m=new Map(),r=1n;for(const d of p){m.set(d,1+(m.get(d)??0));r*=BigInt(d);}for(const v of m.values())r*=fact(v);return r;}
function E(p){let res=0;for(let j=0;j<p.length;j++){res+=(p[j]-1)/2;for(let i=0;i<j;i++)res+=gcd(p[i],p[j]);}return res;}
function cross(p,q){let r=0;for(const u of p)for(const v of q)r+=gcd(u,v);return r;}
function M(n,k){let sum=0n;for(const p of odd(k))for(const q of odd(n-k))sum+=(fact(k)/Z(p))*(fact(n-k)/Z(q))*(1n<<BigInt(E(p)+E(q)+cross(p,q)));return sum/(fact(k)*fact(n-k));}
function row(n){let U=0n,P=0n,C=0n;for(const p of odd(n)){const w=(fact(n)/Z(p))*(1n<<BigInt(E(p)));U+=w;P+=w*BigInt(p.filter(x=>x===1).length);}
 U/=fact(n);P/=fact(n);
 for(let d=1;d<=n;d+=2)for(const p of odd(n-d))C+=(fact(n)/Z(p))*(1n<<BigInt(E(p)+(d-1)/2+cross([d],p)));C/=fact(n);
 if(C!==BigInt(n)*U||M(n,1)!==P)throw Error("cycle/pointing disagreement");
 const cuts=Array.from({length:n-1},(_,i)=>M(n,i+1));
 if((n%2===0?2n*U:0n)!==cuts.reduce((a,x,i)=>i%2?a-x:a+x,0n))throw Error("proper cuts");
 return [n,String(U),String(P),String(BigInt(n)*U-P),cuts.map(String)];
}
for(let n=2;n<=9;n++)console.log(row(n));
let checks=0;for(const m of [3,5,7,9]){
 const reps=(m-1)/2, sig=(x,w)=>{x=(x+m)%m;return x<=reps?(w>>(x-1)&1?1:-1):-(w>>(m-x-1)&1?1:-1);};
 for(let mask=0;mask<1<<m;mask++){
  const A=Array.from({length:m},(_,i)=>i).filter(i=>mask>>i&1);
  let sum=0,ap=0,n3=0;
  for(let a=0;a<A.length;a++)for(let b=0;b<a;b++)for(let c=0;c<b;c++){
   const [x,y,z]=[A[a],A[b],A[c]];n3++;for(const [v,u,w] of [[x,y,z],[y,x,z],[z,x,y]])if((u+w-2*v+2*m)%m===0)ap++;
   for(let w=0;w<1<<reps;w++){const u=sig(y-x,w),v=sig(z-y,w),t=sig(x-z,w);if(u===v&&v===t)sum++;}
  }
  if(4*sum!==(n3+ap)*(1<<reps))throw Error("AP identity");checks++;
 }
}
console.log({checks});
~~~
