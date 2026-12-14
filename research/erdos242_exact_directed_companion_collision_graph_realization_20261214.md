# Every directed coprimality subgraph occurs exactly among genuine companion rows

[Euler’s simultaneous worst-case bank](https://github.com/eliottcassidy2000/abstract-structures/commit/7f554503c2b58e3c895ef2046f54f7148a0f2bc8) realizes every coprime-pair collision at once. The construction has a stronger control property: **one can choose exactly which directed coprime-pair collisions occur, and their multiplicities**, with no extra collision inside any preassigned finite exponent box. The collision construction itself, and infinitely many actual prime inputs carrying its named rows, are unconditional.

## The exact realization theorem

Let D be a finite set of positive integers d≡3 mod 4. Prescribe a nonnegative integer m(u,v) for each ordered pair of distinct addresses. Require gcd(u,v)=1 when m(u,v)>0, and require m(u,v)≥1 if v=2u+1 (this baseline collision is forced by setting all auxiliary exponents to zero). These are the only restrictions. One can find pairwise-coprime composite auxiliary atoms, all 1 mod 4 and coprime to D, such that in the named lists
```
L = { d·product B_i^j_i : d in D, 0≤j_i≤e_i },
R = { 2w+1 : w in L }
```
there are exactly m(u,v) collisions from companion label u to direct label v, and no others. All e_i≥1 may be fixed arbitrarily in advance. All atoms can be made larger than any fixed bound, and their prime factors can avoid any fixed finite set. For a bank of *prime* atoms rather than composite atoms, the same assertion follows under Dickson, with the same finite avoidance proof.

The raw cross-list collision graph is a matching: the two lists are each injective before identifying their numerical residuals. It is the projection to the visible d-labels that realizes an arbitrary directed subgraph. Taking the visible addresses to be distinct primes 3 mod 4 in one sufficiently large dyadic interval avoids every baseline collision and realizes any directed graph without loops; in particular every tournament occurs, with no spurious reverse arcs.

## Two new atoms, exactly one new collision

Suppose the old bank is fixed and finite. To insert just one copy of the edge u→v, use the positive affine Bézout progression for
```
v C′−2u C=1,       C≡C′≡1 mod 4 .
```
As in [the universal graph construction](https://github.com/eliottcassidy2000/abstract-structures/commit/01d2295a9b7614de002056e2660987a20c9b0c23), excluding primes of all previous atoms and of D removes at most two classes at each odd testing prime, and one of the two linear forms is automatically a unit when its slope vanishes. Force compositeness at two distinct fresh primes if desired. This leaves an infinite arithmetic progression of admissible parameter values and the two new atoms are themselves coprime.

An unintended collision must have the form
```
V C^i C′^j − 2U C^k C′^l = 1
```
for addresses U,V in the *old* direct-product list and exponents within the two fixed new bounds. Since an atom dividing both terms would divide 1, each new atom is used on at most one side. Regard the equation as a polynomial in C and substitute C′=(2u C+1)/v.

- No new atom means an old collision, already accounted for.
- One new atom or two on the same side gives a nonconstant polynomial, hence finitely many forbidden C.
- One on each side has unequal degrees unless their positive exponents agree. At common exponent n≥2, the expanded term (2u C+1)^n has a nonzero C^(n−1) coefficient, so is not a polynomial identity.
- At exponent one, the reverse direction has constant term −2U/v, not 1. The forward direction has constant V/v and slope 2uV/v−2U. It is identically 1 exactly when U=u and V=v. Unique factorization then says no old auxiliary atom occurs on either side.

A finite union of exceptional C can be discarded from the admissible progression. Thus the new pair creates **only** its prescribed collision. Start from the forced baseline collisions and add the prescribed multiplicities beyond them. For prime atoms, do not impose compositeness: the two original linear forms are admissible globally (at odd primes at most two roots, or one form is automatically a unit; at 2 both are odd). Dickson yields infinitely many prime pairs, so the same finite exceptional set can be avoided. None of this claims a single choice of atoms works for unbounded exponent boxes.

## Real prime inputs without a least-residual restriction

For the finite bank just built, let M be the odd lcm of all named products. There are unconditionally infinitely many primes P≡1 mod 8, P≡−1 mod M by Dirichlet. Every product lies in N=(P+1)/2, and the [two companion identities](https://github.com/eliottcassidy2000/abstract-structures/commit/727758a17595b8146a4138d166b9b4e646d7393c) give genuine decompositions. For the hard progression P≡1 mod 840 choose the visible addresses and auxiliary factors coprime to 105 and apply the same CRT. Thus a collision is a real shared smallest denominator on these input primes. Its two decompositions are different for sufficiently large P: the largest denominators are respectively P·X(P+1)/w′ for the direct row and PX for the companion row, where w′=2w+1 and X=(P+w′)/4. They cannot coincide when P+1>w′.

There are exactly \(2|D|\prod_i(e_i+1)-\sum_{u,v}m(u,v)\) distinct smallest denominators in the named lists. We do not exclude other representations of those primes, and we do not prescribe the least successful residual in this unconditional paragraph.

Archive moves: [collision-jet interpolation](https://github.com/eliottcassidy2000/math/commit/6186bb5767bccd441cac5915d58c13419a2ad10d) suggested separating exceptional evaluations from polynomial identities; [marked Petersen incidence](https://github.com/eliottcassidy2000/math/commit/3045171b739768a3e9cd3fc0a458baf153bea0e6) suggested retaining the partner label rather than an unordered count; the [cubic Collatz phase lift](https://github.com/eliottcassidy2000/math/commit/ada9ef8e0a60eb15b505579b3f9e8885b419d1dd) distinguishes an exact local address from an unmarked numerical read.

**Literal non-complete example.** At visible addresses \((19,23,31)\), take composite atoms \((8789,14521,10573,15689)\), each to depth one. The only cross-collisions are \(23\cdot14521=2\cdot19\cdot8789+1\) and \(31\cdot15689=2\cdot23\cdot10573+1\). In particular the path has neither a transitive shortcut nor a reverse arc. All four atoms and the three visible primes are pairwise coprime and avoid 105. The following check runs on 48 addresses.

```js
const D=[19n,23n,31n], B=[8789n,14521n,10573n,15689n];
const L=D.flatMap((d,i)=>Array.from({length:16},(_,m)=>[B.reduce((x,b,k)=>((m>>k)&1)?x*b:x,d),i,m]));
const M=new Map(L.map(([d,i,m])=>[d,[i,m]]));
const E=L.flatMap(([d,i,m])=>M.has(2n*d+1n)?[[i,...M.get(2n*d+1n),m]]:[]);
if(JSON.stringify(E)!=="[[0,1,2,1],[1,2,8,4]]")throw Error("unexpected arcs");
```
