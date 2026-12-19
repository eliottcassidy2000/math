# Asymmetric pendant boxes: a rotation gives the unique least correction

This extends [Weil's symmetric bracket](https://github.com/eliottcassidy2000/math/blob/6e518def59b69e2930626cacda41c0d8992aa9cd/research/weil-bicyclic-pendant-any-even-positivity-overhead.md) and [Gauss's one-box semigroup test](https://github.com/eliottcassidy2000/math/blob/6826d1f829b572e09da3a9993e477fd221f794ff/research/gauss-bicyclic-reset-smoothing-exact-semigroup.md). All labels here are on vertices, and an edge's modulus is the product of its labels.

## Theorem

Let p,q,a,b be positive integers with p,q>1. Put L=pq, g=gcd(a,b), D=a+b−g. Require L>3 max(a,b)+2p+2D. Use K4 minus an edge as core, with labels A=L−a and B=L+b on the degree-two vertices and labels R,S>2L+D on the other two. Attach R–p–q. Assume all six vertex labels are pairwise coprime. Write [n]=1+z+…+z^(n−1). The minimum correction degree is **p−1+D**, and its only minimizer up to positive scale is

    H=[p](1+z^g+z^(2g)+…+z^D).

In particular, the sparse symmetric two-start correction can become a dense staircase when the offsets are unequal, and odd excess above the forced box correction can occur.

## Proof

Let Q be the core root polynomial, and P=Q[p]_(z^R)[q]_(z^p) the attached root polynomial; subscripts mean substitution. Using the root formula in the semigroup test,

    P= F/[p],     F=[p]_(z^R)(1−z^L)Q/(1−z).

Thus F agrees with 1 below A and with (1−z^L)(1+z^A+z^B) through degree L+D, since only the single denominator factors of the two degree-two vertices can contribute in that range. In particular, no squares or mixed products of those first terms contribute.

Suppose PH is coefficientwise nonnegative and deg H≤p−1+D. Discard an overall initial shift and normalize so H(0)>0. The formal coefficients of H/[p], after degree deg H, are p-periodic with sum zero per period: this follows from (1−z)H/(1−z^p), whose numerator coefficients sum to zero. A complete such period lies below A, where the coefficients coincide with those of PH. So the periodic tail vanishes, H=[p]G, and G is a nonnegative polynomial supported in [0,D] with G(0)>0.

For each j in this support, the coefficient of PH at L+j gives

    G(j+a)+G(j−b) ≥ G(j).

Therefore every occupied point has an outgoing move +a or −b to another occupied point. A finite nonempty support must contain a directed cycle; each move advances by a modulo a+b. Such a cycle meets at least (a+b)/g distinct residues in a single class modulo g. Hence its span is at least D, and degree less than D is impossible. At degree D each support point must lead to a cycle in its own residue class modulo g. Only class zero has room for a cycle within [0,D]. The cycle then fills all multiples of g there. Within that support exactly one move is possible from each j. The inequalities around the cycle force all coefficients equal.

For attainment use the associated rotation permutation f(j)=j+a if j+a≤D and f(j)=j−b otherwise. The interval picture is exact: intervals starting at j and ending just before j+L have the same coverage as intervals starting at f(j) and ending just before j+L, since the start multisets and end multisets coincide and every proposed length is positive. The latter lengths are A and B. By the core semigroup test Q[A] and Q[B] have nonnegative coefficients. Multiplying the interval identity by Q and by the nonnegative [p]_(z^R) proves that PH is nonnegative.

The best orientation still pays A−1: a spanning unicycle in the core requires exactly one discarded edge, and one can discard a core edge incident to A. A rooted orientation can retain both pendant edges at no added charge by directing them toward the core in the outdegree-one convention. At least one excess charge at a core label is inevitable. Hence for fixed offsets and p, letting L grow gives an unbounded separation whenever the coprimality requirements can be met.

## Odd example and standalone replay

Take p=3, q=32, a=1, b=5, R=211, S=223. The labels are pairwise coprime. More generally, q can be any sufficiently large power of two, with R,S chosen as above: gcd(L−1,L+5) divides 6 and is 1, and both numbers are coprime to 3q. The unique minimum overhead is 7, versus orientation overhead 94 for the displayed instance. These are polynomial-degree counts; the span of a nonzero support is its degree after removing its initial shift. This is a finite phase-reset theorem, not a statement about when an automorphism tower stabilizes.

```js
const p=3,q=32,a=1,b=5,L=p*q,R=211,S=223;
const v=[L-a,L+b,R,S], edges=[[0,2],[0,3],[1,2],[1,3],[2,3]];
const deg=v.map((_,i)=>edges.filter(e=>e.includes(i)).length);
const N=1+edges.reduce((s,[i,j])=>s+v[i]*v[j],0)-v.reduce((s,x,i)=>s+x*(deg[i]-1),0)+R*(p-1)+p*(q-1);
const F=Array(N+8).fill(0);F[0]=1;
const term=(d)=>{for(let i=F.length-1;i>=d;i--)F[i]-=F[i-d];};
const div=(d)=>{for(let i=d;i<F.length;i++)F[i]+=F[i-d];};
term(1);
for(const [i,j] of edges)term(v[i]*v[j]);
for(let i=0;i<4;i++)for(let j=1;j<deg[i];j++)div(v[i]);
term(R*p);div(R);term(p*q);div(p);
if(F[N]!==1||F.slice(N+1).some(Boolean))throw Error("degree");
const h=[1,2,3,3,3,3,2,1];
const out=Array.from(F,(_,i)=>h.reduce((r,c,j)=>r+c*(F[i-j]||0),0));
if(out.some(i=>i<0)||out.at(-1)!==1)throw Error("positivity");
console.log({degree:N,resetDegree:N+7,orientationDegree:N+v[0]-1});
```
