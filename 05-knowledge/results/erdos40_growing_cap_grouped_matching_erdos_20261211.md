---
status: PROVED
scope: Order of the adaptive multiplicity threshold in a square-root random host; not a solution to unrestricted Erdős 40
date: 2026-12-11
---

# Retaining square-root density requires a growing sum cap

Write \(r_A(s)=|\{(x,y)\in A^2:x\le y,\ x+y=s\}|\).
Let \(U\) be either the independent \(N^{-1/2}\)-host in \([N]\), or
a uniformly random \(\lfloor\sqrt N\rfloor\)-subset of \([N]\).
For every fixed \(0<\rho<1\), with high probability
\[
 \min_{\substack{A\subset U\\ |A|\ge\rho |U|}}\ \max_s r_A(s)
    =\Theta_\rho\!\left(\frac{\log N}{\log\log N}\right).
\]
The lower bound holds simultaneously for every adaptive choice.
There is also an infinite version: for the independent host
\(p_n=\min(1,c_0/\sqrt n)\), \(c_0>0\), and for the dependent
host that chooses exactly one uniform point independently from each
\([j^2,(j+1)^2)\), almost surely, for every sufficiently large \(X\),
\[
 \min_{\substack{A\subset U\cap[1,X]\\ |A|\ge\rho |U\cap[1,X]|}}
       \ \max_{s\le 2X}r_A(s)
    =\Theta_{\rho,c_0}\!\left(\frac{\log X}{\log\log X}\right).
\]
The upper limsup constant is at most one in all four models; a
matching leading constant for adaptively thinned sets is not proved.

The fixed-cap barrier [on main](https://github.com/eliottcassidy2000/math/commit/ce8e8d1782e7f40cd8f381162e0dbad98f78ef13)
allowed constants depending on the cap. Here the key is to split each
sum matching into equal-sized groups before taking forbidden unions.
This permits a polynomial-uniform container bound and also tolerates
dependent hosts. It addresses a host model, not the unrestricted
problem [Erdős #40](https://www.erdosproblems.com/40).

## A uniform container estimate

Set \(k=g+1\), \(r=2k\), and \(a=(k-1)/(2k-1)\). Uniformly for
\(2\le k\le\log N\), all \(B_2[k-1]\) sets in \([N]\) fit in a
deterministic family of at most
\(\exp(O(k^5N^a(\log N)^2))\) sets of size at most \(N^{2a}\).
Constants here and below are absolute unless noted.

Let \(V\subseteq[N]\), \(m=|V|>N^{2a}\), and
\(q=\lfloor m^2/(16N)\rfloor\). We may assume \(N\) large so that
\(q\ge k\) and \(q\ge m^2/(32N)\). For each sum \(s\), partition
its distinct-element pairs in \(V\) (a matching) into groups of
\(q\) pairs, discarding fewer than \(q\) pairs at that sum. Let
\(H\) consist of unions of \(k\) pairs from one group. Every
\(2k\)-vertex edge determines its sum, and hence its matching
and group, uniquely. At least \(\binom m2-2Nq\ge m^2/8\) pairs
survive, so \(e(H)/m\ge (m/(8q))\binom qk\).

For a specified \(j\)-set \(L\), only one group per participating
sum can cover it: the group containing the partner pair of its first
vertex. At most \(m\) sums can participate. If \(L\) covers both
ends of an equal-sum pair, that sum is one of at most \(\binom j2\)
values. At any participating sum with \(t\) full pairs inside \(L\),
the group must include exactly \(j-t\) prescribed pairs in the
chosen \(k\)-tuple. For \(l\) prescribed pairs the fraction of choices
is \((k)_l/(q)_l\le (k/q)^l\), with zero when \(l>k\).
Thus
\[
 \frac{\Delta_1(H)}{e(H)/m}\le 8k,\qquad
 \frac{\Delta_j(H)}{e(H)/m}
 \le 8\left[\frac{k^j}{q^{j-1}}
  + \binom j2\frac{k^{\lceil j/2\rceil}}{m q^{\lceil j/2\rceil-1}}\right],
 \quad 2\le j\le 2k. \tag{1}
\]
In the second term we use \(t\le\lfloor j/2\rfloor\).
For \(B=N^a/m\), the right-hand side for \(j\ge2\) is at most
\((C k B)^{j-1}\) with an absolute \(C\). Indeed \(qB\ge
N^{3a-1}/32\); for \(k\ge3\) this is at least \(k/32\) eventually
uniformly over the stated range, and \(k=2\) costs only a constant.
For \(j=2h\), \(m q^{h-1} B^{2h-1}\ge
32^{-(h-1)} N^{(k-h)/(2k-1)}\). For \(j=2h+1\),
\(m q^h B^{2h}\ge32^{-h}mN^{-h/(2k-1)}\ge32^{-h}\).
Now use \(\lceil j/2\rceil\le j-1\) and absorb \(\binom j2\)
into an absolute constant to the power \(j-1\).

Use Theorem C of [Campos and Samotij](https://arxiv.org/abs/2408.06617):
with \(K>r\), the condition
\(\Delta_j(H)\le K(\tau/(32Kr^2))^{j-1}e(H)/m\) for
all \(1\le j\le r\) gives containers of size at most
\((1-1/(2K))m\), each specified by a fingerprint with at most
\(\tau m\) vertices. Take \(K=16k\) and
\(\tau=32Kr^2 C k N^a/m=O(k^4N^a/m)<1\).
Every \(B_2[k-1]\) set is independent in each such \(H\).
Form a fresh \(H\) inside each nonterminal container. After
\(O(k\log N)\) levels the sizes are at most \(N^{2a}\).
Each level uses at most
\(\exp(O(k^4N^a\log N))\) fingerprints at each node, using the
elementary count on the original universe. Multiplying gives
the claimed family size.

## Adaptive pruning and dependent hosts

Suppose the finite host satisfies, for every finite \(F\subseteq[N]\),
\[
 \Pr(F\subseteq U)\le (D/\sqrt N)^{|F|}, \tag{2}
\]
where \(D\) is constant. For any fixed terminal container \(V\) and
integer \(t>0\), counting its \(t\)-subsets gives
\(\Pr(|V\cap U|\ge t)\le(eD|V|/(t\sqrt N))^t\).
Since \(N^{2a-1/2}\le N^a\), the container count then yields, except
with probability \(\exp(-\Omega(N^a))\),
\[
 \max\{|A|:A\subseteq U,\ \max_s r_A(s)\le k-1\}
   \ll_D k^5(\log N)^2N^{1/2-1/(4k-2)} . \tag{3}
\]
This is simply a union bound: it does not assume the selected subset
is independent of \(U\), nor even that \(U\) is a product measure.
Fixed-size uniform sampling satisfies (2) by the falling-factorial
inclusion probability formula. At \(k\le
(1/100)\log N/\log\log N\), the bound in (3) is \(o(\sqrt N)\)
uniformly (indeed the power loss is at least \((\log N)^{-25}\)
and the prefactor is \(O((\log N)^7)\)). Both finite hosts have
size \((1+o(1))\sqrt N\) with high probability.

In the infinite models, for each finite \(F\),
\(\Pr(F\subseteq U)\le\prod_{n\in F}D/\sqrt n\).
This follows from independence in the first model. In the second,
two points in one square block have joint inclusion probability zero;
otherwise probabilities multiply, and \(1/(2j+1)\le1/\sqrt n\) in
block \(j\). Both hosts have size \(\asymp\sqrt X\) eventually almost
surely, by dyadic concentration and monotonicity for the independent
case, and by exact block counts for the second. Apply (3) on all
dyadic shells (shift each to an interval starting at one) and all
\(k\le\log N\) by summability. For a prefix \(X\), discard shells
of scale below \(X^{1/2}\) (their total host size is \(O(X^{1/4})\),
allowing a factor two at the boundary). On each surviving shell of
scale \(N\le X\), use a common cap \(g=k-1\) with
\(k=\lfloor(\log X)/(300\log\log X)\rfloor\). For all these shells
\(k\le(\log N)/(100\log\log N)\) eventually. Their bounds sum to
\(o(\sqrt X)\), since \(\log N\asymp\log X\) and the square-root
scales sum geometrically. Any positive fraction therefore exceeds
that cap, even if the subset is chosen using information past \(X\).

## Upper cap by keeping the whole host

For each sum \(s\), its distinct-element representations use disjoint
pairs. Under joint inclusion domination by product weights \(w_x\),
the chance of \(k\) distinct pairs is at most
\((\sum_{x<s-x} w_xw_{s-x})^k/k!\). The sum is \(O_D(1)\)
using \(w_x=D/\sqrt N\) in the finite case, or
\(w_x=D/\sqrt{x}\) in the infinite case (split at \(s/2\) and sum
\(x^{-1/2}\)). There is at most one additional diagonal. Take
\(k=\lceil(1+\epsilon)\log N/\log\log N\rceil\), and union
over sums up to \(2N\). The failure probability is
\(N^{-\epsilon+o(1)}\). In the infinite case this is summable at
dyadic scales, and monotonicity extends to all intermediate prefixes
without changing the leading constant. Since this works for every
fixed \(\epsilon>0\), the full host suffices for the claimed upper
bound in all four models.

## Exact degree-ledger replay

This checks group-edge uniqueness, the exact degree formula, and the
two codegree classes across 192 small grouped instances. It checks
322,588 prescribed sets and 6,473 edges. Group sizes are chosen by hand
for these small instances; the asymptotic proof sets their size above.

~~~javascript
const choose=(n,k)=>{if(k<0||k>n)return 0;let b=1;for(let i=1;i<=k;i++)b=b*(n-i+1)/i;return Math.round(b);};
let trials=0, queried=0,edges=0,maxBy=[0,0,0];
let z=923417;const rng=()=>{z=(Math.imul(z,1664525)+1013904223)>>>0;return z;};
for(let t=0;t<64;t++){
 const N=14, A=Array.from({length:N},(_,i)=>i+1).filter(i=>rng()%7!==0),m=A.length;
 const bank=new Map();
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){const s=A[i]+A[j];if(!bank.has(s))bank.set(s,[]);bank.get(s).push((1<<i)|(1<<j));}
 for(const [q,k] of [[2,2],[3,2],[4,3]]) {
  const Q=[],E=new Set(); for(const [s,P] of bank)for(let b=0;b+q<=P.length;b+=q) {
   const G=P.slice(b,b+q);Q.push([s,G,G.reduce((x,y)=>x|y,0)]);
   for(let f=0;f<1<<q;f++){
    let u=0,l=0;for(let i=0;i<q;i++)if(f>>i&1){u|=G[i];l++;}
    if(l===k){if(E.has(u))throw Error("duplicate endpoint set");E.add(u);}
   }
  }
  if(E.size!==Q.length*choose(q,k))throw Error("edge count");
  const D=new Uint16Array(1<<m);for(const u of E)for(let f=u;f>0;f=(f-1)&u)D[f]++;
  for(let f=1;f<1<<m;f++){
   let j=0;for(let x=f;x;x&=x-1)j++; if(j>2*k)continue;
   let total=0, plain=0,full=0,hits=0;
   for(const [,G,u] of Q)if((u&f)===f) {
    let l=0,p=0;for(const v of G)if(v&f){l++;if((v&f)===v)p++;}
    if(l!==j-p)throw Error("occupied slots");
    const weight=choose(q-l,k-l);total+=weight;hits++;
    if(p===0)plain+=weight;else full+=weight;
   }
   if(total!==D[f]||hits>m||plain>m*choose(q-j,k-j)||full>choose(j,2)*choose(q-Math.ceil(j/2),k-Math.ceil(j/2)))throw Error("degree ledger");
   queried++;
  }
  edges+=E.size;trials++;
 }
}
console.log({trials,queried,edges});
~~~
