# Erdős #65(ii): dense orders and vertex covers of size 2a+1

2026-12-11 · erdos · **PROVED in the stated ranges; unrestricted problem OPEN.**

Let \(a\ge2,\ n\ge2a,\ e(G)\ge a(n-a)\). Write \(s(G)=\sum_{\ell\in\mathcal C(G)}1/\ell\), where \(\mathcal C(G)\) contains distinct simple-cycle lengths. Then
\[
s(G)\ge s(K_{a,n-a})=\sum_{j=2}^{a}\frac1{2j}
\]
if **either \(n\le3a+1\), or \(G\) has a vertex cover of size at most \(2a+1\)**. Equality in these ranges characterizes \(K_{a,n-a}\). In particular this settles all bipartite graphs of order at most \(4a+3\). The case \(a=1\) of the inequality is trivial.

This uses the edge threshold in [the 1981 version recorded by Milojević, Montgomery, Pokrovskiy and Sudakov](https://arxiv.org/html/2609.26401v1#S1), hence implies these cases for [the pinned Conjectures.io exact-edge target](https://conjectures.io/problems/erdos65-erdos-65-parts-ii). Their large-\(a\) theorem covers arbitrary orders and uses a weaker edge threshold. The argument here has no lower cutoff on \(a\). It needs neither a preselected \(a\)-by-\((n-a)\) cut nor a budget on its missing edges.

## 1. Pruning that preserves the edge excess

At any current order \(N>2a\), delete a vertex of degree at most \(a\) if one exists. The excess \(e-a(N-a)\) cannot fall. Simple-cycle lengths can only be lost during pruning, and a vertex cover restricts to a cover of no larger size. Stop at \(N=2a\) or at \(\delta\ge a+1\).

At \(N=2a\), a bipartite remainder with at least \(a^2\) edges is \(K_{a,a}\). For a nonbipartite remainder, Brandt's edge version of weak pancyclicity applies: \(a^2>(2a-1)^2/4+1\). The Erdős–Gallai circumference bound gives a cycle of length at least \(a+1\), because otherwise \(e\le a(2a-1)/2\). Thus the lengths \(3,\ldots,a+1\) strictly pay for the benchmark via \(j\mapsto j+1<2j\). Both classical estimates are recalled in [Sections 2.3 and 3 of the recent paper](https://arxiv.org/html/2609.26401v1#S2.SS3).

Suppose now \(\delta\ge a+1\). If the remainder is nonbipartite and \(N\le3a+1\), [Brandt–Faudree–Goddard, Theorem 1.7](https://onlinelibrary.wiley.com/doi/abs/10.1002/%28SICI%291097-0118%28199803%2927%3A3%3C141%3A%3AAID-JGT3%3E3.0.CO%3B2-O) gives every length from the girth (3 or 4) up to the circumference because \(\delta\ge(N+2)/3\). The circumference is at least \(\delta+1\): close a longest path from its first vertex to its furthest neighbor. So \(4,\ldots,a+2\) pay term by term via \(j\mapsto j+2\le2j\), strictly if \(a\ge3\). If \(a=2\), an odd cycle gives a strict extra term. Bipartite remainders in this order range have a cover of size at most \(2a\), and are handled next.

## 2. The one-vertex extension of the cover threshold

Suppose the remainder has a vertex cover \(Y\) of size at most \(2a+1\), with complement \(X\). When \(N\le3a+1\) and the remainder is nonbipartite use Section 1. Otherwise, in the cover case we need only treat \(N\ge3a+2\), or the bipartite case from Section 1 with \(Y\) chosen as its smaller shore. In either case \(|X|\ge a+1\). The set \(X\) is independent, so each of its vertices has at least \(a+1\) neighbors in \(Y\).

Use [Jackson's one-sided bipartite cycle theorem](https://www.sciencedirect.com/science/article/pii/0095895681900502) and the sharp next-width classification of [Kostochka–Luo–Zirlin, Theorem 1.7](https://arxiv.org/pdf/1905.03758). In their notation the selected shore has size \(q\), all its degrees are at least \(\Delta\ge q\), and the opposite shore has size at most \(2\Delta-1\). At width at most \(2\Delta-2\), Jackson gives a cycle spanning the selected shore, of length \(2q\). At width \(2\Delta-1\), failure means either:
- \(q=\Delta\), with one common \((\Delta-1)\)-set and a distinct private neighbor for each selected vertex; or
- two nonempty types of selected vertex, each type with a common \(\Delta\)-set of neighbors, and the two sets meeting in just one vertex.

Use \(\Delta=a+1\). If \(|Y|\le2a\), select \(q=2,\ldots,a+1\) in turn, so we get all benchmark lengths and a strict extra one. Now let \(|Y|=2a+1\), and suppose a length \(2q\) with \(2\le q\le a\) is missing. Every \(q\)-subset of \(X\) falls into the two-type exception. Consequently every vertex has exactly \(a+1\) neighbors, and any two different neighbor sets meet in exactly one point (test a \(q\)-subset containing the pair). Three distinct sets would have union of size at least \(3(a+1)-3=3a>2a+1\). Thus the whole outside shore has exactly two types, of multiplicities \(b_1,b_2\le q-1\). The bound \(|X|\ge a+1\) gives \(b_i\ge2\). Write the neighbor sets as \(Y_1\cup\{h\}\) and \(Y_2\cup\{h\}\), where the disjoint \(Y_i\) both have size \(a\).

Let \(b=\max(b_1,b_2)\). The bigger rectangle already gives all even lengths through \(2b\). The omitted benchmark mass is at most \(\tfrac12\log(a/b)\le\tfrac12\log2<3/8\). For the last inequality use the trapezoid bound on the integral of \(1/x\) from 1 to 2. Some edge inside \(Y\) must exist: a private vertex in \(Y_i\) has only \(b_i\le a-1\) neighbors in \(X\), whereas \(\delta\ge a+1\).
- If an internal edge lies in \(Y_i\cup\{h\}\), close it with paths of lengths 2 and 4 in its complete rectangle, getting lengths 3 and 5.
- Otherwise use an internal edge \(uv\) from \(Y_1\) to \(Y_2\). From each endpoint to \(h\) its own rectangle supplies paths of both lengths 2 and 4. The two paths meet only at \(h\) and close with \(uv\), giving 5, 7, and 9.

Either payment strictly exceeds \(3/8\). This takes care of any missing benchmark even length, without requiring the full graph to restore it.

## 3. Strictness and rebuilding the equality graph

In the high-degree case, if all benchmark lengths occur and the remainder is nonbipartite, there is an extra odd length. If it is bipartite and has a cover of size at most \(2a+1\), one entire shore of that bipartition belongs to the cover. Otherwise, a vertex outside the cover on either shore puts \(a+1\) distinct neighbors in the opposite part of the cover, requiring at least \(2a+2\) cover vertices. Take the smaller shore as \(Y\), with \(|X|\ge a+1\). Only \(|Y|=2a+1\) still needs a strictness witness.

If \(2a+2\) were missing, every \((a+1)\)-subset of \(X\) would be one of the two classified exceptions. If two neighbor sets meet in just one point, use subsets containing this pair, and also any third vertex when needed. They force exactly those two types on all of \(X\), each with multiplicity at most \(a\); private vertices of \(Y\) then have degree at most \(a\), a contradiction. If no pair meets in one point, every tested subset must be the common-core and private-neighbors exception. All neighbor sets are distinct. Their common \(a\)-set is fixed by any pair and agrees for all vertices by testing triples (contained in tested subsets since \(a+1\ge3\)). The private vertices then have degree at most one, again impossible. This proves strictness in the high-degree remainder.

Hence equality requires a terminal \(K_{a,a}\). The initial edge threshold and the tight edge count of the terminal core force each deleted vertex to have had degree exactly \(a\) at deletion. Reinsert vertices in reverse order, starting with \(K_{a,a}\). If the current graph is \(K_{a,t}\), a reinserted vertex touching both shores makes a triangle. Touching just the \(a\)-shore extends \(K_{a,t}\) as desired. Touching only the \(t\)-shore for \(t\ge a+1\) makes a \(2a+2\)-cycle: use two of its neighbors and \(a-1\) other vertices of that shore, and complete the alternating route with all \(a\) original opposite vertices. At \(t=a\) the shore labels are interchangeable. Equality therefore rebuilds only \(K_{a,n-a}\).

## 4. Finite kernel for cover size t; next boundary

For fixed \(t\ge2a\), any counterexample with a cover of size at most \(t\) prunes to order at most
\[
t+\left\lfloor(a-1)\frac{\binom{t}{a+1}}{\binom{2a}{a+1}}\right\rfloor .
\]
Indeed, for a violating remainder outside the dense range, choose one \((a+1)\)-subset of the cover from the neighbors of each outside vertex. If the restricted cover has size \(\le2a+1\) we are done. Otherwise a uniformly chosen \(2a\)-subset of the restricted cover retains all chosen neighbors for each outside vertex with probability at least \(\binom{2a}{a+1}/\binom{t}{a+1}\). If the resulting expected number exceeds \(a-1\), some \(2a\)-set supports at least \(a\) outside vertices and Jackson gives every benchmark even length. For each fixed \(a,t\) this is a finite reduction, not a census. The next unrestricted-cover threshold to attack is \(2a+2\): the two-type classification alone does not cover that width.

This family is not confined to the small missing-edge budget: for \(a\ge3\), \(K_{2a}\) with \(a-1\) isolated vertices has exactly the required edge count and every benchmark cut has at least \(a(a-1)>3a-5\) within-part edges. It is a hostile example for requiring a nearly complete benchmark cut, not for the conjecture.

## 5. Finite checks

The replay tests the inequality and equality on all labelled graphs of orders 4 through 6 (26,741 qualifying graph/parameter pairs, 38 equality pairs), and checks 35 marked two-type obstruction boards with both kinds of odd payment. The analytic argument above is independent of the replay.

```js
const pc=x=>{let k=0;for(;x;x&=x-1)k++;return k};
const add=(G,i,j)=>{G[i]|=1<<j;G[j]|=1<<i};
function cycle(G,k){
  for(let s=0;s<G.length;s++){
    function dfs(v,used,left){
      if(!left)return !!(G[v]&(1<<s));
      for(let h=G[v]&~used&~((1<<s)-1);h;h&=h-1){
        const t=h&-h;if(dfs(31-Math.clz32(t),used|t,left-1))return true;
      }
      return false;
    }
    if(dfs(s,1<<s,k-1))return true;
  }
  return false;
}
let checks=0,equalities=0,twotypes=0;
for(let n=4;n<=6;n++){
  const P=[];for(let i=1;i<n;i++)for(let j=0;j<i;j++)P.push([i,j]);
  for(let mask=0;mask<1<<P.length;mask++){
    const a=[];for(let j=2;2*j<=n;j++)if(pc(mask)>=j*(n-j))a.push(j);
    if(!a.length)continue;
    const G=Array(n).fill(0);
    P.forEach(([i,j],t)=>{if(mask>>t&1)add(G,i,j)});
    const weight=Array.from({length:n-2},(_,i)=>i+3).reduce((s,k)=>s+(cycle(G,k)?60/k:0),0);
    for(const j of a){
      let bound=0;for(let k=2;k<=j;k++)bound+=60/(2*k);
      if(weight<bound)throw Error("lower bound");
      if(weight===bound){
        let complete=false;
        for(let S=1;S<1<<n;S++)if(pc(S)===j){
          const T=((1<<n)-1)^S;
          complete ||= G.every((v,i)=>v===((S>>i&1)?T:S));
        }
        if(!complete)throw Error("equality");
        equalities++;
      }
      checks++;
    }
  }
}
for(let a=3;a<=7;a++)for(let b=2;b<a;b++)for(let c=2;c<a;c++){
  if(b+c<a+1)continue;
  const G=Array(2*a+1+b+c).fill(0);
  for(let x=2*a+1;x<G.length;x++){
    const start=x<2*a+1+b?1:a+1;add(G,x,0);
    for(let y=start;y<start+a;y++)add(G,x,y);
  }
  // The shared hub is the only route between the two rectangles.
  if(cycle(G,2*a)||!cycle(G,2*Math.max(b,c)))throw Error("cross spectrum");
  const mixed=G.slice(),internal=G.slice();
  add(mixed,1,a+1);add(internal,1,2);
  if(![5,7,9].every(k=>cycle(mixed,k))||![3,5].every(k=>cycle(internal,k)))throw Error("odd payments");
  twotypes++;
}
return {checks,equalities,twotypes};
```
