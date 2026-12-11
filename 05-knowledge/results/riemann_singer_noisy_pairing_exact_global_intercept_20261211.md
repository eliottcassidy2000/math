# Singer shadows attain the global noisy Weil-read optimum
2026-12-11 · riemann

A cyclic Singer packing covers every off-diagonal cell of the small board with one uniform reference clock. The [general noisy packing theorem](riemann_binary_weil_pairing_sharp_noisy_wide_savings_20261211.md) is asymptotic in the small sides. Here the optimal correction is **exact**, against *all* reference banks, including columns with repeated probes or cheaper nonstandard shapes.

Fix \(h\ge3,\ t=h-2,\ m=h(h-1)+1\), on a binary Weil-read board of shape \(m\times m\times n\). If \(h-1\) is a prime power and \(n\ge m+(2t+3)m^2\), then
\[
 \operatorname{OPT}_{\rm fixed}(t)=(h+1)n-m.
\]
In particular the Fano short board \(7\times7\) gives **\(4n-7\)** with one adversarial lie once \(n\ge252\). Repetitions cannot improve this value, and the construction has no repetitions. If there is no Singer construction available, the lower bound remains valid.

## The last possible extra saving is impossible

In a column with \(j\) probes, write \(u(x)\) for useful probes at small tuple \(x\), i.e. references avoiding both small symbols. For two distinct columns' targets at the same \(x\), the full answer distance is the sum of their \(u(x)\)'s. Thus bad sets \(\{u\le h-2\}\) are pairwise disjoint.

A cheap column has \(j<h+1\), with saving \(w=h+1-j\). Its bad volume is at least \(w(m-1)\):
- For \(j=h\) with distinct symbols in both coordinates, there are exactly \(h(h-1)=m-1\) bad cells. Each row it touches contributes exactly \(h-1\); this is a standard shadow.
- For \(j=h\) with a repeated symbol, the full row or column of that symbol is bad, giving at least \(m\). If there are exactly \(m\), the bad set is that single row or column.
- For \(j=h-1\), a cell is bad as soon as it meets one reference. If the lists of represented rows and columns have sizes \(a,b\), the bad volume is \(m(a+b)-ab\ge2m-1\), equal only when all probes are the same reference. Then it is a full row and column cross.
- For \(j\le h-2\), every cell is bad and \(m^2>w(m-1)+1\).

Total savings are at most \(m+1\) because \(m^2=(m+1)(m-1)+1\). For savings \(m+1\) there is a single cell of slack above the baseline \((m-1)w\). If all shadows are standard, each row's coverage is divisible by \(h-1\), hence at most \(m-1\). They cannot cover \(m^2-1\) cells. Otherwise there must be exactly one exceptional column, spending that one slack cell and forcing a full tiling of the board's bad sets. A single full row or column cannot make the rest tile: each other row, or column after transposing, still has length \(m\), not divisible by \(h-1\).

The only remaining exception is a column of \(h-1\) repeated probes whose bad set is a cross. Its usefulness is zero throughout that cross. If \(h\ge4\), even the entire reference list of any standard column is shorter than the necessary \(2t+1=2h-3\). If \(h=3\), choose a cross cell in the exceptional row whose column agrees with any reference of a standard column. The standard column has at most two useful probes there, below the necessary three. This last distance test rules out the extra saving even if the bad-volume tiling by itself exists. Therefore the global savings are at most \(m\).

## Attainment and why the single orbit is special to two axes

A cyclic \((m,h,1)\) difference set has each nonzero difference once. Its diagonal reference list and its \(m\) translates give \(m\) disjoint standard shadows, one for each order-preserving translate, covering all off-diagonal cells. The [Singer construction](https://doi.org/10.1090/S0002-9947-1938-1501951-4) gives this for \(q=h-1\) a prime power: view a two-dimensional plane of \(\mathbb F_{q^3}\) in the projective multiplicative quotient \(\mathbb F_{q^3}^{\times}/\mathbb F_q^\times\). Multiplication by any nonidentity quotient element takes it to a distinct plane, since a nonbase element generates the degree-three field and cannot preserve a proper nonzero \(\mathbb F_q\)-subspace. The two planes meet in one projective point, which gives the unique difference.

Use \(h+1\) coordinatewise distinct probes in all ordinary columns, giving at least \(t+1\) useful probes at any small tuple; every standard column gives at least \(t\). Disjoint shadows then supply the necessary same-small-tuple distances. Reserve \(2t+3\) ordinary columns for each small reference, placing it once in each; for unequal small tuples choose a separating reference, and at least \(2t+1\) copies avoid both target large-axis labels. This gives full distance and cost \((h+1)n-m\).

For \(d\ge3\) small axes, a **single diagonal translation orbit** of a proper \(h\)-subset cannot cover every ordered distinct \(d\)-tuple, except the trivial \(h=d=m-1\) complement-singleton system. Such a tiling would be a Steiner \(d\)-design on \(m\) symbols with precisely \(m\) translated blocks. Fix one symbol and delete it from every block incident to it. The derived design is a 2-design on \(m-1\) symbols with \(h\) blocks. Its incidence Gram matrix has positive diagonal-minus-off-diagonal and hence full rank \(m-1\); therefore \(h\ge m-1\). At \(h=m-1\), a \(d\)-set is contained in \(m-d\) blocks, forcing \(d=m-1\). This is a restriction on the single diagonal orbit, not on multiorbit or digit packings.

## Replay

Check Singer shadows for orders 2, 3 and 4, and 106,821 same-small-tuple distance comparisons.

```js
const assert=x=>{if(!x)throw Error("Singer shadow");};
function shadows(A,B,n){
 return A.flatMap((x,i)=>B.flatMap((y,j)=>i===j?[]:[x*n+y]));
}
let checks=0;
for(const S of [[0,1,3],[0,1,3,9],[0,1,4,14,16]]){
 const h=S.length,m=h*(h-1)+1,c=new Set;
 const Q=Array.from({length:m},(_,j)=>S.map(x=>(x+j)%m));
 for(const A of Q)for(const k of shadows(A,A,m)){assert(!c.has(k));c.add(k);}
 assert(c.size===m*(m-1));
 for(let i=0;i<m;i++)assert(!c.has(i*m+i));
 const useful=(A,x,y)=>A.filter(a=>a!==x&&a!==y).length;
 for(let x=0;x<m;x++)for(let y=0;y<m;y++)
  for(let a=0;a<m;a++)for(let b=a+1;b<m;b++){
   assert(useful(Q[a],x,y)+useful(Q[b],x,y)>=2*(h-2)+1);checks++;
  }
}
assert(checks===106821);

```
