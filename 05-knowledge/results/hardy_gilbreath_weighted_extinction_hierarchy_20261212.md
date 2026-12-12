# Exact site-cost hierarchy for Pascal extinction

Fix a ternary zero run with $n$ sites bracketed by ones, and put a nonnegative cost $w_i$ on making site $i$ available for height-two marks. The [passive extinction code](./hardy_gilbreath_extinction_generalized_weights_and_support_dimension_20261212.md) $C(n,t)$ is the span of the first $t$ binary Pascal columns. The exact cheapest set supporting $r$ independent patterns that all vanish by time $t$, for **every rank**, is computable in $O(n^2)$ arithmetic operations with $O$n$$ live table entries. Arbitrary site costs and lengths are allowed. No optimal nesting is needed; even the unweighted hierarchy [need not nest](./hardy_gilbreath_nondyadic_nested_support_counterexample_20261212.md).

## The one-bit interface

Write $D(n,t,S)$ for the dimension supported inside the available sites $S$. Track a two-entry interface at each current coordinate: an availability bit $u$, and a table of minimum price indexed by dimension credit $k$ already earned inside the disjoint cluster of original sites behind that coordinate. Initially those tables are cost 0 for $(u,k)=(0,0)$ and $w_i$ for $(1,0)$. Other entries are infinite.

At a nonterminal level of length $n'=P+s$, where $P$ is the largest power of two strictly below $n'$, pair position $i$ with $P+i$ for $0\le i<s$. The exact fixed-support dimension recursion gives the following rules:

| Current cutoff | Availability sent forward | Credit added | Unpaired coordinate |
| --- | --- | --- | --- |
| $t'\le P$ | $u\wedge v$ | 0 | Send its bit forward |
| $t'>P$ | $u\vee v$ | $u\wedge v$ | Retire it and credit its bit |

For each pair use min-plus convolution over the two paid credits, adding the displayed credit. Continue on $(P,t')$ in the first case and $(s,t'-P)$ in the second. Retired coordinates merge into one terminal table by min-plus convolution. At $t'=0$ retire every remaining coordinate without credit; at $t'=n'$ credit each available coordinate once.

Why this is exact: in the first case the code ties the paired bits together, so their shared bit is free only if both sites are available. In the second case the pair is ($a_i,a_i+b_i$). With neither site available, $b_i=0$; with just one site available, $a_i$ is fixed by $b_i$; with both sites available, $a_i$ is independently free. Thus the parent needs only the one bit of availability and the rank already credited, regardless of which underlying sites earned it. Descendant site clusters are disjoint, so combining local optima is valid. The final table prices **exact** supported dimension; suffix minima give the desired **at least** $r$ optimum, because every dimension-$r$ subspace lies in some supported space of dimension at least $r$, and every such space contains one. Saving minimizing transitions restores a witnessing support.

Every paid merge is between disjoint sets of leaves. If their sizes are $a,b\ge1$, the convolution costs $O((a+1)(b+1))=O(ab)$; charge each leaf pair at its unique first merge, including merges in the terminal table. Unary transitions cost at most $O(n\log(n+1))$ overall, since the active length at least halves every two levels and there are at most $n$ total live entries up to a constant factor. The working tables therefore use $O$n$$ live entries. Alternatively, replace min-plus by the counting semiring to keep the support-size/disappearable-dimension distribution; the same interface works, though the cost complexity above is specifically for price optimization.

Weighting the earlier monomial-union formula is not valid in general: already $C(2,2)=\mathbb F_2^2$ can use site 0 alone, but neither single Pascal column has that support. With costs ($1,10$), the rank-one optimum is 1, not the cheapest column cost 10.

## Exact replay

The following returns exact-dimension prices. Comparing against literal support enumeration and Gaussian elimination on the complement passed 832 complete hierarchies (1,703,936 tested supports, $1\le n\le13$, eight deterministic cost arrays per length).

```js
function solve(w,t){
 const n=w.length; let a=w.map((c,i)=>[[0],[c]]), b=[0];
 const conv=(x,y)=>{let z=[];for(let i=0;i<x.length;i++)for(let j=0;j<y.length;j++){const v=x[i]+y[j];if(v<(z[i+j]??Infinity))z[i+j]=v}return z};
 const add=(dst,src,sh=0)=>{for(let i=0;i<src.length;i++)if(src[i]<(dst[i+sh]??Infinity))dst[i+sh]=src[i]};
 const merge=(x,y,hi)=>{let z=[[],[]];for(let u=0;u<2;u++)for(let v=0;v<2;v++)add(z[hi?u|v:u&v],conv(x[u],y[v]),hi?(u&v):0);return z};
 const finish=(x,credit)=>{let z=[];add(z,x[0]);add(z,x[1],credit);b=conv(b,z)};
 while(t>0&&t<a.length){let P=1;while(2*P<a.length)P*=2;let s=a.length-P;const hi=t>P;
 let next=a.slice(0,hi?s:P);
 for(let i=0;i<s;i++)next[i]=merge(a[i],a[i+P],hi);
 if(hi){for(let i=s;i<P;i++)finish(a[i],1);t-=P}
 a=next;
 }
 for(const x of a)finish(x,t>0?1:0);
 return Array.from({length:b.length},(_,i)=>b[i]??Infinity);
}
```

This computes passive extinction after the ternary reduction, not timed deletions and not a proof of binary entry for prime gaps.
