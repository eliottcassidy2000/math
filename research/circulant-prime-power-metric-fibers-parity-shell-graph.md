# The complete cyclic simplex metric fiber at every odd prime power

The [one-packet test](https://github.com/eliottcassidy2000/math/blob/77a9b3a3b2bbb4a101e1fde333176e3c36fbab29/research/circulant-tournament-single-packet-reversal-exact-prime-power-census.md) and [prime-cube census](https://github.com/eliottcassidy2000/math/blob/a7bd8ca4ed21c3035fe4ac301634b1c908043f4c/research/circulant-tournament-prime-cube-exact-simplex-metric-fibers.md) ask which cyclotomic Fourier sign choices preserve the unit arrows. At every odd prime power the answer is exactly the connected components of a graph on packet indices. A legal simultaneous flip is always a reversal of named valuation shells. Some shells genuinely have to reverse together. The argument uses parity to recover the positions of the flips, reminiscent of the archive's [prime-residue / Pascal pulse distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/prime-residue-or-pascal-pulse.md), but there is no assertion about prime gaps or Mondrian packing.

## Recover the changed arrows modulo two

Let n=p^e, p odd, and let f:Z/n→{0,±1} be odd, with f(0)=0 and all other values signs. The signed cyclic chart has labelled simplex metric determined by its signed comparison matrix squared, as in the [metric theorem](https://github.com/eliottcassidy2000/math/blob/4d4698222610e6ce35fce7481c81f806a3ac7833/research/circulant-tournament-simplex-metric-rigidity-prime-and-prime-square.md). On each nonzero Fourier frequency, equality of the squares leaves the choice ± on its eigenvalue. These choices are constant on the primitive cyclotomic packets by Galois conjugacy. The averaging projection E_i keeps the residue class modulo p^i and averages within it. Write P_i=E_i−E_(i−1) for packet i, 1≤i≤e. Because f is odd, E_0 f=0.

For a candidate set S of reversed packets let h=Σ_(i∈S)P_i f, so the candidate new chart is f−2h. To remain a sign chart precisely h(x)∈{0,f(x)} is required for each x. In particular h is integral. Reduce the averages modulo two (all their denominators are powers of odd p). Since f≡1+δ_0 modulo two and E_iδ_0≡1_{p^i divides x}, we have

    P_i f mod 2 = 1_{v_p(x)=i−1}.

Consequently a legal h is not an arbitrary function: it equals f on exactly the union of valuation shells indexed by S, and zero elsewhere. No other set of physical arrows can implement that Fourier mask.

## The graph and all its fibers

Write f_j for the restriction of f to shell v_p(x)=j−1, extended by zero. For i<j, P_i f_j=0 because the centered bucket contains the whole shell with total zero. For i≥j, P_i f_j is supported on that same shell: at i=j the parent term is zero, and past it both averages are within the shell. In particular, P_j f_j is nonzero because every occupied child bucket has odd size and all its entries are signs.

Join levels i>j iff P_i f_j is nonzero. This is a deterministic test on child-bucket sums, with named shells. By disjoint shell supports,

    Σ_(i∈S) P_i f = Σ_(j∈S) f_j
    iff each edge ij has i∈S exactly when j∈S.

Indeed on shell j the right side uses either all its projections or none, and the constituent projections are mutually orthogonal. Thus legal packet masks are exactly the unions of graph components. If the graph has b components the complete metric fiber has **2^b labelled charts**. The graph itself stays the same throughout a fiber: it only records whether certain projections of f_j are zero, and a legal flip negates some entire f_j. One raw cyclic sign per component distinguishes every member (one less if a simultaneous converse is identified).

Every partition of the e levels occurs as this component partition. In each block take its least level j. On a representative of each negation-paired nonzero residue class of shell j modulo p^j, let f_j be a product of independent nonconstant ±1 functions of the higher digits at the levels i∈block other than j. Each digit function has nonzero mean since p is odd. Extend oddly on the paired classes. This gives a nonzero increment at precisely the requested higher levels and at j itself, connecting j to the rest of its block. On all other shells use a sign constant on each paired residue class modulo p^j, so they introduce no further edges. In particular at p=3,e=4, choose blocks {1,3} and {2,4}. Neither single-packet flip is legal, but flipping 1 and 3 jointly is legal, and so is flipping 2 and 4 jointly. The four masks, using bit i−1 for packet i, are 0,5,10,15.

## Exact census by partition inversion

For a proposed partition π, count charts whose graph components **refine** π. On shell j and one of the (p−1)/2 positive/negative pairs of residue classes modulo p^j, the full p-ary subtree can use increments only at those deeper levels in the same π-block as j. Starting from the leaf polynomial 1+z counting plus entries, an allowed parent step takes the pth power of the child polynomial. A forbidden parent step forces all p child counts to agree, replacing Σ c_r z^r by Σ c_r^p z^(pr). Use the levels in decreasing order. Evaluate at 1, raise to (p−1)/2, and multiply over j. Subtract the chart counts of all proper finer partitions to get the exact component-partition count. Divide each such count by 2^b to get its number of labelled metric fibers.

At size 27 this gives the known 3,960 / 66 / 1 fibers with 2 / 4 / 8 charts. At size 81 the full census is:

| Charts in one fiber | Number of fibers |
|---:|---:|
| 2 | 549,651,313,296 |
| 4 | 52,171,308 |
| 8 | 39,492 |
| 16 | 1 |

These are labelled cyclic charts, not isomorphism types. The whole classification is for a cyclic tournament's simplex metric; it does not force a Mondrian seam.

## Census replay

~~~js
function census(p,e){
 const all=[];function pgen(a,max){if(a.length===e){all.push(a);return;}for(let i=0;i<=max+1;i++)pgen([...a,i],Math.max(i,max));}pgen([0],0);
 all.sort((a,b)=>Math.max(...b)-Math.max(...a));
 const cv=(a,b)=>{let c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c;};
 const refined=(a,b)=>a.every((x,i)=>a.every((y,j)=>x!==y||b[i]===b[j]));
 const done=[], hist={};
 for(const q of all){let Z=1n;for(let j=0;j<e;j++){let P=[1n,1n];for(let k=e-1;k>j;k--){if(q[k]===q[j]){let T=[1n];for(let r=0;r<p;r++)T=cv(T,P);P=T;}else{let T=Array((P.length-1)*p+1).fill(0n);P.forEach((x,i)=>T[p*i]=x**BigInt(p));P=T;}}
 Z*=P.reduce((s,x)=>s+x,0n)**BigInt((p-1)/2);}
 const charts=Z-done.filter(x=>refined(x.q,q)).reduce((s,x)=>s+x.charts,0n);const f=2n**BigInt(Math.max(...q)+1);
 if(charts%f)throw Error("fiber");done.push({q,charts});hist[f]=(hist[f]??0n)+charts/f;}
 const sum=Object.entries(hist).reduce((s,[f,x])=>s+BigInt(f)*x,0n);if(sum!==2n**BigInt((p**e-1)/2))throw Error("total");
 return Object.fromEntries(Object.entries(hist).map(([k,v])=>[k,String(v)]));
}
console.log(census(3,3),census(3,4));
~~~
