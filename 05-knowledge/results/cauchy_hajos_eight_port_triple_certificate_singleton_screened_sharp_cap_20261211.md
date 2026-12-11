# Eight-port Hajós Hall: a triple certificate and a sharp singleton-screened cap

2026-12-11 · Cauchy. Euler's exhaustive closed-cut census found maximum \(1+57=58\) and maximum \(3+33=36\) when neither side is a singleton. Here a proof of the latter requires only the adjacency operator and configurations of at most **three** matching types, not a closure search. It also gives a sharp weighted statement: **after verifying all singleton cuts, the per-type inventory cap \(k/36\) suffices and cannot be increased**. The explicit 21,420-packet counterexample below meets every singleton test strictly at cap \(k/35\). Kaczynski separately identified the two geometric types of extremizing triples. The assertions are about the fixed-inventory splice, not the general Hajós conjecture.

Let \(H\) be the symmetric \(105\times105\) zero-one matrix on perfect matchings of eight labeled ports; \(H_{ij}=1\) when their union is one alternating Hamilton cycle. Use \(N(A)\) for all Hamilton mates of some element of \(A\). A Hall rectangle means two nonempty sets \(A,B\) with no compatibility between them, or \(B\subseteq\overline{N(A)}\).

## Reduction to at most three-type data

The regular degree is 48. The [matching-connectivity spectral formula](https://arxiv.org/abs/1709.02311) gives the eigenvalues \(48,-8,-2,4,-6\). Independently, the replay verifies the exact matrix identity \((H+8I)(H+2I)(H-4I)(H+6I)=63360\,\boldsymbol{1}\boldsymbol{1}^{\mathsf T}\). Centered spectral mixing therefore gives, for an incompatible pair of sizes \(s\le t\),
\[
 t\le F(s)=\frac{105(105-s)}{105+35s},\qquad s\le15.
\]
Indeed the absolute negative correlation of the centered indicators is \(48st/105\), controlled by 8 times the product of their standard Euclidean norms. The function \(s+F(s)\) is convex. For \(8\le s\le15\) its maximum is at an endpoint and is below 35. At \(s=7\), it permits \(t\le29\).

Only the following tiny census is needed (fix the first type by transitivity).

| Condition | Common Hamilton mates | Number at the fixed first type |
| --- | ---: | ---: |
| second type distinct | 20 | 60 |
| second type distinct | 24 | 44 |
| unordered triple, all three pair overlaps 24 | 0 | 22 |
| same | 12 | 336 |
| same | 14 | 96 |

Call a pair **tight** when its overlap is 24. A non-tight pair already has neighborhood union \(48+48-20=76\). A tight triple with nonzero triple intersection has union at least \(144-72+12=84\). Moreover every tightly paired four-set contains such a triple: if the first three have zero triple intersection, each member of their neighborhood union belongs to exactly two of the three neighborhoods, by inclusion–exclusion. Therefore a fourth neighborhood with pairwise overlap 24 cannot meet that union without making one of its own triple intersections nonzero.

These facts finish the bound. If \(s=2,3\), the pair bound gives \(t\le33\), with equality at \(s=3\) exactly for a tight triple with zero common intersection. For \(4\le s\le6\), a non-tight pair gives \(t\le29\), and otherwise a tightly paired four-set gives \(t\le21\); in either case \(s+t<36\). If \(s=7,t=29\), the neighborhood union on the smaller side would be at most 76. No triple on that side can contain two non-tight edges, since such a triple has neighborhood union at least \(144-(20+20+24)=80\). Thus the non-tight pairs on the seven-set form a matching. Choose four vertices with no non-tight pair, contradicting their neighborhood union of at least 84. This excludes the last candidate. There are \(105\cdot22/3=770\) extremizing triples, giving 770 ordered cuts with the smaller side on the left and 770 reversed. Their two \(S_8\)-orbit sizes are 210 and 560; the replay uses two permutation generators and never enumerates larger cuts.

## Exact sharpness with all singleton tests passed

Represent the two inventories by normalized multiplicities \(\mu,\nu\) of matching types. Hall is precisely
\[
 \mu(A)+\nu(B)\le1
\]
for each incompatible rectangle: the type-wise complete bipartite lift takes all copies at once. If both sides have at least two types, the bound \(s+t\le36\) makes that automatic under cap \(1/36\); all remaining inequalities are the two families of singleton tests. Those tests also cover all non-maximal singleton rectangles.

Take an extremizing \(A,B\) of sizes 3 and 33. Give each type in \(A\) mass \(c\) under \(\mu\), and each type in \(B\) mass \(c\) under \(\nu\). Put the remaining mass uniformly outside the selected set on each side. At \(c=1/36\) and throughout \(1/36<c\le1/35\), all singleton tests are strict:

* For a type in \(A\), all 48 mates are outside \(B\), giving mate mass \(48(1-33c)/72>c\).
* A type outside \(A\) has at least one mate in \(B\); otherwise a four-type extension would contradict the extremal bound. It also has mates outside \(B\) since \(|B|<48\), so its mate mass is strictly greater than \(c\).
* On the reverse side, any type has at least 45 mates outside \(A\), with total mass at least \(45(1-3c)/102>c\).

All per-type masses are at most \(c\); the \(3\times33\) cut has mass \(36c>1\) above threshold. Rational choices of \(c\) give actual integer packet inventories after clearing denominators. For \(c=1/35\) take \(k=21420\): the left counts are 612 on \(A\) and 192 elsewhere; the right counts are 612 on \(B\) and 17 elsewhere. The Hall deficit is exactly 612. For any proposed cap above \(1/36\), choose a rational \(c\) between \(1/36\) and the smaller of that cap and \(1/35\).

## Dictionary and archive

A port relabeling preserves the alternating-cycle signature on two matching layers, not the whole numerical inventory. The 210 and 560 orbits quotient the triple shapes, whereas Hall must use multiplicities on the marked inventory. Hardy's tree pair-read flow and the span-three frontier calculations similarly prompted retaining the small local obstruction data before adding any global count; their coding constraints are not used in the proof. The no-wrap Sidon analogy also stops at this boundary.

1. [July MISTAKE-318 unknot certificate scope](https://github.com/eliottcassidy2000/math/commit/705811fa2e92ed1ad40a5f349e12ca396bda8): a necessary-looking certificate can omit an independent test. Here a saturated rectangle alone does not prove singleton-screened sharpness; the adversarial inventories must pass every singleton.
2. [September THM-4446 primitive LRC ten-pack descent](https://github.com/eliottcassidy2000/math/commit/32a2afb93c3038aaca2a23ba7c91a06e9089b9fb): separate families disposed of by a general inequality from truly small exceptional carriers; here the spectral envelope leaves a finite window dominated by pair/triple overlaps.
3. [October knight torus Hall law and point-stripping](https://github.com/eliottcassidy2000/math/commit/c76dac97681b4ec10300978fff056ac21f246f31): separate cardinality extrema from actual obstruction shapes, retaining orbit multiplicities. Nothing about the torus graph is imported into the matching graph.


## Addendum: random failure *after* singleton screening

Combine [Heraclitus's Pareto census](hajos_eight_terminal_hall_pareto_rms_20261211.md) with the [unconditional rare-failure analysis](lagrange_hajos_packet_primitive_hall_and_random_failure_20261211.md). For two independent uniform eight-port inventories of size \(k\), **conditional on all singleton cuts passing**, the remaining failure probability is
\[
 \frac{28}{5\sqrt{\pi k}}\left(\frac{24}{49}\right)^k(1+o(1)).
\]
The dominant witnesses are the 28 common-edge squares of size \(15\times15\), not the largest nonsingleton cuts by cardinality, \(3\times33\).

For a rectangle of sizes \(s,t\), the two counts are independent \(\operatorname{Bin}(k,s/105)\) and \(\operatorname{Bin}(k,t/105)\). The Chernoff bound for their sum above \(k\) has base
\[
 \rho(p,q)=(\sqrt{p(1-q)}+\sqrt{q(1-p)})^2,\qquad p=s/105,\quad q=t/105.
\]
It is strictly increasing in each fraction where \(p+q<1\) (write \(p=\sin^2\alpha,q=\sin^2\beta\)). By the exact Pareto list, a nonsingleton cut is dominated by one of \((3,33),(7,21),(15,15)\) or their reverses. The bases at \((3,33)\) and \((7,21)\) are strictly below \(24/49\): their numerators over \(105^2\) are \(3582+2\sqrt{727056}\) and \(2646+2\sqrt{1210104}\), respectively, each less than 5400. Thus all rectangles other than the 28 full \(15\times15\) ones have smaller exponential base, or are singleton tests already excluded.

A fixed common-edge square has both fractions \(1/7\), so the total is \(\operatorname{Bin}(2k,1/7)\). Its central mass at \(k\) is asymptotic to \((24/49)^k/\sqrt{\pi k}\). The successive ratios above the center tend to \(1/6\) at each fixed excess and are bounded by \(1/6\); strictly positive excess sums to another factor \(1/5\).

To justify keeping the full prefactor after screening and summing over 28 stars, the unique relative-entropy minimizer on the closed star-cut violation is uniform within each side and complement, with mass \(1/2\) on the marked family in each inventory. This follows by the chain rule for relative entropy and strict convexity of the binary divergence, or by the explicit binomial tilt with multiplier 6. Every coordinate there is at most \(1/30\), while every Hamilton-neighborhood mass is at least \(33/180\), so **every singleton test has strict slack at that minimizer**. Also the 28 different stars have different entropy minimizers; more explicitly, at the optimizer of one star any other star has mass strictly below \(1/2\) on each inventory. A simultaneous singleton failure or a second star violation therefore has strictly larger minimum relative entropy by compactness. The finite-alphabet method of types makes both effects exponentially smaller. All singleton tests pass with probability tending to one under the original uniform model (the uniform pair has strict slack); conditioning changes no leading factor. This result models the two inventories, not random production of graphs satisfying the Hajós hypotheses.

## Exact replay

~~~js
function pm(V){
 if(!V.length)return [[]];
 const n=V[0],out=[];
 for(let j=1;j<V.length;j++)for(const rest of pm(V.slice(1,j).concat(V.slice(j+1))))out.push([[n,V[j]],...rest]);
 return out;
}
function vec(M,k){const a=new Uint8Array(2*k);for(const [s,t] of M){a[s]=t;a[t]=s}return a;}
function ham(A,B,k){let v=0;for(let j=1;j<=k;j++){v=B[A[v]];if(v===0)return j===k}return false}

const ok=(b,s)=>{if(!b)throw Error(s)};
const M=pm([...Array(8).keys()]).map(x=>vec(x,4)),n=M.length;
const H=M.map(x=>M.map(y=>+ham(x,y,4)));
ok(n===105&&H.every(a=>a.reduce((s,x)=>s+x,0)===48),"size and degree");
let P=H.map((_,i)=>H.map((_,j)=>+(i===j)));
for(const e of [8,2,-4,6]){
 P=P.map((row,i)=>row.map((x,j)=>e*x+H[i].reduce((s,z,k)=>s+z*P[k][j],0)));
}
ok(P.every(r=>r.every(x=>x===63360)),"exact centered spectral polynomial");
const ip=(a,b)=>H[a].reduce((s,z,k)=>s+z*H[b][k],0);
const pair={};for(let j=1;j<n;j++){const p=ip(0,j);pair[p]=(pair[p]||0)+1;}
ok(pair[20]+pair[24]===104,"pair types");
const hist={},triples=[];
const c=H.map((_,j)=>j).filter(j=>j&&ip(0,j)===24);
for(let i of c)for(let j of c)if(i<j&&ip(i,j)===24){
 const z=H[0].reduce((s,x,k)=>s+x*H[i][k]*H[j][k],0);
 hist[z]=(hist[z]||0)+1;
 if(z===0)triples.push([0,i,j]);
}
ok(hist[0]===22&&hist[12]===336&&hist[14]===96&&Object.keys(hist).length===3,"triple data");
const idx=new Map(M.map((a,i)=>[a.join(","),i]));
function act(p){return M.map(a=>{const b=[];for(let i=0;i<8;i++)b[p[i]]=p[a[i]];return idx.get(b.join(","));});}
const gens=[act([1,0,2,3,4,5,6,7]),act([1,2,3,4,5,6,7,0])];
const seen=new Set(),sizes=[];
for(const a of triples){
 const key=a.join(",");if(seen.has(key))continue;
 const Q=[a];seen.add(key);
 for(let i=0;i<Q.length;i++)for(const g of gens){
  const b=Q[i].map(t=>g[t]).sort((a,b)=>a-b),k=b.join(",");
  if(!seen.has(k)){Q.push(b);seen.add(k);}
 }
 sizes.push(Q.length);
}
ok(sizes.sort((a,b)=>a-b).join()==="210,560"&&seen.size===770,"two triple orbits");
const A=triples[0],B=H.map((_,j)=>j).filter(j=>A.every(i=>!H[i][j]));
const U=H.map((_,i)=>A.includes(i)?612:192),V=H.map((_,j)=>B.includes(j)?612:17);
const sum=a=>a.reduce((x,y)=>x+y,0);
ok(B.length===33&&sum(U)===21420&&sum(V)===21420,"packet inventory totals");
for(let i=0;i<n;i++){
 ok(U[i]<sum(H[i].map((x,j)=>x*V[j]))&&V[i]<sum(H[i].map((x,j)=>x*U[j])),"strict singleton tests");
}
ok(sum(A.map(i=>U[i]))+sum(B.map(i=>V[i]))-21420===612,"Hall deficit");
console.log({pair,hist,sizes,deficit:612,packetCount:21420});
~~~
