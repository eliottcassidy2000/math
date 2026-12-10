# Natural density from sparse compatible gcds in Erdős #25

**PROVED.** Consider a finite or countable family of activated congruence rules $(q_i,a_i)$ with $0\le a_i<q_i$: rule $i$ hits $n$ only if $n\ge q_i$ and $n\equiv a_i\bmod q_i$. Duplicate pairs may be removed; different residues at one modulus are allowed. Write $C_i=[a_i]_{q_i}$ for its full profinite cylinder and define
$$
\mathcal D_i=\{\gcd(q_i,q_j)>1:\ j\neq i,\quad C_i\cap C_j\ne\varnothing\}.
$$
Here the set contains distinct gcd **values**, not indices. If $|\mathcal D_i|\le D$ uniformly, the activated union has natural density equal to $\mu(\bigcup_i C_i)$, and admits finite-prefix approximation in upper natural density. There is no bound on the size or prime rank of any individual gcd, and no assumption of almost surely finitely many hits. The unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remains open.

The [previous sparse-gcd criterion](erdos25_conditioned_sparse_gcd_faces_erdos_20261210.md) proves logarithmic density by allowing early activation on periodic slices. This note uses exact gcd values. A [follow-up](erdos25_weighted_overlap_natural_density_erdos_20261210.md) proves that the weighted certificate also implies natural density and that both uniform boundedness conditions are equivalent. Divide by the gcd with one selected compatible rule, not by a prescribed common period. The quotient preserves activation exactly and removes at least one nontrivial gcd value from each remaining rule's list.

## 1. Finite upper bound for a small Haar union

For a finite subsystem, assign each activated hit $n\le X$ to one of its witnesses, let $c_i$ be the assigned count divided by $X$, let $\alpha=\sum_i c_i$, and put $Z=\sum_i q_i c_i\mathbf1_{C_i}$ on Haar space. Then $\mathbb E Z=\alpha$. For a labelled common face $(d,b)$ with $d>1$, sum weights $S_{d,b}=\sum c_i$ only over rules with $d\in\mathcal D_i$ and $a_i\equiv b\bmod d$. The assigned integers are disjoint and all satisfy $n\ge q_i\ge d$ in the indicated class, so $S_{d,b}\le1/d$. Likewise $c_i\le1/q_i$.

An incompatible pair has nonpositive covariance. A compatible distinct pair has normalized covariance factor $\gcd(q_i,q_j)-1$ and is paid for by its common face, unless its gcd is 1, when its covariance vanishes. Consequently
$$
\operatorname{Var}Z
\le \sum_i(q_i-1)c_i^2+\sum_{d,b}(d-1)S_{d,b}^2
\le (D+1)\alpha.
$$
If the Haar union has mass $\beta$, Cauchy–Schwarz on the support yields $\alpha^2\le\beta(\alpha^2+(D+1)\alpha)$; in particular $\alpha\le(D+2)\beta$ since $\alpha\le1$. This holds uniformly for any subfamily, including at each cutoff the finitely many active rules of an infinite family. The face incidence is also the one used in the [sparse mixed-cover theorem](riemann_sparse_gcd_mixed_cover_haar_equivalence_20261210.md), but no finite-hit assumption is needed for this bound or for the next step.

## 2. A compatible selected rule reduces the number of gcd values

Let a group consist of rules with $p\mid q_i$ and $a_i\equiv b_p\bmod p$ for some fixed prime $p$ and residue $b_p$. For any $\eta>0$, select a finite group prefix $A$ whose Haar union misses at most $\eta$ of the full group's Haar union. All cylinders **incompatible with every member of $A$** are contained in that missed region, so their activated union costs at most $(D+2)\eta$ in upper natural density. This estimate is on their full cylinders; it does not require slicing a masked union.

Remove the finitely many selected rules, and assign each remaining compatible rule to one selected compatible rule $j$. For fixed $j$, split the assigned rules by $d=\gcd(q_i,q_j)$. These form finitely many groups because $d\mid q_j$. In each, $p\mid d$, and $a_i\equiv a_j\equiv b\bmod d$, with $0\le b<d$. The substitution $n=b+dt$ gives the quotient pair $(q_i/d,(a_i-b)/d)$ with the **exact** activation condition $t\ge q_i/d$. This holds even if the original period cutoffs differ widely.

Within a quotient group compatibility is equivalent to original compatibility: any original intersection already lies in $[b]_d$, and that slice is parametrized by $t$. Every quotient gcd $>1$ thus comes from an old compatible gcd strictly larger than $d$, divided by $d$. But every rule in the group listed $d$ in its old catalogue because it was compatible with the selected rule $j$; $j$ is not itself in the quotient. Hence each quotient list has size at most $D-1$. For $D=0$ these compatible groups do not occur at all. This is where exact gcd labels, rather than general face weights, matter.

## 3. From one prime group to the whole family

Induct on $D$ for finite-prefix upper natural approximation. If the full Haar union has mass 1, finite original prefixes already force the result. Otherwise let $U_y$ be the Haar union of rules whose moduli have no prime factor at most $y$. The decreasing limit $\bigcap_y U_y$ is a prime-coordinate tail event; its probability is zero by the zero-one law, since its mass is at most that of the full union, strictly below 1. The finite bound shows that omitting all these rough rules costs at most $(D+2)\mu(U_y)$ in upper natural density.

For one fixed sufficiently large $y$, group the remaining rules by a chosen prime divisor $p\le y$ and their residue modulo $p$. There are finitely many groups. In each use the selected-rule decomposition above with arbitrarily small $\eta$. Keep the selected rules, omit the small-Haar incompatible subfamily, and apply induction to the finitely many quotient groups; this also starts the $D=0$ case without referring to any negative index. The upper-density error on mapping a quotient back by $n=b+dt$ is its error divided by $d$. A finite union of such approximations has error bounded by the sum of their errors. Enlarge the resulting finite selection of original rules to an original prefix. This proves upper natural approximation, and the densities of those finite activated prefixes equal their periodic Haar masses, increasing to $\mu(\bigcup_i C_i)$. The natural-density conclusion follows.

## A stress test beyond bounded rank and exact saturated gates

Take pairwise coprime squarefree cores $R_j$ with $\omega(R_j)\to\infty$ and $\sum_j1/R_j<\infty$. Reserve disjoint finite prime bags $P_j$ outside all cores with $\sum_{p\in P_j}1/p\ge R_j$; one can reserve a sparse prime pool for the cores and form the finite bags from the remaining divergent prime reciprocal series. Use distinct zero-residue moduli $R_jp$ for $p\in P_j$. Each list has at most one nontrivial gcd value (namely $R_j$), the moduli are squarefree of unbounded prime rank, and their reciprocal series diverges even though the Haar union is below full mass. Every proper divisor face of an original rule has positive conditional avoidance: if it omits part of the core, make that coordinate fail; if it retains the full core, it omits the private prime and one can miss all of the finitely many petal classes. All other blocks can simultaneously be avoided with positive probability by independence and the summable core masses. Thus no original rule even has an exactly saturated proper gate in the sense of the [low-rank gate criterion](erdos25_saturated_low_rank_gates_unbounded_exponent_one_20261210.md). This example also has a straightforward summable **outer core** comparison; it illustrates the hypotheses, not uniqueness of the new method.

The finite replay below tests the raw moment inequalities and the quotient invariants, including shared moduli with different residues. The all-order result is the induction above.

```js
const g=(a,b)=>b?g(b,a%b):a;
const compatible=([q,a],[r,b])=>(a-b)%g(q,r)===0;
const catalog=(F,i)=>new Set(F.flatMap((e,j)=>{
 const d=g(F[i][0],e[0]);
 return i!==j&&d>1&&compatible(F[i],e)?[d]:[];
}));
function check(F){
 const D=F.map((_,i)=>catalog(F,i));
 const Q=F.reduce((L,[q])=>L/g(L,q)*q,1);
 let H=0;
 for(let x=0;x<Q;x++)H+=+F.some(([q,a])=>x%q===a);
 for(let X=1;X<=120;X++){
  const c=F.map(()=>0);
  for(let n=1;n<=X;n++){
   const i=F.findIndex(([q,a])=>n>=q&&n%q===a);
   if(i>=0)c[i]++;
  }
  const A=c.reduce((s,v)=>s+v,0);
  let M2=0,Z=0;
  for(let i=0;i<F.length;i++){
   Z+=(1+D[i].size)*c[i];
   for(let j=0;j<F.length;j++)if(compatible(F[i],F[j]))
    M2+=c[i]*c[j]*g(F[i][0],F[j][0]);
  }
  if(M2-A*A>X*Z||A*A*Q>H*M2)throw Error("finite moment");
 }
 for(let i=0;i<F.length;i++)for(const d of D[i]){
  const b=F[i][1]%d;
  const J=F.map((_,j)=>j).filter(j=>j!==i&&compatible(F[i],F[j])&&g(F[i][0],F[j][0])===d);
  const G=J.map(j=>[F[j][0]/d,(F[j][1]-b)/d]);
  for(let j=0;j<G.length;j++){
   if(catalog(G,j).size>=D[J[j]].size)throw Error("no drop");
   for(let t=1;t<=80;t++)if((t>=G[j][0]&&t%G[j][0]===G[j][1])!==
     (b+d*t>=F[J[j]][0]&&(b+d*t)%F[J[j]][0]===F[J[j]][1]))throw Error("activation");
  }
 }
}
check([[6,0],[10,0],[15,0],[30,0],[30,6],[30,11]]);
check([[8,5],[12,1],[20,1],[4,1],[4,3],[16,13]]);
check([[1,0],[6,5],[10,9],[21,20],[35,34]]);
let seed=20261210;
const rnd=n=>{seed=(1664525*seed+1013904223)>>>0;return (seed>>>8)%n;};
const bank=[2,3,4,5,6,7,8,9,10,12,14,15,18,21,35,45,60,72];
for(let t=0;t<256;t++){
 const m=new Map();
 for(let i=0;i<12;i++){const q=bank[rnd(bank.length)], a=rnd(q);m.set(q+":"+a,[q,a]);}
 check([...m.values()]);
}
console.log("259 exact finite checks");

```
