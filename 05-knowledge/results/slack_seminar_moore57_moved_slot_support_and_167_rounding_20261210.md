# Moore-57: sparse permutation-edit columns and a 167-row rounding certificate

**Proved necessary/conditional bounds, not a Moore graph construction.** The first result improves the marked eight-symbol edit-distance lower bound to **112 matching-edge replacements** using a local moved-slot support test, rather than assuming all breaks are transpositions. The second raises the exact nearest-bit rounding allowance to **167 exceptional rows** under the full \(p_i<1/2\) ceiling by charging the two-step routers that an opposite-row class requires.

## 1. At least 112 replacements, with arbitrary changes inside a table

Use [the rooted centered matching chart](gauss_moore57_minimum_29_broken_matching_tables_20261210.md) and [the anticommutator notation](gauss_moore57_31_broken_tables_anticommutator_20261210.md). There are 57 branches of 56 leaves, one reference branch untouched in the native marked-edge chart. Each branch is labelled by the triples of eight symbols; \(P_i\) denotes its orthogonal point-augmentation projection of dimension seven. A comparison bank preserves these readers in each table; it may use unrelated reader-preserving permutations in different tables. Let \(S\) be the \(s\) branches touched by nonzero commutator blocks, \(10\le s\le56\). We only count replacements on the broken tables, which is a lower bound for the total.

At a touched source branch \(j\), let \(t_j\) be its broken degree. For each broken table \(ij\) write its true permutation as \(G_{ij}\sigma_{ij}\), where the comparison \(G_{ij}\) preserves the reader and the discrepancy permutation moves \(k_{ij}\ge2\) source slots. Put \(w_j=\sum_i k_{ij}\). The union of slots moved in any of these tables has size at most \(w_j\).

For two distinct triple vertices \(X,Y\), the coordinate support of \(P_j(e_X-e_Y)\) contains **at least 30 slots**. In fact the values are proportional to the sums over triples of the point difference with \(m=|X\setminus Y|=|Y\setminus X|\) plus and \(m\) minus entries. The numbers of nonzero triples for \(m=1,2,3\) are \(30,36,38\): a zero triple contains neither a plus nor a minus, or one of each and one neutral. This also explains why the support obstruction is independent of the principal angle of a transposition.

Suppose \(w_j<30\). Vary \(x\) among vectors supported outside the union of moved slots. Subtracting its constant part if desired leaves the output unchanged, while \(x\) is fixed by all discrepancy permutations before subtraction. The \(ij\) commutator output is, up to one overall sign,
\[
                 G_{ij}(\sigma_{ij}-I)P_j x .
\]
For each broken table it is nonzero for some such \(x\): take two distinct slots exchanged along a cycle of \(\sigma_{ij}\); the corresponding projected difference cannot vanish outside the union, by the 30-slot bound. Choose one \(x\) avoiding the finitely many resulting proper linear subspaces, so **every** broken output block is nonzero. Each output is supported on at most \(k_{ij}\) slots and has coordinate sum zero.

The outside equation \(CK=0\) now gives a literal contact count. Choose a positive output slot in a block of largest moved size \(k_{\max}\). In each of the \(57-s\) outside branches its image must coincide with a negative output slot from another branch. A block with \(k\) moved slots supplies at most \(k-1\) negative slots; distinct slots within the chosen block cannot coincide under its matching. Further, a fixed pair of original slots can coincide in at most one outside branch, or else the Moore graph has a square. Hence
\[
              57-s\le w_j-k_{\max}-t_j+1 .
\]
Since \(t_j\ge2,\ k_{\max}\ge2\), this implies \(w_j\ge60-s\) whenever \(w_j<30\). In all cases \(w_j\ge\min(30,60-s)\). Summing the incident replacement counts over the \(s\) touched rows counts each replacement twice. Thus
\[
              W\ge \left\lceil \frac{s\min(30,60-s)}2\right\rceil\ge112
                   \qquad(10\le s\le56).
\]
The last minimum is uniquely at \(s=56\). At that numerical equality every touched column spends four positions, so all 56 touched branches have broken degree two and each broken table is a transposition. The degree and support pattern is necessary, not a claim that it can occur. This argument subsumes the small-transposition-packet obstruction without fixing the same exchanged pair across a row or invoking a rank-two equality case.

## 2. The copies' two-step routes pay a fourth, disjoint budget

Use [Euler's full-cutoff triangle exclusion](https://app.slack.com/archives/C0CR5PHT4LR/p1796932748111019), [the 143-exception degree budget](https://github.com/eliottcassidy2000/math/commit/0d2039813ce126928b69a123bbd3be8723831428) and [Hadamard's opposite-row cost through 156](https://github.com/eliottcassidy2000/math/commit/5f0fbc66eec330c8753a2fc2b39b51145d8fb5d2). Let \(s\) be the actual ternary defect support, \(\delta=s-58\), and \(h_i\) the internal degrees. The two exact budgets are \(\sum_i h_i(h_i-1)\le s\delta\) and \(\sum_{w\sim i}(h_w-1)\le\delta\). Every nonzero row is signed in some defect column.

A column with half-support \(k\) has \(k\) negative sites. In a triangle-free rounded board each of those sites has exactly two internal length-two contacts to the column center. This charges \(2k\) distinct routes in its neighbor budget, so \(2k\le\delta\). The outside partner injection says each signed site has internal degree at least \(57-k\). Thus every active site has degree at least \(57-\lfloor\delta/2\rfloor\). For \(157\le s\le167\) this base floor is at least three, so all degrees are at most \(\lfloor\delta/2\rfloor\le54\) by the pointwise budget. This excludes \(k=1\) entirely: its two signed sites would have degrees at least 56. In particular there is no mixed low-rank case to reanalyze in this range.

Choose a column of actual minimum internal degree \(h\). All internal degrees are then at most \(M=\lfloor\delta/(h-1)\rfloor\). In its opposite-row class let \(a,b\) count the two signs of its row, and set \(Z=s-2k-a-b\). The two signed sets together have \(2k\) vertices. The class itself has zero defect to itself and nonzero defect toward the signed sites, hence **no direct adjacency to any of the signed sites**. A length-two route from a class vertex to a negative site must therefore run through one of the \(Z\) remaining zero sites: it cannot run through an exterior site, another class vertex, or a signed site (the class vertex's neighbors are all on zero positions). Each class vertex has exactly \(2k\) such routes toward its own negative sites, counting both common neighbors for each negative.

For a remaining zero site \(z\), let \(c_z\) be its number of neighbors in the copy class and \(q_z\) its number in the signed sets. The route total gives \(\sum_z c_zq_z\ge2k(a+b)=L_{\rm route}\). Since \(c_z+q_z\le h_z\le M\),
\[
 Z\lfloor M^2/4\rfloor\ge L_{\rm route},\qquad
 \sum_{z} h_z(h_z-1)\ge \frac{4(h-1)}{h}\,L_{\rm route}.
\]
Also every class vertex needs at least \(\lceil 2k/(M-1)\rceil\) of these remaining zero neighbors. Any two class vertices share at most one neighbor because they have zero defect against one another. The unordered pairs of router neighbors used by distinct class vertices are therefore disjoint. These tests do not charge the same vertices as the signed sets or the copy class; they replace the old bare minimum-degree charge on the remaining zero sites.

Insert these constraints into Hadamard's exact opposite-row budget. The replay below eliminates every remaining profile at \(157\le s\le167\). Before these sizes use the existing 156-row theorem. Therefore with at most **167 exceptional rows** (rows of impurity at least \(1/4\)) and every impurity strictly below \(1/2\), rounding gives a degree-57 Moore graph. [The stronger SDP with all square cuts](https://app.slack.com/archives/C0CR5PHT4LR/p1796933046875739) has no exceptional cap, but assumes additional inequalities: none of those extra cuts is used here.

~~~js
function replay(s){
const F=(a,n)=>n? n*Math.floor(a/n)*(Math.floor(a/n)-1)+2*Math.floor(a/n)*(a%n):a?Infinity:0;
const c=h=>h*(h-1),delta=s-58, K=[];
for(let k=2;k<=Math.floor(delta/2);k++){
 const z=s-2*k-1;
 if(F(2*k*Math.max(0,58-2*k),z)>4*k*(2*k-1))continue;
 for(let x=0;x<=k*(k-1);x+=2){
  const y=Math.max(0,k*(57-k)-x);
  if(y<=k*z&&F(x,k)+2*x+F(y,z)<=2*k*(k-1)&&2*F(x+y,k)<=s*delta){K.push(k);break;}
 }
}
let checks=0,out=[];
const floor=57-Math.floor(delta/2);
for(let h=floor;c(h)<=delta;h++){
 const max=Math.floor(delta/(h-1));
 for(const k of K){
  const L=115-s+2*k,C=s-2*k,g=Math.max(h,57-k);
  if(2*k>h*(max-1)||g>max)continue;
  for(let b=Math.max(0,L-2*h);b<C;b++)for(let a=1;a+b<=C;a++){
   const Z=C-a-b;const low=Math.max(h,2), contacts=2*k*(a+b), t=Math.ceil(2*k/(max-1));if(Z*(Z-1)<(a+b)*t*(t-1)|| Z*Math.floor(max*max/4)<contacts)continue;
    const A=Math.max(h,58-s+2*k,Math.ceil((L-b)/2));
   const B=Math.max(h,58-s+2*k,Math.ceil((L-a)/2));
   if(A>h||b&&B>max)continue;
   checks++;
   const val=a*c(A)+b*c(B) +Math.max(Z*c(h),Math.ceil(4*(low-1)*contacts/low))+2*k*c(g);
   if(val<=s*delta)out.push([h,k,a,b,val,max]);
  }
 }
}
return {s,floor,K,checks,out:out.length,first:out.slice(0,4)};
}
for(let s=157;s<=167;s++){
 const r=replay(s);
 if(r.out!==0 || r.floor<3)throw Error(JSON.stringify(r));
 console.log({s,checked:r.checks,survivors:r.out});
}
~~~

## Archive transfers

- [Curved Habiro substitutions on a fixed Banach stage](https://github.com/eliottcassidy2000/math/commit/af1f4cab825fb67b032a4dff60fa4980f4dffff5): a local change affects a precise support even when the ambient space is large. Here test a vector off the moved slots, then force the entire commutator output to be supported on them.
- [Dickman Shannon versus subunit Rényi bounds](https://github.com/eliottcassidy2000/math/commit/4c01de3d52bcbd5db70947133bbb26a9d2a31cbc): first identify the information actually paid by a cheap address before pooling it with diffuse mass. Here the remaining zero sites carry the exact route cost, not merely a generic minimum degree.
- [Collatz finite-lookahead tensions and circulations](https://github.com/eliottcassidy2000/math/commit/60dfaba2c95a5f1ccab5f2d6bcfe25ef9f2313af): an aggregate budget can hide a forced circuit if it forgets where the incidences went. Here the exterior cancellation charges a distinct opposite slot for every exterior branch.
