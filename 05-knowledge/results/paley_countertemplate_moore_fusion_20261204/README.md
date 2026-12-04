# The 80-chart countertemplate and the two Moore branch frames

## 1. An 80-chart countertemplate

This follows [the 71–82 interval and fifth-order obstruction](../fano_fifth_interaction_matrix_triangle_20261204/README.md). The unrestricted interval remains 71–82. The 80-chart pattern below passes every five-chart test but cannot contain even 72 simultaneously good charts.

Use the alternating form B(u,v)=u₁v₂+u₂v₁+u₃v₄+u₄v₃ on the five-dimensional dual, low bit first. Mark the line {u,v,u+v} if B(u,v)=1. These are 80 charts because 30 points each mark eight directions. Each saturated slice is type A, so none contains a forbidden five-circuit. All rank-four alternating forms give equivalent templates.

Here are two exact parity certificates. In each dual triple L, use its annihilator as the primal Fano chart. Choose its lexicographically first ascending independent basis (u,v,w) and label points u,v,u+v,w,u+w,v+w,u+v+w by 1 through 7. The reference Paley board orients each primal line by increasing local cyclic order, with the line of normal 1 reversed. The preceding Hamiltonian DP certifies that reference has 189 Hamiltonian paths. Measure the ambient primal line bits relative to ascending cyclic order. An item (L,c) imposes one bit of the syndrome paired with c. Its left side xors the four ambient line bits whose local normals n have parity(n & c)=1. Its right side is the xor of the reference's reversal bits relative to ambient ascending order on those lines. Both certificates give left side zero and right side one, checked independently of the search that found them.

Ten-chart certificate, with the coefficient after the slash.
(6,24,30)/1 (5,24,29)/1 (15,23,24)/1 (1,18,19)/1 (2,21,23)/3 (2,29,31)/2 (1,22,23)/3 (1,30,31)/2 (6,19,21)/3 (14,19,29)/2.

Enumerate the form-preserving maps by ordered standard-basis images (a,b,c,d,16), with B(a,b)=B(c,d)=1 and the four cross pairings zero. There are 11,520 maps and 1,152 distinct ten-chart supports under their action. Each marked chart is in 144 supports, so at least eight must be missing. At equality each support contains exactly one missing chart. The action is transitive on marked charts. Fix (4,8,12) among the missing eight. Exactly seven other lines never co-occur with it in the orbit. They are (8,20,28), (4,24,28), (12,20,24), (1,2,3), (2,17,19), (1,18,19), and (3,17,18). The full co-occurrence histogram for the other 79 lines is 7 at zero, 36 at 12, 18 at 16, and 18 at 32. Thus equality forces these eight omissions.

Twelve-chart certificate on the other 72.
(14,20,26)/1 (4,25,29)/1 (8,23,31)/6 (15,23,24)/4 (12,23,27)/3 (2,25,27)/5 (11,18,25)/7 (3,25,26)/3 (5,18,23)/2 (1,14,15)/4 (14,17,31)/6 (14,19,29)/1.

This proves at most 71 among the marked 80.

The arithmetic replay is below. Both row sums were independently recomputed as (zero support, right-hand side 1). The orbit calculation was replayed separately. Transitivity on marked lines follows by extending a pair (u,v) with B(u,v)=1 to a symplectic basis of the nondegenerate quotient and choosing arbitrary lifts plus the fixed radical vector.

```js

const par=n=>{let x=0;for(;n;n&=n-1)x^=1;return x;}, P=Array.from({length:31},(_,i)=>i+1), L=[];
for(let a of P)for(let b of P)if(a<b&&b<(a^b))L.push([a,b,a^b]);
const cmp=(x,y)=>x-y, key=x=>x.slice().sort(cmp).join(','), ids=new Map(L.map((l,i)=>[key(l),i])), B=(u,v)=>par(u&(((v&5)<<1)|((v&10)>>1)));
const ten=[[6,24,30,1],[5,24,29,1],[15,23,24,1],[1,18,19,1],[2,21,23,3],[2,29,31,2],[1,22,23,3],[1,30,31,2],[6,19,21,3],[14,19,29,2]];
const twelve=[[14,20,26,1],[4,25,29,1],[8,23,31,6],[15,23,24,4],[12,23,27,3],[2,25,27,5],[11,18,25,7],[3,25,26,3],[5,18,23,2],[1,14,15,4],[14,17,31,6],[14,19,29,1]];
const cert=Z=>{
 let left=0n,right=0;
 for(let [u,v,w,d] of Z){
  const a=P.filter(x=>!par(x&u)&&!par(x&v)), [p,q]=a, r=a.find(x=>![p,q,p^q].includes(x));const t=[0,p,q,p^q,r,p^r,q^r,p^q^r];
  if(!B(u,v))throw Error("off template");
  for(let n=1;n<=7;n++)if(par(n&d)){const [i,j,k]=[1,2,3,4,5,6,7].filter(i=>!par(i&n)).map(i=>t[i]);left^=1n<<BigInt(ids.get(key([i,j,k])));right^=(((i>j)+(i>k)+(j>k))&1)^(n===1);}
 }
 return [String(left),right];
};
const orbit=new Set;let maps=0;
for(let a of P)for(let b of P)if(B(a,b))for(let c of P)if(!B(a,c)&&!B(b,c))for(let d of P)if(B(c,d)&&!B(a,d)&&!B(b,d)){
 maps++;const f=x=>((x&1)?a:0)^((x&2)?b:0)^((x&4)?c:0)^((x&8)?d:0)^(x&16);
 orbit.add(ten.map(l=>ids.get(key(l.slice(0,3).map(f)))).sort(cmp).join(','));
}
const supports=[...orbit].map(s=>s.split(',').map(Number));const star=ids.get('4,8,12'), T=L.map(([u,v],i)=>B(u,v)?i:-1).filter(i=>i>=0);
const hist={},z=[],inc={};
for(let j of T){const n=supports.filter(u=>u.includes(j)).length;inc[n]=(inc[n]||0)+1;
 if(j===star)continue;const k=supports.filter(u=>u.includes(star)&&u.includes(j)).length;hist[k]=(hist[k]||0)+1;if(!k)z.push(L[j]);}
const excl=[L[star],...z].map(key);
const valid2=twelve.every(l=>!excl.includes(key(l.slice(0,3))));
console.log({certs:[cert(ten),cert(twelve)],maps,orbit:orbit.size,inc,hist,z,valid2});

```

## 2. Saturation structure of a near-optimal solution

# Paley slice counts in binary dimension five

Write a selected line in the dual V=F₂⁵ for the annihilator of a good Fano chart. A dual point is a four-space and has degree at most eight. Saturated type A is an affine hyperplane of selected directions in V/<p>. Saturated type B is a linear hyperplane of seven nonzero directions plus one outside direction. These are the two local types from the [four-dimensional result](https://github.com/eliottcassidy2000/math/commit/aee156580e5715eb8718b6d4d09bec4ccd1fbc16). For Y selected lines the total deficit is 248−3Y. Thus Y=82 allows at most two unsaturated points, and Y=81 at most five.

Let C be the non-A points, k=|C| and S=C∪{0}. If the type A points span V, there is a unique alternating form B agreeing with the selected line indicator on every line that touches type A. The row at an A point p is linear and vanishes at p. Rows from a basis among them define B by their agreement on shared lines. Evaluation against the basis fixes all other type A rows. A discrepancy from B must be a line wholly in C. A nonradical type B point requires at least six discrepancies. Its eight directions overlap the eight from B in at most five: a different underlying hyperplane gives at most four plus the extra direction, while the coincident case gives one. At a radical point all eight would have to be discrepancies. Consequently each B point satisfies |S∩(S+p)|≥14. When exactly six internal directions are available at a nonradical B point, all six toggle and exactly three were marked by B.

For k≤12, there is no B point because at most floor((k−1)/2) directions inside C are available. Then Y≥81 implies k≤5. A rank-two form marks 64 lines and a rank-four form marks 80, since each nonradical point marks eight. The certificate in §1 shows at most 71 of the 80 can actually be good. At most floor(binomial(k,2)/3)≤3 internal lines can raise the total above either of those bounds.

For k=13, a type B point is a period of S, since |S|=14. The period subgroup has order dividing 14 and hence at most one nonzero element. Y≥81 would require at least eight B points.

For k=14, |S|=15 and Y≥81 requires at least nine B points. For each, the translated symmetric difference is exactly two. Choose two such directions p,q. In the four-point cosets of their span, a coset with two selected entries would cost four changes in at least one direction. A coset with one or three costs two changes in both. Hence S is a union of three full cosets plus one with three points. Add its missing point y to form S'. For any near period r, |S' Δ (S'+r)|≤4, and is a multiple of eight by the four-point cosets, so is zero. With nine nonzero periods, S' is a four-space H. At each B point there are six internal directions, all in H and avoiding y. Exactly three of the six were marked by B. A nonzero linear row on H/<p> marks four in all, so the omitted direction must be marked, meaning B(p,y)=1. This is possible at at most eight points of H.

For k=15 and Y=82, at least 13 points are type B. Put t(x)=|S∩(S+x)| and T={p∈S:t(p)≥14}. Then |T|≥14 including zero, and for x∈T+T the overlap is at least 12. The sum of t(x) is 256, of which at least 16+13·14+2·2=202 is inside S. Thus |T+T|≤20. It is a subgroup since its size is below 3|T|/2. Indeed if d=a+b with a,b∈T, intersect T+a and T+b inside T+T to obtain |T∩(T+d)|>|T|/2. For d,e∈T+T, intersect those two overlaps inside T to infer d+e∈T+T. Thus H=T+T is a four-space and S differs from it by at most two swaps. With two swaps a nonzero p∈H must stabilize at least one of the removed or added pairs to have t(p)≥14, allowing at most two directions. With one swap at most eight points are B by the omitted-direction test B(p,y)=1 for the missing y. If S=H, A points are all outside H, so the global radical lies in H. B restricted to H then has at least three nonzero radical points. They are unsaturated. A globally radical point has at most seven internal directions. Another radical point of the restriction has every internal line unmarked and cannot keep degree eight if it becomes type B. The budget permits only two unsaturated points.

For k=16 and Y=82, at least 14 points are B. First suppose the 15 type A points span V. Then |T|≥15, t(x)≥12 for nonzero x∈T+T because it is even and at least 28−17=11. At least 17+14·14+2·2=217 of the total 289 overlaps lie in S. Hence |T+T|≤23. [Kneser's theorem](https://arxiv.org/abs/1303.3539) implies its period subgroup has size at least 2|T|−23≥7 and hence order at least eight. The sumset is therefore two cosets or one coset, has 16 elements and is a four-space H. If S is H minus y plus two outside points, every B point except possibly the sum of the two outside points has exactly six internal directions. The preceding test B(p,y)=1 bounds B points by nine. If S=H plus an outside point z, z has no internal direction and cannot be in the global radical, as that would cost deficit eight. This leaves the global radical in H, giving at least three unsaturated points as above.

It remains that k=16 and type A is the nonzero part of a hyperplane H0. Write B0 for the alternating form defined by the shared symmetric rows on H0, fix x0 outside H0, and put h(p)=l_p(x0) for nonzero p∈H0. At the outside point x0+u, quotient directions are identified linearly with H0 and the selected indicator row is h(p)+B0(p,u). If any such point is B, then h(p)=a(p)+1+[p=y] for a linear a and a fixed nonzero y∈H0. A type B point needs a(y)+B0(y,u)=1. The marked linear hyperplane is the zero set of the current linear form, and the toggle y must be outside it. If B0(y,·) is nonzero, just eight u satisfy this. Otherwise a(y)=1, so h(y)=1. Since y lies in the radical of B0 and an alternating form in dimension four has even rank, its radical has at least three nonzero points. Every nonzero radical point z has a nonzero type A row l_z, which vanishes on H0 and therefore forces h(z)=1. Choose z in the radical outside the span of y. The requirements h(z)=h(z+y)=1 give a(z)=a(z+y)=0, contradicting a(y)=1. This finishes the hyperplane case.

Thus Y=82 requires at most 14 A and at least 15 B points. Y=81 requires at most 16 A and at least 10 B points.

## 3. The same fractions mean something different in Moore 57

This extends the [primitive matching-group result](../paley_doubling_moore_primitive_20261204/README.md). Let B be the symmetric leaf adjacency on the branchwise zero-sum space of dimension 3135 and write J_i for the i-th branch inclusion. The Moore route identity gives B²+B=56I here. Thus its orthogonal spectral projectors P₊=(B+8I)/15 and P₋=(7I−B)/15 have ranks 1672 and 1463 (trace B=0). Their diagonal branch blocks are (8/15)I and (7/15)I. The normalized inclusion maps F_i⁺=sqrt(15/8) P₊J_i and F_i⁻=sqrt(15/7) P₋J_i are therefore isometries. For distinct i,j their cross matrices (F_i⁺)*F_j⁺ and (F_i⁻)*F_j⁻ are the restricted permutation transports divided by 8 and negative divided by 7, respectively. Summing F_i⁺(F_i⁺)* gives (15/8)I on the positive eigenspace; the negative summation gives (15/7)I. These are complementary tight fusion frames of 57 rank-55 subspaces, with principal angle cosines 1/8 and 1/7. This specializes the broader [cover-to-fusion-frame correspondence](https://arxiv.org/abs/2212.12617).

**Converse construction criterion.** The positive frame already suffices, if its bases and off-diagonal cross matrices come from permutations in the standard 55-dimensional representation of S56. In detail, suppose 57 isometries of R^55 have the cross matrices U_ij/8 with U_ij a standard action of a slot permutation, all in compatible branch coordinates, and their ranges give frame operator (15/8)I. Then their Gram matrix G obeys G²=(15/8)G. The matrix C=8(G−I) satisfies C²+C=56I and is exactly the block matching matrix restricted to the branchwise zero-sum functions. Extend the blocks to their actual 56-slot permutation matrices with zero diagonal blocks. On branch constants the resulting matrix is the adjacency of K57. Consequently in the full leaf space its square plus itself is 56I+(J_57−I_57) tensor J_56. That identity gives the unique direct-or-two-step contacts between different branches. Add one head adjacent to all leaves in each branch and one common root adjacent to the heads. Same-branch leaves have exactly their head as a common neighbor, cross-branch leaves get their prescribed unique route, and the head/root pairs satisfy diameter two. The resulting simple graph is degree 57 with 3250 vertices. Thus arbitrary isoclinic subspaces are not enough: the simultaneous choice of bases and actual permutation cross matrices is the missing combinatorial constraint.

The number 8/15 here is a spectral energy fraction fixed by the diagonal of a projector. The Paley 8/15 is a maximum density of jointly good planes in a four-space. The two fractions are exact but this calculation gives no map identifying their extremizers or a matrix multiplication rank bound.
