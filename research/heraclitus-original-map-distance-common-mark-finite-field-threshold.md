# One bank of marks for many equality tests: a sharp finite-field threshold

## Original-source dependency

Original [M96269.w922967, lines 76–78](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M96269.lean#L76-L78) is [dist_map_le2, lines 82–84](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/8e2ccc599a3c57fd94fcc6dfe50b3b353cc9c50a/Edition/P/Auxiliary/D/DimensionTheoryOfMeasuredSystems.lean#L82-L84). Both apply the relative-measure contraction in both orders to obtain distance contraction; the preceding private theorem adds the two finite real values. This trace continues the [three-port mark budget](https://github.com/eliottcassidy2000/absolute-shtuka/blob/38413c4107b81227ba4385de72bd7b2f1a15a0e8/research/heraclitus-original-block-dim-three-port-pairwise-defect-budget.md) but asks a different question: when can a *single* bank of marks restore every chosen comparison, rather than buying separate marks for each?

## Graphs and one common projection

Work over F_q with finite-dimensional Y,K. Let the compared subspaces be graphs of maps f_i:Y→K, initially observed by projection to Y. For selected comparison edges ij, write U_ij=im(f_i−f_j). The ordinary dimension distance of the graphs is 2 rank(f_i−f_j). If a common mark bank C:K→Z is attached, the two output graphs are those of C f_i and C f_j, so preservation is equivalent to C being injective on every U_ij. A linear read on Y included in a mark would cancel on each pair, so there is no loss in writing the mark this way.

Let m be the number of distinct nonzero U_ij, and let r be their maximum dimension. For any s≥0, **up to r+s scalar marks suffice if m≤q^(s+1)**, with the trivial cap dim K. The sharp threshold is C-independent: for r≥s+1 there are **q^(s+1)+1** comparisons, each individually needing only r marks, for which no common bank of r+s marks works.

### Upper bound

If n=dim K>r+s, build a kernel W of dimension n−r−s disjoint from every U. At a partial stage of dimension d<n−r−s, a new line through x is legal exactly when x lies outside every W+U. Each of these subspaces has dimension at most d+r≤n−s−1. Their union has size at most

    1 + m(q^(n−s−1)−1) < q^n    when m≤q^(s+1).

Thus a legal extension always exists. Projection with that kernel works. In particular q rank-r comparisons never need more than r marks, even though q+1 may.

### Sharp obstruction

For r≥s+1 take a common subspace C₀ of dimension r−s−1 in K of dimension r+s+1, and identify K/C₀ with the two-dimensional vector space over E=F_(q^(s+1)). Its q^(s+1)+1 E-lines partition the nonzero quotient vectors. Their inverse images form a covering of K by subspaces of dimension r. With Y of dimension r one can realize all of these as comparisons of a zero map to separate maps onto the chosen r-subspaces. No nonzero kernel can avoid the covering, so the minimum rank is r+s+1. If one comparison is deleted, the omitted E-line supplies a complementary avoiding subspace of dimension s+1 (choose an F_q-linear lift of that line). The optimum drops all the way back to r, which remains necessary because the other comparisons have rank r.

For a binary illustration, five two-planes from the F₄-lines in F₄² require four marks jointly, but removing any one leaves a two-mark solution. The replay checks this using every candidate kernel in F₂⁴, not just the displayed construction.

The original and reading-edition match above is textual, not a fresh Lean build. The common-mark theorem is a new finite graph-of-linear-maps calculation, not an identification of the unpublished absolute shtuka or a global Frobenius lift.

```js
function span(a){let S=[0];for(let x of a)if(!S.includes(x))S=S.concat(S.map(y=>x^y));return S.sort((a,b)=>a-b);}
function mul2(x){return ((x<<1)^((x&2)?7:0))&3;}
const spread=Array.from({length:4},(_,m)=>span([1+4*m,2+4*mul2(m)]));spread.push(span([4,8]));
if(new Set(spread.flatMap(x=>x.slice(1))).size!==15)throw Error("spread");
const W=new Map([["0",[0]]]);for(const U of W.values())for(let x=1;x<16;x++){
 const V=span([...U,x]);W.set(V.join(),V);
}
const minima=[];
for(let j=-1;j<5;j++){
 const family=spread.filter((_,i)=>i!==j);
 const kernels=[...W.values()].filter(K=>family.every(U=>K.slice(1).every(x=>!U.includes(x))));
 minima.push(Math.min(...kernels.map(K=>4-Math.log2(K.length))));
}
if(minima.join()!=="4,2,2,2,2,2")throw Error(minima);
console.log({minima,subspaces:W.size});
```
