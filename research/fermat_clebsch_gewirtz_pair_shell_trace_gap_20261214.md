# A trace certificate and a 32-unit gap for pair-labeled Clebsch and Gewirtz shells

**Result.** On all m=binom(k,2) two-subsets of a k-symbol alphabet (k≥5), write B for the symbol–pair incidence matrix. Let S be a symmetric zero-diagonal binary shell adjacency satisfying the one-step condition BS=2(J−B), with J of the appropriate shape. The shell, glued to the root and its k arms, is a triangle-free strongly regular graph with μ=2 exactly when
```
tr(S^4)+4 tr(S^3) = m(k−2)(3k−10).
```
Every failure misses equality by at least **32**. At k=6 the one-step condition is possible, but all admissible charts have tr(S³)=60, tr(S⁴)=420 and gap exactly **180**. This is a shell theorem, not a new Erdős #151 host bound.

## One step leaves exactly one hidden moment

Glue the shell to k independent arms according to B, and join a new root to every arm. The target parameters are (1+k+m,k,0,2). The one-step condition says for each pair label p the neighboring pair labels form a 2-factor on the k−2 symbols outside p; in particular S is (k−2)-regular. It already fixes every common-neighbor count involving an arm or the root. For the shell pairs the target is
```
T = (k−2)I + 2J − 2S − BᵀB.
D = S² − T.
```
A diagonal target is k−2, a distinct intersecting pair has target 1, an adjacent pair target 0, and a disjoint nonadjacent pair target 2. Adding the arm common neighbors converts these exactly into the target host parameters.

From BS=2(J−B) and S1=(k−2)1, obtain BS²=2(k−4)J+4B. Also BBᵀ=(k−2)I+J, so BT gives the same result. Thus BD=0 and D has zero diagonal. Each row of S² sums to (k−2)², and over the 2(k−2) distinct intersecting labels the sum is 2(k−2) (use BS² on the two symbols in the row label and subtract the diagonal twice). The remaining sum over disjoint labels is (k−2)(k−5). Consequently
```
||T||²_F = m(k−2)(3k−10),
<S²,T> = ||T||²_F − 2 tr(S³),
||D||²_F = tr(S⁴) + 4 tr(S³) − m(k−2)(3k−10).
```
The factor four is needed: S² entries on adjacent labels are otherwise charged as though those labels were disjoint nonneighbors. The identity gives one scalar certificate without dropping the named one-step incidence law. Clebsch is the k=5 case, where each 2-factor has to be a triangle and S is Petersen. At k=10, [Brouwer and Haemers' characterization of Gewirtz](https://research.tue.nl/nl/publications/the-gewirtz-graph-an-exercise-in-the-theory-of-graph-spectra/) identifies the successful host; [Pólya's Golay-root construction](https://github.com/eliottcassidy2000/math/commit/4e6a03bc7f02fd31a979721e6016c0e6d53d3a62) supplies the richer local two-square structure. The criterion makes no existence assertion for higher degrees.

## Why the weighted trace has a gap (proof plus small exhaustive check)

Every nonzero row of D is an integer edge weighting of the simple symbol graph with zero incidence sum at each symbol. At least four labels are needed: among at most three edges, a leaf kills an edge, and a triangle cannot carry a nonzero real weighting of zero incidence. Thus there are at least five nonzero rows by symmetry and the zero diagonal; with at least eight rows the norm-squared is at least 32. For five to seven rows, a coefficient of magnitude at least two forces at least two rows of norm-squared at least eight (integer row sum zero, at least four terms). At five rows such rows have exactly four entries and norm-squared at least ten: if only one magnitude is two and the rest ones, the sum is odd; if any magnitude is larger, the norm bound already holds. This gives ≥32 in all weighted cases. The only remaining candidates have all coefficients ±1. Every row has even support, and the total squared norm is a multiple of four: the undirected plus and minus graphs have the same degree at every row. Below 32 this leaves just degrees four on five, six, or seven active rows. There the plus and minus graphs are disjoint 2-factors.

For each difference of such 2-factors, enumerate the binary kernel vectors on its active rows. There are always two positions equal in *all* binary kernel vectors (replay below, 6/150/6,975 unordered pairs respectively). But in the actual incidence matrix each symbol gives a binary kernel vector for D, since DBᵀ=0. Those vectors separate distinct pair labels. This rules out the three remaining cases. The lower bound 32 is sharp for this **linear constraint alone**: take two nonintersecting four-edge alternating cycle trades u,v on the pair labels and form uvᵀ+vuᵀ. It has squared norm 32, vanishing diagonal and B(uvᵀ+vuᵀ)=0. No claim that such an error comes from an actual S.

## Exact degree-six obstruction

Each row's kept neighbors form a 4-cycle on the remaining four symbols. Among the six disjoint pairs, the two omitted neighbors are therefore a matching covering those four symbols. Symmetry forces a triple of omitted adjacencies to consist of all three pair labels of a perfect matching of K₆: if p omits q, then p and q both omit the unique complementary label. Thus the omitted graph partitions the 15 labels into five perfect matchings, i.e. the complement data is a 1-factorization of K₆. All six labeled factorizations are covered below, and none completes to a μ=2 host. In fact each gives the same two traces and defect.

## Replay (JavaScript)

```js
function pairs(n){const p=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)p.push([a,b]);return p}
function factors(n,val){const P=pairs(n),F=[],d=Array(n).fill(0);function gen(i,m,left){if(!left){if(d.every(x=>x===val))F.push(m);return}
for(let t=i;t<=P.length-left;t++){const[a,b]=P[t];if(d[a]===val||d[b]===val)continue;d[a]++;d[b]++;gen(t+1,m|1<<t,left-1);d[a]--;d[b]--;}}gen(0,0,n*val/2);return F}
function audit(n){const P=pairs(n),F=factors(n,2);let total=0,untwinned=0;for(const a of F)for(const b of F){if(a>=b||(a&b))continue;total++;const row=Array.from({length:n},()=>[]);
P.forEach(([i,j],t)=>{let w=(a>>t&1)-(b>>t&1);if(w){row[i].push(w*(j+1));row[j].push(w*(i+1));}});
const bits=[];for(let m=1;m<1<<n;m++)if(row.every(r=>r.reduce((u,x)=>u+Math.sign(x)*(m>>(Math.abs(x)-1)&1),0)===0))bits.push(m);
if(new Set(row.map((_,j)=>bits.map(m=>m>>j&1).join(""))).size===n)untwinned++;}return [F.length,total,untwinned]}
function six(){const P=pairs(6),F=factors(6,1),scores=[];function walk(start,used,group){if(group.length===5){if(used!==32767)throw Error("factorization");
const S=P.map(([a,b],i)=>P.map(([c,d],j)=>+(a!==c&&a!==d&&b!==c&&b!==d&&!group.some(g=>(g>>i&1)&&(g>>j&1)))));
let t3=0,t4=0,defect=0;for(let i=0;i<15;i++)for(let j=0;j<15;j++){const s=S[i].reduce((u,x,l)=>u+x*S[l][j],0);
const target=i===j?4:S[i][j]?0:P[i].some(z=>P[j].includes(z))?1:2;
t3+=s*S[i][j];t4+=s*s;defect+=(s-target)**2;}
scores.push([t3,t4,defect]);return;}for(let i=start;i<F.length;i++)if(!(used&F[i]))walk(i+1,used|F[i],[...group,F[i]]);}
walk(0,0,[]);return scores;}
const A=[5,6,7].map(audit),B=six();
if(JSON.stringify(A)!=="[[12,6,0],[70,150,0],[465,6975,0]]"||B.length!==6||B.some(x=>x.join()!=="60,420,180"))throw Error("replay");
console.log({A,B});
```

The broader transfer is from the [saturated support-codegree matrix](https://github.com/eliottcassidy2000/abstract-structures/blob/f811c924e0553b6dbb34fdd4408553ff90e30b78/abstract-concepts/clebsch-nested-support-ceilings-and-petersen-shell.md): preserve the incidence marks first, then test the kernel where the two-step information can still vary. This is a finite tensor contraction, not an analytic trace formula or a computation of an absolute shtuka.
