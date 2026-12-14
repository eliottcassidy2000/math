# Dihedral support charts from relative difference sets, and a Paley lift obstruction

The exact 24-site support witness in the [small-width ceiling ledger](https://github.com/eliottcassidy2000/math/blob/149f407cda875150113576629b735e9b52a98a0d/research/erdos151_four_shells_degree_five_support_17_18_20261214.md) uses the **known** relative difference set {0,1,2,4,9} in Z/12, listed as Example 2.4(iv) by [Jungnickel](https://doi.org/10.4153/CJM-1982-018-x). The new dictionary here is how the forbidden subgroup turns into the whole named zero-codegree graph, plus a parity certificate excluding the next odd-index Paley lift.

## From a missing subgroup to a defect chart

In Z/(2m) take k residues R whose ordered differences are twice each outside {0,m}, with no difference m. Necessarily k(k−1)=4(m−1). On two copies of Z/(2m), put the m-antipodal matching in each copy and join a first-copy i to second-copy j when j−i lies in R. This gives a degree-(k+1), triangle-free, K₂,₃-free graph on 4m sites. For any two sites in one copy the codegree is the ordered-difference count, except that the antipodal pair is already adjacent and has codegree zero. Across the two copies, a pair has codegree two precisely at offsets R+m, and zero elsewhere. The cross zero-codegree **nonedges** are exactly the offsets outside R∪(R+m). They are unions of complete 2×2 blocks on antipodal pairs, indexed by the m−k omitted offsets modulo m. This preserves the names of the missing offsets instead of averaging them away.

For k=5,m=6, the unique omitted offset modulo 6 gives six disjoint squares. For the next candidate through k=9, counting forces k≡0 or 1 mod4. The order-two character gives a necessary square: k if m is odd, k−4 if m is even. This rules out k=8,m=15; k=4,m=4 fails the direct eight normalized lifts; k=5 is the known example. The k=9,m=19 case has k square and still fails, by a stronger test.

## The 19-position Paley set cannot lift

A projected bank P in Z/19 must be a cyclic (19,9,4) difference set, since each projected nonzero difference receives two presentations from each of its two lifts. The exact projection replay below finds all 18 such banks containing zero. They are the zero-containing translates of the nonzero quadratic residues and their negatives, so it suffices to check P={1,4,5,6,7,9,11,16,17}. The use of a field row is like the archive's [Clebsch XOR chart](https://github.com/eliottcassidy2000/abstract-structures/blob/ec4b3da8d5571ffea1b4225d73697cd42ae97fc4/abstract-concepts/open-wedge-constraint-matching/clebsch-extension-rigidity.md): the labels make the missing comparisons explicit.

Since 19 is odd, use the split representation Z/38 ≅ Z/19 × Z/2. A lift selects a sign bit x_p for each p∈P. For every nonzero offset d, among the four pairs (p,p+d) inside P exactly two must cross signs. In particular the mod-two sum of those four sign differences vanishes. The nine resulting row masks (one for each ±d pair) are
```
402, 78, 312, 240, 163, 23, 356, 141, 329
```
in the displayed P order. They have rank eight over F₂. Thus the only sign assignments satisfying even these parity checks are constant; these give zero crossing pairs rather than two and are impossible. This excludes a cyclic (19,2,9,2) lift and hence the associated 76-vertex chart, **not** general 76-vertex support graphs. The next admissible cyclic size from the order-two test is k=13, m=40; the addendum excludes it by a single cycle, without a lift search.

## Replay of projections and parity rank

```js
const m=19,k=9,P=[1,4,5,6,7,9,11,16,17],C=new Uint8Array(m),S=[0],got=[];
function go(n){
 if(S.length===k){got.push(S.reduce((z,x)=>z|1<<x,0));return;}
 for(let a=n;a<=m-(k-S.length);a++){
  let ok=true;
  for(const b of S){C[a-b]++;C[m-a+b]++;if(C[a-b]>4||C[m-a+b]>4)ok=false;}
  if(ok){S.push(a);go(a+1);S.pop();}
  for(const b of S){C[a-b]--;C[m-a+b]--;}
 }
}
go(1);
const expected=new Set();
for(const d of [1,-1])for(const s of P)expected.add(P.reduce((z,x)=>z|1<<((d*(x-s)+m)%m),0));
if(got.length!==18||expected.size!==18||got.some(x=>!expected.has(x)))throw Error("projected banks");
const rows=[];
for(let d=1;d<=9;d++){
 let z=0;for(let i=0;i<P.length;i++){const j=P.indexOf((P[i]+d)%m);if(j>=0)z^=(1<<i)|(1<<j);}rows.push(z);
}
const B=new Uint16Array(9);let rank=0;
for(let x of rows)for(let i=8;i>=0;i--)if(x>>i&1){
 if(B[i])x^=B[i];else{B[i]=x;rank++;break;}
}
if(rank!==8||String(rows)!=="402,78,312,240,163,23,356,141,329")throw Error("parity rank");
```


## The next candidate fails on a four-cycle

For k=13 the parameter equation gives m=40. A cyclic lift would project to a (40,13,4) difference set. [Đoković's small-order normal-form table](https://arxiv.org/pdf/0707.2173#page=6) lists one affine type, represented by
```
0,1,2,4,5,8,13,14,17,19,24,26,34.
```
This projection contains the full coset {4,14,24,34} of the order-four subgroup. That property is invariant under affine equivalence. The four directed +10 differences around this coset exhaust all projected +10 presentations, since the difference multiplicity is four. In a lift to Z/80 each of these four edge differences must be either 10 or 50. Summing around the actual lifted four-cycle must give zero. If t of the four are 50, their sum is 40(1+t), so t must be odd. But a relative lift requires exactly two of each difference, i.e. t=2. Contradiction.

This is the carry version of the parity test: for odd m the index-two cyclic cover splits and the equations are homogeneous; here the lift around the projected cycle has an odd carry, while balanced signs require an even one. It blocks the putative 160-site dihedral chart from this cyclic relative difference set, not other graphs of that order. No claim about the first larger cyclic construction is made.
