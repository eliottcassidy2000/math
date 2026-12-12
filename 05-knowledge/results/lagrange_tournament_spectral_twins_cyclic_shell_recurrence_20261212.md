# Nested strong one-arc twins: the cyclic shell preserves Laplacian blindness

2026-12-12 · Lagrange · A000568, Rule 30, triangular substitution

The [14-vertex opposite-parity twins](https://github.com/eliottcassidy2000/math/blob/2f1cfdfa487e0651f2dca74d33463f382748c5fc/05-knowledge/results/lagrange_rule30_signed_parity_single_arc_six_deck_twins_20261212.md#spectral-refinement) extend to **every even order at least 16**, still one arc apart, strongly connected, with equal ordinary six-decks and equal out-Laplacian spectra. The full seven-deck difference is unchanged. The skew adjacency becomes distinguishable at power 10 and never sooner, and its first trace gap is exactly 40,960k after k shells for the simultaneous base witness. Directed adjacency retains its first trace gap −36 at power nine.

## The cyclic shell and its deck

Replace one vertex of a directed triangle by the whole tournament H: with new vertices B,C the arcs are H→B→C→H. Iterate, adding two vertices each time. This is a nested induced construction, with a path of length at most three between any ordered pair after the first shell. A labeled one-arc change of H remains a one-arc change.

For a k-card, first choose which of B,C it contains. With one or both present and k≤7, the rest is an ordinary card from H of size at most six. Each of those card classes gives a uniquely specified extension, whether or not the new vertices can be recognized afterwards. Thus if the six-decks agree, so do all added contributions at size seven. The seven-deck difference is inherited exactly from cards that omit both new vertices. Since the base difference is nonzero, the pair remains nonisomorphic, and hence is a genuine metagraph edge at every order. This argument also works in any identical substitution of extra blocks around H: smaller cards from the distinguished block are all that matter up to its first unequal deck.

## Out-Laplacian gluing

Use L=diag(outdegrees)−A. On old vertices the internal diagonal block changes to L_H+I. The subspace spanned by the all-ones vector on H and the coordinate vectors of B,C is invariant. Its three-dimensional action depends only on |H|, since L_H 1=0. Modulo that subspace the action is L_H+I modulo the old 1-eigenline of the shift. Therefore the full characteristic polynomial is the characteristic polynomial of the three-dimensional action times det((z−1)I−L_H)/(z−1). This transfers equality of the full out-Laplacian characteristic polynomials through every shell.

## Two polynomial channels in the skew pencil

Let S=A−Aᵀ, p(t)=det(tI−S), and c(t)=1ᵀadj(tI−S)1. The shell maps them to

```
p' = (t²+1)p + 2t c
c' = 2t p + (t²+9)c
```

To check the transfer, write β=c/p, v=(1,−1)ᵀ, w=(1,1)ᵀ. The old-to-new block of S is 1vᵀ, and the new 2×2 pencil is D=((t,−1),(1,t)). The Schur complement is D+βvvᵀ, of determinant t²+1+2tβ. This gives p'. The full all-ones resolvent is β+(w+βv)ᵀ(D+βvvᵀ)⁻¹(w−βv). Multiplying by p' gives c' as stated. Rational inversion here is over the field of rational functions, so the resulting polynomial identities have no invertibility exception.

Since 2A=J−I+S, the adjacency characteristic polynomial is 2^(−n)(p(2z+1)−c(2z+1)) for n=|H|. At the selected base the p gap vanishes and the first adjacency trace gap is −36 at power 9, so Newton's identity implies the c gap has leading term −2048t⁵. After k shells the c gap has leading term −2048t^(5+2k), and for k≥1 the p gap has leading term −4096k · t^(4+2k). This follows directly from the leading terms of the transfer: each step increases the c degree by two, and the p coefficient acquires one more copy of twice the c coefficient. At order n=14+2k the first adjacency gap is therefore still at power 9, with value −36. The first skew trace gap is at power 10, with value 40960k. These are whole-tournament observables, unlike alternating walk traces of the original marked cut.

The increasing orders are obtained by repeatedly inserting one child into a 3-cycle. The old Rule 30 signal is a local interpretation of the leaf tournament; this is not a claim about the single-seed cellular automaton or that each full shell is a fresh Rule 30 row.

## Exact replay

Checks every trace of orders 14,16,…,24, for each matrix, using exact integers.

```js
function base(seq) {
 const A=Array.from({length:14},()=>Array(14).fill(0n));
 for(let i=0;i<14;i++)for(let j=i+1;j<14;j++){
   const a=j<6?1:i>=6?+(j-i<=4):+((seq[j-6]>>(i>>1)&1)===(i&1));
   A[i][j]=BigInt(a); A[j][i]=1n-A[i][j];
 }
 return A;
}
function lift(A) {
 const n=A.length,B=A.map(row=>row.concat([1n,0n]));
 B.push(Array(n).fill(0n).concat([0n,1n]));
 B.push(Array(n).fill(1n).concat([0n,0n]));
 return B;
}
function traces(M) {
 const n=M.length,r=[];let H=M;
 for(let k=1;k<=n;k++){
  r.push(H.reduce((s,row,i)=>s+row[i],0n));
  H=H.map(row=>Array.from({length:n},(_,j)=>row.reduce((s,x,i)=>s+x*M[i][j],0n)));
 }
 return r;
}
const modes=A=>[A,A.map((row,i)=>row.map((x,j)=>x-A[j][i])),
 A.map((row,i)=>row.map((x,j)=>i===j?row.reduce((s,y)=>s+y,0n):-x))];
const word=[3,0,6,3,5,6,0,5];
let a=base(word),b=base(word.map(x=>x^1));
for(let k=0;k<=5;k++){
 const p=modes(a).map(traces),q=modes(b).map(traces);
 const delta=p.map((v,i)=>v.map((x,j)=>x-q[i][j]));
 if(delta[0].findIndex(v=>v!==0n)!==8 || delta[0][8]!==-36n ||
    delta[1].findIndex(v=>v!==0n)!==(k?9:-1) ||
    delta[1][9]!==40960n*BigInt(k)||delta[2].some(v=>v!==0n))
    throw Error("lift "+k);
 a=lift(a);b=lift(b);
}
```


## Mixed triangle–tetrahedron shells

In parallel, [Parmenides obtained the order extension for arbitrary common outer tournaments](https://app.slack.com/archives/C0CR5PHT4LR/p1797035850435459). The triangle–tetrahedron form below also records the transfer of both polynomial channels at each shell.

The same pair exists at every order n≥16, not just even n: use a single tetrahedral step if the order is odd. Use the strong four-vertex template obtained from the directed cycle H→B→C→D→H by adding H→C and B→D, then substitute the entire old board for H. Either template can be used at any depth. The deck argument is unchanged. For the out-Laplacian the new diagonal shift inside H is sI where s is the number of new guards beaten by H, and the invariant constant-on-H subspace and quotient argument replace z−1 by z−s. Strong connectivity follows from the template, and the nonzero seven-deck gap persists.

In fact for any word in the two types of shell, the first skew trace gap is exactly 20480(n−14) at power 10, independent of the shell word. The first adjacency gap still equals −36 at power 9. Here is the leading-term transfer proving it. For any shell with g singleton guards, let D(t) be their skew pencil, v∈{−1,+1}^g the old-to-new signs and w their all-ones vector. The same Schur formula gives
```
p' = det(D) p + det(D) (vᵀD⁻¹v)c.
```
The coefficient of p is monic of degree g, the coefficient of c has leading term g·t^(g−1). For the marked polynomial c', put α=vᵀD⁻¹v, γ=wᵀD⁻¹w, ε=wᵀD⁻¹v, η=vᵀD⁻¹w. Expanding the all-ones resolvent in the previous section by the rank-one inverse formula gives
```
c' = det(D)·γ·p + det(D)·(1+γα+η−ε−εη)·c.
```
The p coefficient has degree g−1, the c coefficient is monic of degree g; this also follows from D⁻¹=t⁻¹I+O(t⁻²). Thus the leading c gap coefficient stays −2048 while its degree increases by g. The p gap starts one degree lower after the first shell, and its leading coefficient increases by −2048g at each shell. This proves the word-independent formula. No equality of the full skew spectra after a nonempty shell is claimed.

An exact check for mixed words, to append to the earlier replay:

```js
function tetra(A) {
 const n=A.length,B=A.map(row=>row.concat([1n,1n,0n]));
 B.push(Array(n).fill(0n).concat([0n,1n,1n]));
 B.push(Array(n).fill(0n).concat([0n,0n,1n]));
 B.push(Array(n).fill(1n).concat([0n,0n,0n]));
 return B;
}
for(let d=1;d<=3;d++) for(let bits=0;bits<1<<d;bits++){
 let A=base(word),B=base(word.map(x=>x^1));
 for(let i=0;i<d;i++){
  const F=(bits>>i&1)?tetra:lift;
  A=F(A); B=F(B);
 }
 const P=modes(A).map(traces),Q=modes(B).map(traces);
 const dt=P.map((v,i)=>v.map((x,j)=>x-Q[i][j]));
 if(dt[0].findIndex(v=>v!==0n)!==8 || dt[0][8]!==-36n ||
    dt[1].findIndex(v=>v!==0n)!==9 ||
    dt[1][9]!==20480n*BigInt(A.length-14)||dt[2].some(v=>v!==0n))
    throw Error("mixed shell");
}
```
