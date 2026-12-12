# From the marked five-tournament cube to Paley(27) and a cubic discriminant

There are three distinct comparisons here: a marked cube isomorphism, a compatible ternary quotient, and a discriminant of a weighted tournament quotient. None identifies the physical seam objective with the unmarked metagraph.

## The two 64s and what path reflection forgets

In the [archived size-five chart](https://github.com/eliottcassidy2000/math/blob/ab671ad8fb85f5564e7753fff0ace885e1cc24bc/05-knowledge/results/radix9_64_two_twenty_reports_aliquot_metagraph_20261209.md), retain the directed spine 1→2→3→4→5. The six free chords are 13,14,15,24,25,35. The ordered formula (i,j)→(i,j−1) identifies them with the edges on {1,2,3,4}; the first three are a star. Put the three doubled seam types on that star and their corresponding singleton types on the opposite edges. A high population becomes a 1-bit. This identifies the two 64-element sets with single-coordinate edits, after choosing the seam labels.

The opposite pairs in chord order are (1,6),(2,5),(3,4). Their three pair sums give the 27 possible ternary words, as in the [seam pair-count observation](https://app.slack.com/archives/C0CR5PHT4LR/p1797097064987539). The archived path reflection r swaps positions 1↔6 and 2↔5, fixing positions 3,4. Thus it acts trivially on the pair counts. Six-bit complement sends each count z to 2−z, an involution with only the word 111 fixed. After folding this complement the quotient has 14 states. The archived 20 line-boundary states map onto those 14: eight quotient states have one line-boundary state above them and six have two.

For the [six bad sampler rays](https://github.com/eliottcassidy2000/math/blob/1da7e433e4f601bd534d082e75415b18b5038305/05-knowledge/results/shannon_erdos151_full_seam_exact_corner_sampling_envelope_20261212.md), the high mask is a nonempty proper subset of the doubled star. In this registration, path reflection carries **five of the six** failures to nonfailures, and fixes the sixth. Thus even an exact marked cube correspondence does not descend to an equality of the two objectives under their native symmetries. The six rays diagnose the *sampler*, not failure of the physical six-schedule optimum.

## A tournament carried by those 27 labels

Identify the ternary locations with the field F₃[θ]/(θ³−θ−1) in the normal basis (θ²,θ⁶,θ¹⁸), encoded 9,16,13 in ordinary least-significant-first ternary field coordinates. Orient x→y if y−x is a nonzero square. This is an additional, marked tournament structure on the quotient, not an assertion of canonicity. Rotating the three pair labels becomes x→x³, preserving arcs; count-complement z↦2−z negates and translates, reversing arcs. A transposition of labels cannot preserve all arcs when it moves vertices: a nontrivial involution would reverse an arc between two swapped vertices.

The bad one-spoke masks project to B=(9,16,13), and the bad two-spoke masks to (20,22,25)=T−B with T=2. Both triples are directed triangles by the Frobenius rotation. In this normal basis **all nine** arcs between the triangles go from one-spoke to two-spoke. Among the 18 choices of normal generator, that number of forward cross arcs is 0,3,6,9 with frequencies 3,6,6,3 respectively. The chosen six-state tournament shape is therefore not determined by the number 27 alone.

Now aggregate the 27 vertices by the coordinate sum modulo three. They form three cosets of the kernel of the field trace (up to a unit scalar). Their adjacency quotient, with entries counting outneighbors into the named coset, has first row (4,6,3) and is circulant. This is also a consequence of the Paley skew identity SSᵀ=27I−J. Indeed the quadratic-character correlation off the diagonal is −1: the conic z²=t(t−1) has q−1 solutions by the factorization (2t−1−2z)(2t−1+2z)=1. On the three-coset quotient the off-diagonal skew weights are δ and −δ. On the mean-zero plane its squared singular value is 3δ², so δ=±3. The two cross counts sum to 9 and differ by 3; the within-coset count is 4 by translation and antisymmetry. This is the actual role of 27 in the carrier, not a count of tournaments.

## The cubic and a Catalan slice

Subtract 4I from this quotient, and more generally put forward weight u and backward weight v on the cyclic three-vertex carrier. Then the characteristic cubic is

    f(X)=X³+aX+b,      a=−3uv,      b=−(u³+v³),
    −disc(f)=4a³+27b²=27(u³−v³)².

For Paley(27) one gets (u,v)=(6,3), hence (a,b)=(−54,−243) and disc(f)=−27·189². The cube/square expression involves b² (if b in the original expression is already the squared coefficient, this is exactly that convention).

**Integral converse.** A monic depressed integral cubic with a rational root and nonzero discriminant of square class −3 is of this weighted cyclic form for integers u,v. Write its integral root as r and its quadratic factor as X²+rX+c. The full discriminant is the quadratic discriminant times f′(r)². Thus r²−4c=−3k² with k rational. Integrality forces k integral (its reduced denominator squared divides 3), and reduction mod 4 gives r≡k mod 2. Then u=(r+k)/2, v=(r−k)/2 give the required factorization. Conversely the displayed identity and root u+v prove the other direction.

At discriminant exactly −27, this split integral packet has only X³−1 and X³+1: |u³−v³|=1 forces adjacent cubes at zero. The positive branch y²=X³+1 contains the Catalan pair (X,y)=(2,3); the packet classification selects the cubic but does not classify its integral points or reprove [Mihăilescu’s theorem](https://doi.org/10.1515/crll.2004.048). This is distinct from [Ramanujan’s marked four-in-27 2-torsion packet](https://app.slack.com/archives/C0CR5PHT4LR/p1797097115520349), which uses the irreducible cubic X³−X+1 and integer discriminant −23.

There is also an exact size-four limitation. For any unweighted tournament on four vertices, compress its adjacency A to the three-dimensional mean-zero space. From A+Aᵀ=J−I, doubling this compression and adding I leaves a skew operator, so the associated centered cubic always has b=0. Its a is 6−||S·1||²/4 for S=A−Aᵀ: it is 1 for the transitive class, 3 for either class with a dominating or dominated vertex and a cyclic triple, and 5 for the remaining class. Thus the four-vertex centered compression sees the 1/3/5 split but cannot produce the nonzero b of the 27-vertex quotient. The relevant data to retain are the markings or the weighted cyclic quotient, not just tournament size.

## Exact replay

```js
function cubeAudit(){
 const r=x=>[5,4,2,3,1,0].reduce((s,j,i)=>s|((x>>j&1)<<i),0),a=x=>63^x;
 const p=x=>[[0,5],[1,4],[2,3]].map(P=>P.reduce((s,i)=>s+(x>>i&1),0));
 const name=x=>Math.min(x,r(x),a(x),a(r(x)));
 const report=x=>Math.min(...[p(x),p(a(x))].map(z=>z[0]+3*z[1]+9*z[2]));
 const M=new Map,K=new Set, bad=x=>x>0&&x<7, exchanged=[];
 const b=Array(4).fill(0);
 for(let x=0;x<64;x++){const t=report(x);if(!M.has(t))M.set(t,new Set);M.get(t).add(name(x));K.add(p(x).join(""));
 if(bad(x)&&!bad(r(x)))exchanged.push(x);
 if(p(x).join("")!==p(r(x)).join(""))throw Error("reflection");}
 for(const S of M.values())b[S.size]++;
 return {ternary:K.size,folded:M.size,foldFiberHistogram:b,failSentToPass:exchanged};
}
function audit(){
 const V=Array.from({length:27},(_,i)=>[i%3,Math.floor(i/3)%3,Math.floor(i/9)]);
 const mod=x=>(x%3+3)%3, enc=z=>z.reduce((s,a,i)=>s+mod(a)*3**i,0);
 const add=(a,b)=>enc(V[a].map((x,i)=>x+V[b][i])), sub=(a,b)=>enc(V[a].map((x,i)=>x-V[b][i]));
 function mul(a,b){const c=Array(5).fill(0);for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]+=V[a][i]*V[b][j];
  for(let i=4;i>=3;i--){c[i-2]+=c[i];c[i-3]+=c[i];}return enc(c.slice(0,3));}
 const F=x=>mul(mul(x,x),x), sq=new Set(V.map((_,x)=>mul(x,x)).slice(1));
 const arc=(x,y)=>sq.has(sub(y,x)), sums={};let normals=0,witness;
 for(let x=1;x<27;x++){
   const B=[x,F(x),F(F(x))], T=add(add(...B.slice(0,2)),B[2]);
   const idx=V.map(w=>w.reduce((s,a,i)=>add(s,mul(a,B[i])),0));
   if(new Set(idx).size!==27)continue;normals++;
   const C=B.map(b=>sub(T,b)), L=Array.from({length:3},(_,j)=>idx.filter((_,i)=>V[i].reduce((a,b)=>a+b,0)%3===j));
   const mat=L.map(row=>L.map(col=>[...new Set(row.map(a=>col.filter(b=>arc(a,b)).length))]));
   const cross=B.map(a=>C.map(b=>+arc(a,b)));
   if(!witness)witness={B,C,T,mat,cross};
   const count=cross.flat().reduce((a,b)=>a+b,0);
   sums[count]=(sums[count]||0)+1;
 }
 return {normals,witness,sums};
}
const c=cubeAudit(),z=audit();
if(c.ternary!==27||c.folded!==14||JSON.stringify(c.foldFiberHistogram)!=="[0,8,6,0]"||
   JSON.stringify(c.failSentToPass)!=="[1,2,3,5,6]"||
   JSON.stringify(z.sums)!=='{"0":3,"3":6,"6":6,"9":3}'||
   JSON.stringify(z.witness.mat)!=="[[[4],[6],[3]],[[3],[4],[6]],[[6],[3],[4]]]")
 throw Error(JSON.stringify({c,z}));
console.log({c,z});
```
