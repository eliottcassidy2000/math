# Sphere-coded endpoint checks lower the leaf exponent in exact-score hardness

**Result.** For every fixed positive integer \(h\) and every fixed \(\epsilon>0\), multicolored \(k\)-Clique reduces parsimoniously to exact unit-resize score on a compact lift with a star forest (including isolated sites) as eligible graph, at most **\(\lceil k/h\rceil+2\)** physical fiber sizes, and \(O_{k,h,\epsilon}(N^{h+2+\epsilon})\) explicit base vertices, where \(N\) bounds the size of each color class. Compact description in bits has the same exponent, with any fixed slack absorbed into \(\epsilon\). Thus for one color per register the exponent for the explicit leaves is \(3+\epsilon\). The alphabet bound matches [the isolated-reservoir proof](https://github.com/eliottcassidy2000/math/blob/94aa0b9291f0b477ffc3f0dea2913f5da723815a/research/ramanujan_erdos600_star_forest_exact_score_k_plus_two_alphabet_20261214.md); the gain here is in the size of the repeated-leaf encoding. This concerns remote exact scores, not the unrestricted Erdős #600 problem.

## One average identifies all incident endpoints

Put \(r=k-1\), and assume \(k\ge2\). For fixed dimension \(s\ge3\), choose \(m=\lceil(sN)^{1/(s-2)}\rceil+1\). The densest squared-norm layer of \(\{0,\ldots,m-1\}^{s}\) has at least \(N\) vectors: there are at most \(s(m-1)^2+1\le sm^2\) layers. Encode \(N\) vectors in base \(rm+1\), keeping their distinct labels \(\lambda(v)\) in \([0,U]\) for \(U=(rm+1)^s\). Reuse the same labels across different colors, not within a color. Enumerating the layer takes \(O_s(m^s)\) arithmetic operations.

If \(r\) labels, repetitions allowed, sum to \(r\lambda(v)\), all the digit sums are less than the radix, including the repeated right-hand label. The sum therefore holds in every vector coordinate. All vectors have the same norm, so the identity \(\sum_{i=1}^r\|v_i-v\|^2=0\) forces each \(v_i=v\). This is the same convexity as the original two moments, moved into the **label set** via [Behrend's spherical encoding](https://pmc.ncbi.nlm.nih.gov/articles/PMC1078964/), instead of charged anew in each equation. By taking fixed \(s\) sufficiently large, \(U=O_{k,h,\epsilon}(N^{1+\epsilon/(2h)})\).

Write \(u_j=1+x_j\in\{0,1,2\}\) for the deficit of a candidate vertex or edge. Let \(L=k+\binom{k}{2}\). Group candidates by vertex color and unordered edge color pair, making \(L\) groups, with weights \(P_j=b^{g(j)}\), \(b=L+1\), and target \(P_*=\sum_{g=0}^{L-1} b^g\). Once \(\sum_j u_j\le L\), equality \(\sum_j P_j u_j=P_*\) requires exactly one candidate at deficit one in each group, with no carries. It also gives the stronger conclusion \(\sum_j u_j=L\).

After that check, a color \(c\) has one selected vertex and exactly \(r\) selected edge endpoints. Use coefficients \(\lambda(\mathrm{endpoint})\) on incident edges and \(r(U-\lambda(v))\) on vertices of color \(c\), with unsigned target \(rU\). The resulting residual is in \([-rU,rU]\); it is zero exactly when every selected endpoint agrees with the selected vertex. Bundle up to \(h\) color residuals in radix \(C=rU+1\). Zero bundle implies zero in each slot by modular division. Prior to reading any of these bundles, extract the global group check: multiply the first color bundle by a modulus \(D>2L b^{L-1}\) and place the group residual in its lowest slot. Once \(\sum u_j\le L\), the global residual has magnitude less than \(D\). Reduction modulo \(D\) therefore enforces the group check **before** using the narrower residual bounds for the other slots. All unsigned coefficients stay nonnegative and are \(O_{k,h}(U^h)\). Re-express the \(d=\lceil k/h\rceil\) equations in \(x\) as \(\sum_j a_{ij}x_j=T_i\) by subtracting each row's coefficient sum from its target.

## Balance provides the bound before score reads the digits

Use the [original physical gain ledger](https://github.com/eliottcassidy2000/math/blob/17db613265c075264f14d3337a654562c1166496/research/erdos600_exact_score_fiber_alphabet_w1_hard_linear_clique_reduction_20261214.md) with the two-size saving of the isolated reservoirs, but reverse the candidate deficit convention as above. For large outer radix \(B\), give every candidate center size \(B^{d+1}\), and attach \(a_{ij}\) private leaves of size \(B^i-1\) in row \(i\). Each center–leaf edge has its own fixed size-one page. Let \(A=\sum_{ij}a_{ij}\) and \(M\) be the number of candidates. Add \(R=A+L-M\) isolated movable sites of center size. The group coefficients ensure each candidate has at least one leaf, so \(A\ge M\) and \(R\ge0\).

The gain is \(\sum_i B^i\sum_j a_{ij}x_j+(B^{d+1}+1)\sum_\ell y_\ell +\sum_{j\ell}x_jy_\ell\), with \(y_\ell\) leaf signs. Set its target to \(AB^{d+1}+\sum_iB^iT_i+A+\sum_iT_i\). For example \(B=100(1+A+M+R+\sum_i|T_i|)\) bounds every signed digit discrepancy strictly. Peel the outer digits modulo \(B\) to obtain all packed equalities and all \(y_\ell=+1\). This step does **not** unpack or assume any logical guard. The unit digit is then automatic. The isolated signs are each at least \(-1\); balance gives \(A+\sum_j x_j\le R\), hence \(\sum_j u_j\le L\). Now unpack the global check, then the color checks. The global check gives equality in the balance bound, so all isolated signs are uniquely forced to \(-1\). Conversely each clique gives exactly one such balanced move. The base triangles have private pages; the same unit-resize page-bound verification as in the original physical construction applies. There are \(d+2\) distinct sizes and \(O(M+A+R)=O_{k,h}(N^2 U^h)\) base sites, as claimed.

**What this packing cannot save.** Consider only an additive block checker that must independently reject every ordered pair of unequal \(h\)-tuples of endpoint labels. It must distinguish the \(N^h\) values of the separable map \((v_1,\ldots,v_h)\mapsto \sum_i f_i(v_i)\): if two sums coincide, use \(r\) repetitions of the second tuple's endpoint in each color and claim the first tuple for the selected vertices. Thus if all the \(f_i\) take integer values in \([0,K]\), \(hK+1\ge N^h\). This is a range lower bound for the independent scalar checker, not a size lower bound on all reductions or a statement about a different graph model.

## Archive braid

- [Guarded ternary allocation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-ternary-allocation/README.md): pay for a guard before interpreting a packed digit. Here physical balance gives the guard its small range even on invalid candidates.
- [Exact versus noisy trace](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md): a short integer trace is injective only on its promised inputs; give a separate failure and cost for dropping the promise.
- [Marked verification with unique auxiliary fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/tracks/ph-unique-fibers.md): helper signs must be uniquely forced, not merely give the correct yes/no answer. The analogy is parsimonious verification, not a hierarchy separation.

## Finite replay

The following checks the guard, the spherical average property with repetitions, and every three-color input graph with two vertices per class. It is a test of the logical reduction; the general physical-lift proof is above.

```js
console.log((() => {

// Check guard: all attainable group-deficit vectors up to 4 per group for k=3.
const k=3,L=6,b=7n,H=b**6n;
const powers=Array.from({length:L},(_,i)=>b**BigInt(i));
const target=BigInt(L)*H+powers.reduce((a,c)=>a+c,0n);
let guard=0;
for(let w=0;w<5**L;w++){
 let t=w,v=0n,yes=true;
 for(let i=0;i<L;i++){const u=t%5;t=Math.floor(t/5);v+=BigInt(u)*(H+powers[i]);yes&&=u===1;}
 if((v===target)!==yes)throw Error("guard");
 guard++;
}
// Four available labels on one 3-dimensional sphere, repeat terms allowed.
const vectors=[[1,2,3],[1,3,2],[2,1,3],[3,2,1]];
let averages=0;
for(let r=1;r<=5;r++){
 const B=BigInt(3*r+1), lab=vectors.map(v=>v.reduce((a,c,i)=>a+BigInt(c)*B**BigInt(i),0n));
 for(let w=0;w<4**r;w++){
  let t=w;const S=[];for(let i=0;i<r;i++){S.push(t%4);t=Math.floor(t/4);}
  const sum=S.reduce((a,j)=>a+lab[j],0n);
  for(let j=0;j<4;j++){
   if((sum===BigInt(r)*lab[j])!==S.every(i=>i===j))throw Error("sphere");
   averages++;
  }
 }
}
// Every three-color graph with two vertices per class, count guard-passing
// selections using the registers versus direct clique enumeration.
let graphs=0, witnesses=0;
const P=[[0,1],[0,2],[1,2]], lab=[1n+2n*7n+3n*49n,1n+3n*7n+2n*49n];
for(let g=0;g<4096;g++){
 let direct=0,read=0;
 for(let v=0;v<8;v++){
  const vs=[v&1,(v>>1)&1,(v>>2)&1];
  if(P.every(([a,c],i)=>g>>(4*i+2*vs[a]+vs[c])&1))direct++;
  for(let w=0;w<64;w++){
   const sums=[0n,0n,0n];let ok=true;
   for(let i=0;i<3;i++){
    const e=(w>>(2*i))&3,[a,c]=P[i];
    if(!(g>>(4*i+e)&1)){ok=false;break;}
    sums[a]+=lab[e>>1];sums[c]+=lab[e&1];
   }
   if(ok&&sums.every((s,j)=>s===2n*lab[vs[j]]))read++;
  }
 }
 if(read!==direct)throw Error("clique");
 graphs++;witnesses+=read;
}
return {guard,averages,graphs,witnesses};
})());
```

## Degree-four transfer: pin the balance wire without an extra fiber size

The [connected outerplanar cycle-wire realization](https://github.com/eliottcassidy2000/math/blob/a7fd313a5456b652d5939b9e43e592ea9d55ae8e/research/erdos600_exact_score_degree_four_cycle_wires_alphabet_k_plus_two_20261214.md) can use the same sparse sphere coefficients. Set \(x_j=2u_j-1\) now, as each wire is forced to carry a sign in \(\{-1,+1\}\). Thus a row \(\sum_j a_{ij}u_j=S_i\) has signed target \(T_i=2S_i-\sum_j a_{ij}\). Candidate wires all have a common even length \(W\ge4\); on the first register put \(3a_{1j}\) stations, and on every other register put \(a_{ij}\). Choose \(W\) large enough for these stations and fill the leftovers at the existing filler size.

Let \(q=2L-M\). If \(q\ne0\), use one balance wire of length \(|q|W\), with exactly one station of the **first existing register size** and the rest filler. Prescribe signed first register count \(3T_1-\operatorname{sgn}(q)\) and all other targets \(T_i\). The cycle-wire low digit forces every wire constant at \(\pm1\). The high digits recover signed size counts before unpacking logical constraints. Modulo 3 of the first signed size count now distinguishes the two signs of the balance wire and pins it to \(-\operatorname{sgn}(q)\); subtract it and divide by 3. This is necessary in this proof order: using unsigned budget first with a free balance wire would also allow \(\sum_j u_j=M-L\). If \(q=0\) omit the extra wire and target \(3T_1\) instead. In both cases balance fixes \(\sum_j u_j=L\) before the group and sphere checks. Each satisfying sign vector again gives exactly one move. No new size, degree, or page is required for the pin. The number of base sites is \(O((M+|q|)W)=O_{k,h}(N^2U^h)\), so the same exponent applies on connected outerplanar cap-one bases of degree at most four, with only even cycles eligible.
