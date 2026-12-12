# Two overlapping tournament tilings, perpendicular seams, and matrix composition

This develops the marked [two-tiling dictionary](./paired_tilings_multiplication_wedge_20261209/README.md), the [fixed diagonal-seam cost](./hardy_marked_tiling_tensor_seam_rank_and_smith_20261212.md), and the [finite equality tensor used for matrix multiplication](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/OAI/LinearAlgebra/MatrixMultiplication/Tensor/ComplexMatrixTensor.lean). Interpret the perpendicular diagonal as the anti-diagonal. All claims distinguish a displayed Hamilton spine from an ordinary unmarked tournament class.

## 1. The n+2 chart is exact, with a shared spine and n shared short chords

Index matrix ports i,j from 1 through n. Use the Hamilton spine 0→1→···→n+1 on each of two copies. Put the upper weak-triangular entry A_ij, i≤j, on chord (i−1,j+1) in the first copy; put A_ji on the same chord in the second copy. These are exactly all the nonspine chords. The n entries with i=j give the length-two chords (i−1,i+1). They agree in the two copies; the longer chords are independent. Thus the paired chart is bijective with binary matrices. It is not a bijection to one tournament: for n>1 one marked tournament of order n+2 has only n(n+1)/2 independent free chords. Two copies with a common section are essential. The difference between this chart and two strict n+1 tilings is that the diagonal is duplicated and identified rather than stored externally.

There is an exact topological reading of the common section. Its one-skeleton is the spine plus the n length-two chords. Its cycle lattice has the n integral fundamental cycles (i−1,i,i+1,i−1) as a basis, each using its own chord once. Choose the bit convention 1 = a backwards chord. Then bit 1 means precisely that its three marked vertices are a directed cycle. In the **chosen seam complex**, fill exactly these directed triangles by 2-cells. This deletes exactly the corresponding basis classes from H₁, with no torsion; H₁ is free on the still-unfilled marked cycles. The marked free basis therefore reads every diagonal bit. Unmarked homology only counts how many bits survive. This is a deliberately chosen 2-complex on the seam, not path homology of the whole tournaments, and not the claim that graph gluing equals arithmetic by itself.

## 2. Thin edge states, contraction, and transport of the marks

View an entry as an edge weight from row port i to column port j. The elementary edge E_ij from one layer composes with E_kl from the next only if j=k; then it is E_il. Sum over all matching paths using the coefficient ring. Over F₂ that sum is path parity; over the integers it is an integer path count, and Boolean OR composition is a different semiring. With three registered layers associativity comes from the same marked three-step paths in either grouping. Closing the endpoints sums only loops (trace), so a discarded return can change a future observable. The common middle order must be tracked separately from the duplicate seam chords of either input.

Let J reverse the port order. Moving the shared tile diagonal onto the anti-diagonal is exactly the column change A↦AJ, so it gives an equally large exact chart. It is not multiplicative if each encoded matrix is then multiplied as though its middle order were unchanged:
```
(AJ) J (BJ) = (AB)J,       in contrast to (AJ)(BJ)=AJBJ.
```
More generally choose row and column frame changes independently per bank. With X=LAR^(-1) and Y=SB T^(-1), the registered product is X R S^(-1) Y=L(AB)T^(-1). Thus reflections at a shared boundary cancel when registered consistently; if the factors use different frames the relative transition is part of the contraction. This also makes sense with labelled semilinear operators: X times sigma(Y) for a Frobenius-semilinear left factor, carrying the same boundary transition with the appropriate sigma action.

## 3. The perpendicular seam is different if it is an erasure rule

Let P,Q be arbitrary permutation matrices with P_(i,pi(i))=1 and Q_(j,rho(j))=1. Delete those input seams, so A=A0+diag(a)P and B=B0+diag(b)Q, with the known A0,B0 zero on their respective seams. Then
```
AB = A0 B0 + diag(a)P B0 + A0 diag(b)Q
             + diag(a_i b_(pi(i))) P Q.
```
The nonlinear return sites form the matching PQ, given by rho∘pi, **not** necessarily the matching erased from either input. At a site of PQ both linear contributions vanish by the seam-zero conditions. Away from PQ the missing data enter only linearly. Equivalently the mixed difference in the two unknown strings is a disjoint family of coordinatewise ANDs after the boundary is registered. The normalized type law is that permutation-labelled single-wire seam channels compose in the permutation group, with separate diagonal weights. Reflection seams square back to reflexive seams.

Here is an exact bit-cost refinement. Fix A0,B0 and any output read mask. If it retains r sites of PQ, their 2r input coordinates must survive any joint **binary-linear** summary for exact output. Indeed a translation (u,v) in the kernel of the summary would change a retained quadratic a_i b_(pi(i)) by u_i b_(pi(i))+v_(pi(i)) a_i+u_i v_(pi(i)); that vanishes identically only if the two translation coordinates are zero. Fix those 2r coordinates in the kernel, then take the rank R of the linear correction on the remaining input variables and retained outputs not in PQ. The sharp number of binary-linear summary bits is exactly **2r+R**: a lower bound by that kernel, and an upper bound by sending those 2r tags and a basis of the remaining linear image. R is computed by the same pinned bipartite graph as in the reflexive chart, with the pinned quadratic endpoints deleted (a one-end remainder is a new pin). Nonlinear joint summaries can be cheaper; these are not circuit lower bounds.

For two anti-diagonal seams P=Q=J the return matching is the ordinary diagonal. If we erase the anti-diagonal **also in the output without realigning**, we still retain r=n for even n and r=n−1 for odd n. Already when A0=B0=0 this needs 2r linear bits (or r bits with an arbitrary joint encoder). With reflexive input and output erasures the same pure-seam example has no visible product at all. Thus the perpendicular presentation does not change registered multiplication, but it is a strictly different missing-data experiment. Both viewpoints should stay in the dictionary.

## Scope and next test

The local certificate for the absolute-shtuka direction is to retain the transition on the middle boundary, the marked return classes, and the integral or semilinear rule used on that same overlap. No absolute base, geometric descent datum across places, or height inequality follows from these finite charts. Next: test which cycle-class information survives an actual integral Frobenius change of chart, not only the permutation model above.

## Replay

The replay verifies 530 overlapping marked encodings, all 262,404 reflected products at sizes 1–3, and 260 selected masked-permutation systems at sizes 2–3 against the *literal* translation stabilizer of their output map.
```js
const M=(n,f)=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>f(i,j)));
const matrices=(n)=>Array.from({length:1<<(n*n)},(_,s)=>M(n,(i,j)=>s>>(i*n+j)&1));
const mul=(A,B)=>M(A.length,(i,j)=>A[i].reduce((a,x,k)=>a^(x&B[k][j]),0));
const Jtail=A=>M(A.length,(i,j)=>A[i][A.length-1-j]);
const eq=(A,B)=>A.flat().join('')===B.flat().join('');
const perms=A=>A.length?A.flatMap((v,i)=>perms(A.filter((_,j)=>i!==j)).map(p=>[v,...p])):[[]];
const xor=(A,B)=>M(A.length,(i,j)=>A[i][j]^B[i][j]);
function diagTimes(p,x){return M(p.length,(i,j)=>+(p[i]===j)*(x>>i&1));}
function rank(cols){const B=new Map();for(let c of cols)while(c){const i=31-Math.clz32(c);if(B.has(i))c^=B.get(i);else{B.set(i,c);break;}}return B.size;}
let enc=0,fold=0,tr=0;
for(let n=1;n<=3;n++){
 const xs=matrices(n),P=perms(Array.from({length:n},(_,i)=>i));
 for(const A of xs){
  const U={},L={};
  for(let i=0;i<n;i++)for(let j=i;j<n;j++){U[i+':'+(j+2)]=A[i][j];L[i+':'+(j+2)]=A[j][i];}
  const Z=M(n,(i,j)=>i<=j?U[i+':'+(j+2)]:L[j+':'+(i+2)]);
  if(!eq(A,Z)||Array.from({length:n},(_,i)=>i).some(i=>U[i+':'+(i+2)]!==L[i+':'+(i+2)]))throw Error('tiling');
  enc++;
  for(const B of xs){if(!eq(mul(Jtail(Jtail(A)),Jtail(B)),Jtail(mul(A,B))))throw Error('fold');fold++;}
 }
 for(const p of P)for(const q of P)for(let t=0;t<(n===3?5:16);t++){
  const A0=M(n,(i,j)=>p[i]===j?0:(t*17+i*11+j*13+t*i*j)>>((i+j)%4)&1);
  const B0=M(n,(i,j)=>q[i]===j?0:(t*7+i*17+j*19+t*i*j)>>((i+2*j)%4)&1);
  const keep=(i,j)=>((3*t+7*i+11*j+t*i*j)>>(j%3))&1;
  const V=[];for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(keep(i,j))V.push([i,j]);
  const output=z=>{const A=xor(A0,diagTimes(p,z)),B=xor(B0,diagTimes(q,z>>n));const C=mul(A,B);return V.reduce((s,[i,j],k)=>s|(C[i][j]<<k),0);};
  const pinned=new Set();for(let i=0;i<n;i++)if(keep(i,q[p[i]])){pinned.add(i);pinned.add(n+p[i]);}
  const D=Array.from({length:2*n},(_,i)=>i).filter(i=>!pinned.has(i));
  const bound=pinned.size+rank(D.map(i=>output(1<<i)^output(0)));
  const vals=Array.from({length:1<<(2*n)},(_,j)=>output(j));
  const kernel=vals.filter((_,u)=>vals.every((v,x)=>v===vals[x^u])).length;
  if(kernel!==(1<<(2*n-bound)))throw Error('sketch');tr++;
 }
}
console.log({enc,fold,tr});
```
