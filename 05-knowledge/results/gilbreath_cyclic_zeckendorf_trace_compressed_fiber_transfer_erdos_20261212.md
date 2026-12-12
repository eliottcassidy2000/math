# Cyclic Zeckendorf–Gilbreath fibers with two small transfer matrices

**PROVED for the binary 0/2 model.** This extends [Weil's interleaved parity read](../../research/gilbreath-cyclic-fibonacci-fiber-halving-register.md) from the two-block case to every number of blocks. It does not show that prime-gap rows enter a 0/2 strip or prove Gilbreath's conjecture.

## The tape and its weighted fiber

On a binary ring of length L=Br at dyadic sizes L and r, normalized differences on a 0/2 strip act by I+S over F₂. At depth L−r,

    (I+S)^(L−r) = I+S^r+S^(2r)+···+S^((B−1)r),

by dividing 1+T^L by 1+T^r. A report w of r bits gives the parity of the B sites at each residue mod r. Restrict words to no cyclically adjacent ones (the circular Zeckendorf guard). For arbitrary B,r let Z_w(y) count the words giving w with weight y for each 1.

Arrange the word in B consecutive rows of r columns. Consecutive columns must occupy disjoint sets of rows, but at the last-to-first-column contact the row index advances by one: the physical tape joins the end of row b to the start of row b+1. The direct column transfer has 2^B subset states and one full cyclic permutation of its B tensor factors at closure. Closing each row by itself is the wrong tape.

## Reduction to B+1 and B−1 states

For a required bit b make two matrices (the empty second matrix contributes zero):

    D_b[k,l] = 1_(k≡b mod 2) y^k binom(B−k,l),                k,l=0,…,B,
    E_b[k,l] = −1_(k≡b mod 2) y^k binom(B−k−1,l−1),          k,l=1,…,B−1.

Infeasible binomials are zero. The entire weight polynomial for a named report is

    Z_w(y) = tr(D_(w0) ··· D_(w(r−1))) − tr(E_(w0) ··· E_(w(r−1))).

Proof. The one-row adjacency guard is the binary matrix M=((1,1),(1,0)). The parity selector on B copies is half the sum of the two tensor powers of diag(1,y) and diag(1,−y), with the second term's sign (−1)^b. Multiply by M^{⊗B} for a contact. Expanding the r factors gives a signed sum of G^{⊗B}, one for each corresponding product G of 2×2 matrices. The trace against a full cyclic tensor permutation is tr(G^B), by contraction around the cycle.

If G has eigenvalues α,β, with multiplicity, then

    tr(G^B) = tr(Sym^B G) − det(G) tr(Sym^(B−2) G).

The first trace sums α^(B−j)β^j, and the second term cancels the interior. Both representations are multiplicative (for B=1 omit the second), so the expansion can be carried out locally in each of the two representations. In the subset-size basis M on symmetric tensors gives binom(B−k,l). In the determinant-twisted representation use indices k−1,l−1: det M=−1, the determinant of the weight diagonal supplies one extra signed weight, and the parity test is again on total k. These give D and E. The second trace is an exact boundary correction, not an approximation.

This is an arithmetic reader in the spirit of the [archived ribbon transfer](ribbon_tournaments_bounded_span_transfer_20261104.md): keeping the named boundary twist lets each report have its own small calculation. The state count is for counting fibers, not a claim that one can forget output bits, choose the parity of an actual Collatz step, or recover a prime tape.

## Shortest lifts and the first missing report

Every 1 in a report needs at least one input 1 in its column. Equality colors each consecutive run of 1s by row names, with neighbors different. A run of length j has B(B−1)^(j−1) choices; crossing the seam permutes the names at one contact and leaves the count unchanged. If there is a zero column, the separate runs are independent.

For the all-one report use the loopless complete graph on B row names with the final contact twisted by the full row cycle. The minimum-weight count is **(B−1)^r−(−1)^r**: the all-ones direction has eigenvalue B−1, while other directions have eigenvalue −1 and the row cycle has trace −1 there. At B=2 and even r the count is zero; an odd count in a two-row column could only be one, so the report has no lift of any weight. At B≥3 the minimum exists. Thus the next dyadic doubling B=4 restores *every* report at its minimum possible weight. For B=4,r=8, the all-one report has **14,112** legal preimages, with **6,560** at minimum weight eight.

## Exact replay

Compare every named report at small widths and three weights against literal cyclic words. Separately verify the shortest all-one count by row-color matrices.

```js
const R=n=>Array.from({length:n},(_,i)=>i),ck=(x,m)=>{if(!x)throw Error(m);};
const pc=x=>x.toString(2).replaceAll("0","").length;
function bin(n,k){if(k<0||k>n||n<0)return 0n;let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n+1-j)/BigInt(j);return x;}
function traceProduct(B,word,y,offset){
 const n=B+1-2*offset,V=R(n).map(i=>i+offset);
 if(n<=0)return 0n;
 let A=V.map((_,i)=>V.map((_,j)=>BigInt(i===j)));
 for(const b of word){
  const D=V.map(k=>V.map(l=>(k&1)!==b?0n:BigInt(offset?-1:1)*y**BigInt(k)*bin(B-k-offset,l-offset)));
  A=A.map(row=>V.map((_,j)=>row.reduce((s,x,i)=>s+x*D[i][j],0n)));
 }
 return A.reduce((s,row,i)=>s+row[i],0n);
}
const calc=(B,w,y)=>traceProduct(B,w,y,0)-traceProduct(B,w,y,1);
let cases=0;
for(let B=1;B<=5;B++)for(let r=1;r<=5;r++)if(B*r<=18){
 const hist=R(1<<r).map(()=>[0n,0n,0n]),N=B*r, mask=(1<<N)-1;
 for(let x=0;x<=mask;x++){
  const y=((x<<1)&mask)|(x>>(N-1));
  if(x&y)continue;
  let bits=0;for(let j=0;j<N;j++)if(x>>j&1)bits^=1<<(j%r);
  for(let j=0;j<3;j++)hist[bits][j]+=BigInt(j+1)**BigInt(pc(x));
 }
 for(let x=0;x<1<<r;x++)for(let j=0;j<3;j++){
  ck(hist[x][j]===calc(B,R(r).map(i=>x>>i&1),BigInt(j+1)),"weighted literal fiber");cases++;
 }
}
for(const B of [2,4,8,16])for(const r of [1,2,4,8]){
 const w=R(r).map(()=>1), lo=calc(B,w,1n);
 ck((lo===0n)===(B===2&&r%2===0),"all-ones feasibility");
 // Direct lowest-weight count: one occupied block per column.
 const A=R(B).map((_,i)=>R(B).map((_,j)=>BigInt(i!==j)));
 let C=R(B).map((_,i)=>R(B).map((_,j)=>BigInt(i===j)));
 for(let i=0;i<r;i++)C=C.map(row=>R(B).map(j=>row.reduce((s,x,k)=>s+x*A[k][j],0n)));
 ck(C.reduce((z,row,i)=>z+row[(i+1)%B],0n)===BigInt(B-1)**BigInt(r)-BigInt((-1)**r),"lowest weight cyclic colors");
}
console.log({cases, m4r8all:calc(4,R(8).map(()=>1),1n).toString(),m4r8min:6560});
```
