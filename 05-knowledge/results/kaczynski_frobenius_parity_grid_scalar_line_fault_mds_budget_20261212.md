# Scalar-read fault budgets on the vector parity grid

[Hadamard's whole-token theorem](hadamard_frobenius_spc_grid_exact_whole_token_loss_budgets_20261212.md) protects all coordinates of a parity grid against lost tokens. Granularity matters: when individual scalar reads may be taken in different frames at different sites, the exact budget for a lost line plus scalar faults has a field-size dependence.

Work on an \(m\)-by-\(n\) grid, \(2\le m\le n\), of \(V=K^D\)-valued states, whose row and column sums are zero. The code is the entire vector parity code, i.e. D copies of the scalar parity code, not a collection with additional restrictions in some layers. At each site choose any fixed linearly independent scalar functionals and report their measurements. Count individual scalar measurements. Lose any one row or column, and allow up to e flagged scalar erasures and f incorrect scalar values among reports at other sites. Write \(s=e+2f\). The goal is to recover the entire original grid, including the deleted line.

**General result.** For \(1\le s\le D\), put \(K_0=(n-1)D\). The budget is at least \(m(K_0+s)\), and equality holds **exactly when** there is a linear length \(K_0+s\), dimension \(K_0\) code over K of distance \(s+1\). In particular extended Reed–Solomon columns give equality over a field of size \(q\) with \(q+1\ge K_0+s\); for \(s=1\) equality holds over every field. If \(s>D\) the task is impossible with independent local probes.

**Exact finite-field result for one wrong scalar or two scalar erasures.** For a field of size q and s=2, let R be the smallest integer \(2\le R\le D\) such that
\[
 (n-1)D+R \ \le\ \frac{q^R-1}{q-1}.
\]
Then the budget is exactly \(m((n-1)D+R)\); if no such R exists, recovery is impossible in this model. For example, a 2-by-2 binary grid of four scalar coordinates needs 14 reads, not the field-size-free lower bound of 12, and still saves two reads from the full 16.

## Reduction to one surviving line

After a row is lost, the surviving rows are independent vector parity words. For any assignment of those row words, its unique completion takes the missing row to be minus the other rows' columnwise sums; the missing row then also sums to zero. After a column is lost the same holds with axes exchanged. In particular a difference supported on the reports from one surviving row can realize any linear word of dimension \(K_0\), with the lost row supplying completion.

A bank must therefore induce a distance-\(\ge s+1\) linear code on each surviving row independently. Indeed two words at distance \(\le 2f+e\) can yield the same transcript after erasing up to e positions and allotting the remaining disagreements between the two error banks. Conversely this distance gives unique decoding. Singleton's bound here follows directly from deleting s output coordinates and counting: a row needs at least \(K_0+s\) reads. At equality every row is saturated and supplies the stated MDS code. Also the restriction to two sites in a row, placing x and −x there, always gives a nonzero difference observed in at most D+1 scalars: choose x in the kernel of all but at most one probe at the first site, with the second site supplying at most D. This rules out s>D.

For s=2, any row with \(K_0+R'\) independent output coordinates as a code length needs a rank-\(R'\) parity-check matrix with no zero columns or projectively equal columns: either such defect produces a word of weight at most two. Therefore its length is at most the number of projective points in \(K^{R'}\). The smallest eligible R gives the stated lower bound, and testing only R'≤D is enough because no site has more than D independent measurements.

## Lifting a line bank to the full grid

The following construction works for a redundancy \(R'\le D\), provided there is a palette of \(L=K_0+R'\) columns in \(Q=K^{R'}\) such that every s columns are linearly independent and it splits into n spanning blocks: one special block of size \(R'\), the others of size D.

Choose a quotient \(V\to Q\) with kernel H of dimension \(D-R'\). Color cell (i,j) by \(j-i\bmod n\). Every row uses all colors once and every column uses distinct colors. At a regular cell, lift its D columns from Q to a basis of V and observe the D coordinates in that basis. This lift is possible: choose any \(R'\) basis columns in Q and lift them with zero H part, then give the remaining columns distinct H-basis components. At the special color, observe only the \(R'\) quotient coordinates in its basis, leaving H unobserved.

Every row or column now has at most one partially observed cell. A candidate difference supported on at most s output coordinates projects under the line-sum equation to a combination of at most s distinct palette columns. The coefficients must vanish, so all measured differences vanish. With at most one H ambiguity left on the line, the original line-sum equation makes that difference vanish too. Thus all surviving lines have distance at least s+1, and the missing line is recovered from the other sums. The measurement count is \(mL\).

For general equality take \(R'=s\) and the parity-check columns of the necessary MDS code; every block of size at least s spans Q. For the Reed–Solomon sufficient condition take columns \((1,x,\ldots,x^{s-1})\) for distinct field elements and optionally the last standard basis vector (the point at infinity); each square determinant is a Vandermonde determinant, using s−1 rows if infinity is present.

For the field-sharp s=2 construction take \(R'=R\). In the degree-R field extension choose a generator \(\alpha\) of its multiplicative group. The projective points can be enumerated by the lines of \(\alpha^i\) for \(0\le i<(q^R-1)/(q-1)\). Any R consecutive representatives are a basis, since \(\alpha\) has degree R and scalar multiplication by \(\alpha^i\) is an invertible linear map. The first nR points split into n such bases; this many points exist because \(L\ge nR\). Assign one basis to the special block and pad each of the other n−1 bases up to D using fresh projective points, possible by \(L\) bounded by projective size. These blocks are all spanning, and any pair of distinct projective columns is independent. This proves attainment even when the MDS lower bound with s=2 cannot be met.

## Literal replay

This checks independent probe functionals on actual vector parity words, testing the rank after all s-coordinate punctures in each surviving line. The five examples give 2,427 line-puncture checks (including a binary palette requiring higher redundancy). The mathematics concerns the scalar read interface, not the physical whole-token model, and not global shtuka or height descent.

```js
function rank(A,q) {
 const M=A.map(r=>r.map(x=>(x%q+q)%q));if(!M.length)return 0;
 let k=0;for(let j=0;j<M[0].length&&k<M.length;j++){
  let i=k;while(i<M.length&&!M[i][j])i++;if(i===M.length)continue;
  [M[i],M[k]]=[M[k],M[i]];let v=1;while(v*M[k][j]%q!==1)v++;
  for(let h=j;h<M[0].length;h++)M[k][h]=M[k][h]*v%q;
  for(let l=0;l<M.length;l++)if(l!==k){const u=M[l][j];for(let h=j;h<M[0].length;h++)M[l][h]=(M[l][h]-u*M[k][h]+q*q)%q;}
  k++;
 }return k;
}
function inverseColumns(B,q){
 const d=B.length,M=Array.from({length:d},(_,i)=>[...B.map(x=>x[i]),...Array.from({length:d},(_,j)=>+(j===i))]);
 for(let j=0;j<d;j++){
  let i=j;while(i<d&&!M[i][j])i++;if(i===d)throw Error("bad basis");
  [M[i],M[j]]=[M[j],M[i]];let v=1;while(v*M[j][j]%q!==1)v++;
  for(let h=j;h<2*d;h++)M[j][h]=M[j][h]*v%q;
  for(let l=0;l<d;l++)if(l!==j){const u=M[l][j];for(let h=j;h<2*d;h++)M[l][h]=(M[l][h]-u*M[j][h]+q*q)%q;}
 }return M.map(x=>x.slice(d));
}
function audit(m,n,d,q,r,s,palette){
 const labels=Array.from({length:n},(_,j)=>j===0?r:d);
 const colors=labels.map((N,j)=>{
  const off=labels.slice(0,j).reduce((a,b)=>a+b,0);
  const B=palette.slice(off,off+N).map((v,h)=>[...v,...Array.from({length:d-r},(_,l)=>+(h===r+l))]);
  if(j===0)for(let h=r;h<d;h++)B.push(Array.from({length:d},(_,i)=>+(h===i)));
  return inverseColumns(B,q).slice(0,N);
 });
 let total=0,min=Infinity;
 function line(banks){
  const w=banks.length,K=(w-1)*d;
  const rows=banks.flatMap((bank,i)=>bank.map(a=>Array.from({length:K},(_,j)=>i===w-1?-a[j%d]:(j/d|0)===i?a[j%d]:0)));
  min=Math.min(min,rows.length);
  function all(i,left,del){
   if(!left){if(rank(rows.filter((_,i)=>!del.includes(i)),q)!==K)throw Error("loss");total++;return;}
   for(let j=i;j<=rows.length-left;j++)all(j+1,left-1,[...del,j]);
  }
  all(0,s,[]);
 }
 for(let i=0;i<m;i++)line(Array.from({length:n},(_,j)=>colors[(j-i+n)%n]));
 for(let j=0;j<n;j++)line(Array.from({length:m},(_,i)=>colors[(j-i+n)%n]));
 return {m,n,d,q,r,s,reads:m*((n-1)*d+r),min,tested:total};
}
function rs(q,s,L){return Array.from({length:L},(_,x)=>Array.from({length:s},(_,j)=>x===q?+(j===s-1):x**j%q));}
function bits(x,r){return Array.from({length:r},(_,j)=>x>>j&1);}
const choose = (m,n,d,q,s)=>audit(m,n,d,q,s,s,rs(q,s,(n-1)*d+s));
const rsCases=[choose(2,3,3,7,2),choose(3,4,2,7,2),choose(3,4,4,17,3),audit(2,3,3,2,1,1,Array.from({length:7},()=>[1]))];
let b=[];for(let v=1,i=0;i<7;i++){b.push(bits(v,3));v<<=1;if(v&8)v^=11;}
const p=[...b.slice(0,3),...b.slice(3,7)];
rsCases.push(audit(2,2,4,2,3,2,p));
console.log(rsCases);

```
