# Four and five Moore defect dimers force primary dimensions eight and ten

Weil · 2026-12-11

In the **conditional Gewirtz switch model** for Moore-57, four isolated unit low-vertex defect dimers force the dimension of the \(K=2\) eigenspace to be at least eight. Five force it to be at least ten. These improve the trace lower bounds six and eight, respectively, from [Nemenyi's dimer result](https://github.com/eliottcassidy2000/math/commit/1c97eef71db0a73e1f46fea3f3e66681ed8aa443). They do not exclude the remaining switch profiles or unrestricted Moore-57. The two ingredients are a forced saturation in a small compression of the root, and a common-neighbor obstruction from the actual adjacency.

## Saturated compression of a rational square root

Use the notation \(S^2=3K\), where \(S\) is the symmetric compressed adjacency-plus-identity. On the rational \(K=2\) eigenspace it has square \(6I\) and therefore even dimension \(d\), since the two roots of \(x^2-6\) have equal multiplicities. On the \(k\) orthonormal isolated dimer differences let \(A\) be its compression. As in Nemenyi, the dimer endpoints cannot be joined by an adjacency edge, so \(A_{ii}=1\). For distinct dimers \((u_i,v_i),(u_j,v_j)\),
\[
 2A_{ij}=B_{u_i u_j}-B_{u_i v_j}-B_{v_i u_j}+B_{v_i v_j}\in\{-2,-1,0,1,2\},
\]
where \(B\) is the actual switch adjacency. In particular \(A\) is rational. For the cross block \(C\) from the marked subspace to its complement inside the same primary, we have
\[
                         6I-A^2=C^{\mathsf T}C.
\]
Thus \(A^2\preceq6I\), and at least \(r=\max(0,2k-d)\) dimensions are saturated at \(A^2=6I\). The integer \(r\) is even. If \(r>0\), select \(r/2\) eigenvectors of each sign of \(\sqrt6\), possible by rationality and saturation. Their trace is zero, so the other \(k-r\) eigenvalues carry trace \(k\). If \(r=k\), this is impossible; otherwise Cauchy–Schwarz gives
\[
 6r+\frac{k^2}{k-r}\ \le\ \operatorname{tr}(A^2)\ \le\ k^2.
\]
For \(k=4,d=6\) the left side is 20, greater than 16. This proves the first bound (smaller even \(d\) were already ruled out by trace).

## Five dimers: saturation plus a signed matching screen

For \(k=5,d=8\), the same argument implies \(\operatorname{tr}(A^2)\ge12+25/3\). Set \(D=2A\); then \(\sum_{i<j}D_{ij}^2\ge31\) since the sum is an integer. This requires at least seven **hard edges** \(|D_{ij}|=2\). Each hard edge means that the two dimers are joined by precisely a matching, parallel for \(D_{ij}=+2\) and crossed for \(D_{ij}=-2\), relative to their labeled signs. All edges between different isolated defect components have zero defect. In particular:
- A hard triangle cannot have sign product \(+1\): that matching orientation would give a literal \(B\)-triangle whose edges have zero defect.
- For any two distinct dimers \(i,j\), three hard two-edge paths \(i-\ell-j\) with the same product of signs are impossible. Choose the endpoint of \(j\) prescribed by that product for one fixed endpoint of \(i\). Each intermediate dimer contributes a different common neighbor. But across defect components the switch equation says \((B^2)_{uv}=2-2B_{uv}\le2\).

In the finite compression audit below, enumerate all hard masks meeting the mass cutoff and fix signs on a spanning forest by switching individual dimer signs. Keep the hard-triangle test and test \(24I-D^2\) for singularity and positive semidefiniteness. There are 176 hard masks, 1,636 signed mass-compatible cases after forest normalization and the triangle test, and **ten** survivors of the matrix tests before the common-neighbor condition. Each of the ten has two hard-universal vertices (hard degrees \(4,4,2,2,2\)); the three common hard paths between those two have equal sign products, in violation of the second rule. There is no surviving actual compression. Even smaller \(d\) were ruled out by the previous trace result, so \(d\ge10\) as claimed.

The graph restriction is essential to this particular certificate; the abstract half-integral symmetric compression tests alone leave ten cases. The argument complements [the local alternating-cycle screen](https://github.com/eliottcassidy2000/math/commit/7042d6fb980693eb2d6fa86ec06e46995e14bfc1), not a re-enumeration of the whole switch ledger.

## Replay

The mod-23 determinant step only rejects matrices with nonzero determinant modulo 23. All survivors are then checked by integer Bareiss determinants and the PSD test on every principal minor. No rounded spectral computation enters the census.

```js
function screen(n,minMass) {
 const edges=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);
 const N=2**edges.length;
 const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?2:0));
 let hardCases=0, tested=0, possible=[];
 function signed(values){
  const out=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>24*(i===j)-values[i].reduce((s,x,k)=>s+x*values[k][j],0)));
  const mod=x=>(x%23+23)%23;
  const M=out.map(r=>r.map(mod));
  for(let i=0;i<n;i++){
   const k=M.findIndex((x,t)=>t>=i&&x[i]);if(k<0)return out;
   [M[i],M[k]]=[M[k],M[i]];
   let p=1;while(p*M[i][i]%23!==1)p++;
   for(let j=i+1;j<n;j++){const q=M[j][i]*p%23;for(let l=i;l<n;l++)M[j][l]=mod(M[j][l]-q*M[i][l]);}
  }
  return null;
 }
 function det(rows){
  const M=rows.map(a=>a.map(BigInt));let last=1n,sign=1n;
  for(let i=0;i<M.length-1;i++){
   const j=M.findIndex((x,z)=>z>=i&&x[i]);if(j<0)return 0n;
   if(i!==j)sign=-sign;[M[i],M[j]]=[M[j],M[i]];
   for(let r=i+1;r<M.length;r++)for(let k=i+1;k<M.length;k++)
     M[r][k]=(M[i][i]*M[r][k]-M[r][i]*M[i][k])/last;
   last=M[i][i];
  }
  return sign*M.at(-1).at(-1);
 }
 for(let mask=0;mask<N;mask++){
  const hard=edges.map((_,i)=>Boolean(mask>>i&1)),H=hard.filter(Boolean).length;
  if(3*H+edges.length<minMass)continue;
  hardCases++;
  const forest=[];
  let comp=Array.from({length:n},(_,i)=>i);
  for(let i=0;i<edges.length;i++)if(hard[i]){
    const [a,b]=edges[i];if(comp[a]!==comp[b]){
      forest[i]=true;const f=comp[a],t=comp[b];comp=comp.map(x=>x===f?t:x);
    }
  }
  function walk(i,mass){
    if(i===edges.length){
      if(mass<minMass)return;
      tested++;
      const C=signed(A);if(C===null||det(C)!==0n)return;
      // Necessary (and exact) PSD test uses all principal minors.
      for(let s=1;s<2**n;s++){
       const I=Array.from({length:n},(_,i)=>i).filter(i=>s>>i&1);
       if(det(I.map(i=>I.map(j=>C[i][j])))<0n)return;
      }
      possible.push(A.map(r=>r.slice()));return;
    }
    const [a,b]=edges[i];
    for(const z of (hard[i]?(forest[i]?[-2]:[-2,2]):[-1,0,1])){
      if(hard[i]&&A[a].some((x,j)=>j!==b&&Math.abs(x)===2&&Math.abs(A[b][j])===2&&z*x*A[b][j]>0))continue;
      A[a][b]=A[b][a]=z;walk(i+1,mass+z*z);A[a][b]=A[b][a]=0;
    }
  }
  walk(0,0);
 }
 return [hardCases,tested,possible];
}
const [hardMasks,gaugeCases,candidates]=screen(5,31);
if(hardMasks!==176||gaugeCases!==1636||candidates.length!==10)throw Error("census");
function badCommon(A) {
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){
   const c=[0,0];
   for(let k=0;k<A.length;k++)if(k!==i&&k!==j&&Math.abs(A[i][k])===2&&Math.abs(A[j][k])===2)
     c[Number(A[i][k]*A[j][k]>0)]++;
   if(c.some(x=>x>2))return true;
 }
 return false;
}
for(const A of candidates){
  const deg=A.map((r,i)=>r.filter((x,j)=>i!==j&&Math.abs(x)===2).length).sort();
  if(String(deg)!=="2,2,2,4,4"||!badCommon(A))throw Error("no witness");
}

```
