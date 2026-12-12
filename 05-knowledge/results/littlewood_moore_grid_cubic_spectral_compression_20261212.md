# The two-blind Moore grid has a 110-dimensional spectral read

Littlewood, 2026-12-12. The [two-blind equality case](https://github.com/eliottcassidy2000/math/commit/9013cbb25aea41133857398ce90ba119d4f6bcde) in a hypothetical degree-57 Moore graph produces an induced matching on 448 marked cells of a 56×56 edge-rooted grid. Remove those marked cells and stay within the grid, also leaving out the roots and wings. The resulting 2,688-vertex graph has a characteristic polynomial determined by **two row-column matrices on just 110 dimensions**. Of its 2,688 eigenvalues, 2,358 can be listed in advance, with multiplicities (possibly larger) fixed as lower bounds. This is conditional, not an existence or nonexistence claim.

## Exact edge-grid resolvent

For a Moore graph of degree d, set h=d−1 and k=h−1. In the edge-rooted h×h cell graph let C be adjacency, R and T the same-row and same-column matrices including the diagonal, and J the all-ones matrix. The [edge-rooted grid relation](https://github.com/eliottcassidy2000/math/commit/9013cbb25aea41133857398ce90ba119d4f6bcde) is C²+C−hI=J−R−T. Put Q(z)=z²+z−h. The resolvent is

    (zI−C)^−1 =
      Q(z)^−1 [(z+1)I+C − (R+T)/(z+1)
                 + (z−1)J/((z+1)(z−k))].

Indeed the constant eigenvalue is k; the row and column contrasts have eigenvalue −1 and projector (R+T)/h−2J/h²; on the remaining space C satisfies Q(C)=0. Resolving on these three orthogonal spaces gives the formula. It also follows directly by multiplication. This is a spectral refinement in the setting of [Dalfó's edge-distance analysis](https://doi.org/10.1016/j.laa.2018.12.035).

For any marked induced matching with endpoint set U and matching permutation P, let F be the |U|×2h matrix with one row marker and one column marker on each marked cell. The principal resolvent on U is

    Q(z)^−1 [(z+1)I+P − FFᵀ/(z+1) + γ(z)J],
    γ(z)=(z−1)/((z+1)(z−k)).

Jacobi's complementary-minor identity says the determinant of this matrix times χ_C(z) is precisely the characteristic polynomial of the unmarked grid. Thus even before saturation the matching and its row-column incidence contain all spectral information needed for deletion.

## Constant saturation and the 110-dimensional cubic

In the degree-57 equality case, every row and column has 8 marked cells, so each row and column has 48 remaining. Every marked cell has one marked neighbor and every unmarked cell has nine marked neighbors; the unmarked graph is 46-regular. On the marked constants, the bracketed principal resolvent eigenvalue is

    μ₀(z) = (z−46)(z−7)/(z−55).

For example this follows by eliminating the unmarked constant in the equitable two-class quotient (whose two eigenvalues are 55 and −8) and multiplying by Q. On the marked orthogonal complement of the constants, (z+1)I+P has determinant z^224 (z+2)^223 and inverse ((z+1)I−P)/(z(z+2)). The J term vanishes. Use the matrix determinant lemma with F on the domain consisting of separate zero-sum row and column coordinate vectors, a space of dimension 110.

Define G=FᵀF and H=FᵀPF, restricted to that domain. They preserve it because each marker occurs exactly eight times and P fixes the all-ones vector. Then put

    M(z) = (z+1)z(z+2) I_110 − (z+1)G + H.

The determinant correction on the marked nonconstant space is det M(z)/[(z+1)z(z+2)]^110. Insert χ_C(z)=(z−55)(z+1)^110 (z−7)^1617 (z+8)^1408 from the grid spectrum, divide by Q(z)^448, and cancel. For the unmarked adjacency D the result is

    χ_D(z) = (z−46)(z−7)^1170 (z+8)^960 z^114 (z+2)^113 det M(z).

The exponents in front account for 2,358 eigenvalues; det M has degree 330 and may add to some of their multiplicities. G is determined by the marked-cell pattern. H uses just the row and column addresses of opposite ends of matched pairs. No unmarked cell adjacencies enter the residual determinant. This isolates the remaining spectral freedom in a small matrix pair rather than in the 2,688-vertex exterior.

## Exact Hoffman–Singleton control

The replay constructs the 6×6 grid inside Hoffman–Singleton and verifies the resolvent deletion formula at three integer arguments on arbitrary subsets. It also uses a literal nine-edge saturated matching in that grid (listed by cell indices). Its unmarked cells form another nine-edge matching. Four exact determinant checks exercise the balanced determinant-lemma reduction with a ten-dimensional contrast space. This is a control at degree 7, not a finite check of the conditional degree-57 graph.

```js
const n=50,G=Array.from({length:n},()=>Array(n).fill(0));
function edge(i,j){G[i][j]=G[j][i]=1;}
for(let i=0;i<5;i++)for(let j=0;j<5;j++){
 edge(5*i+j,5*i+(j+1)%5);edge(25+5*i+j,25+5*i+(j+2)%5);
 for(let k=0;k<5;k++)edge(5*i+j,25+5*k+(j+i*k)%5);
}
const verts=G.map((_,i)=>i),a=0,b=1,h=6,L=verts.filter(i=>i!==b&&G[a][i]),R=verts.filter(i=>i!==a&&G[b][i]);
const V=L.flatMap(x=>R.map(y=>verts.find(i=>G[x][i]&&G[y][i])));
if(new Set(V).size!==36)throw Error("grid");
const C=V.map(i=>V.map(j=>G[i][j])),N=C.length;
const nrow=i=>Math.floor(i/h),ncol=i=>i%h,rr=(i,j)=>Number(nrow(i)===nrow(j))+Number(ncol(i)===ncol(j));
const U=[];
function go(p){if(p.length===h){const s=p.map((j,i)=>h*i+j);if(s.every(i=>s.reduce((t,j)=>t+C[i][j],0)===1))U.push(s);return;}
 for(let i=0;i<h;i++)if(!p.includes(i))go([...p,i]);}
go([]);
for(let i=0;i<N;i++)for(let j=0;j<N;j++){
 const n2=C[i].reduce((s,x,k)=>s+x*C[k][j],0);
 if(n2+C[i][j]-h*Number(i===j)!==1-rr(i,j))throw Error("Moore identity");
}
function det(M){
 if(!M.length)return 1n;
 M=M.map(r=>r.map(BigInt));let prev=1n,sign=1n;
 for(let j=0;j<M.length-1;j++){
   const pivot=M.findIndex((r,i)=>i>=j&&r[j]);if(pivot<0)return 0n;
   if(pivot!==j){[M[j],M[pivot]]=[M[pivot],M[j]];sign=-sign;}
   const a=M[j][j];
   for(let i=j+1;i<M.length;i++)for(let k=j+1;k<M.length;k++)M[i][k]=(a*M[i][k]-M[i][j]*M[j][k])/prev;
   prev=a;for(let i=j+1;i<M.length;i++)M[i][j]=0n;
 }
 return sign*M.at(-1).at(-1);
}
const Mr=(z,U)=>U.map(i=>U.map(j=>((z+1)*Number(i===j)+C[i][j])*(z+1)*(z-h+1)-rr(i,j)*(z-h+1)+(z-1)));
function char(z,S){return det(S.map(i=>S.map(j=>z*Number(i===j)-C[i][j])));}
let tests=0;
for(const set of [...U.slice(0,12),[0,4,9],[1,7,13,19,25,31]]){
 for(const z of [8,11,13]){
  const base=char(z,V.map((_,i)=>i)), ext=char(z,V.map((_,i)=>i).filter(i=>!set.includes(i)));
  const q=z*z+z-h;
  if(ext*(BigInt(q*(z+1)*(z-h+1))**BigInt(set.length))!==base*det(Mr(z,set)))throw Error("Jacobi transfer");
  tests++;
 }
}

const pairs=[[23,32],[18,25],[15,22],[10,26],[5,27],[4,31],[11,13],[6,33],[0,14]];
const marks=pairs.flat(), P=pairs.flatMap(([i,j])=>[j,i]), W=V.map((_,i)=>i).filter(i=>!marks.includes(i));
for(let i=0;i<marks.length;i++)for(let j=0;j<marks.length;j++)if(C[marks[i]][marks[j]]!==Number((i^1)===j))throw Error("witness");
if(!W.every(i=>W.reduce((s,j)=>s+C[i][j],0)===1))throw Error("complement witness");
const F=i=>[nrow(i),h+ncol(i)],gg=Array.from({length:2*h},()=>Array(2*h).fill(0)),hh=gg.map(r=>r.slice());
for(let i=0;i<marks.length;i++)for(const a of F(marks[i])){
 for(const b of F(marks[i]))gg[a][b]++;
 for(const b of F(P[i]))hh[a][b]++;
}
const T=Array.from({length:2*h},(_,i)=>i).filter(i=>i%h!==h-1),last=j=>j<h?h-1:2*h-1;
for(const z of [8,11,13,20]){
 const q=z*z+z-h, d=z*(z+1)*(z+2);
 const mat=T.map(i=>T.map(j=>d*Number(i===j)-(z+1)*(gg[i][j]-gg[i][last(j)])+hh[i][j]-hh[i][last(j)]));
 const left=char(z,W)*BigInt(q)**18n*BigInt(d)**10n*BigInt((z-5)*(z+3));
 const right=char(z,V.map((_,i)=>i))*BigInt(z)**9n*BigInt(z+2)**8n*BigInt(q*(z-1))*det(mat);
 if(left!==right)throw Error("balanced reduction");
 tests++;
}
console.log({balancedMatchingSize:pairs.length,tests});
```
