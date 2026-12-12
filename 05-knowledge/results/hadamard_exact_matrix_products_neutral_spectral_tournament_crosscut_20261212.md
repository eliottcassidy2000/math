# Exact ordered matrix multiplication by a two-seam spectral reading

The [parallel path cofactor](hadamard_parallel_seams_all_order_hidden_path_20261212.md) already sees products along ordered paths. With the [neutral clone observer](hadamard_neutral_extension_observer_parallel_seam_20261212.md), that can be sharpened: a weighted symmetric board over any even field reads an arbitrary ordered matrix product **exactly**, not as an approximation, not just as a leading asymptotic term, and without a palindromic contamination from the reversed product. A source and a sink have distinct physical roles.

## Realize a directed operator on a symmetric board

Let D be the directed layered operator of a product A_1···A_l, with n total layer labels and block D_(j−1,j)=A_j, all other blocks zero. Thus (D^l)_(source,sink) is the desired matrix product entry. Put S=diag(D,D^T) on two copies of F_q^n with hyperbolic pairing B((x,y),(u,v))=x^T v+y^T u. Then S is self-adjoint for B and B(v,Sv)=0 for every v. On the standard dot space of dimension 2n+1, the orthogonal complement of the all-ones vector is a nondegenerate alternating space (norm equals the square of the sum of coordinates). Transport S to that complement by a symplectic isometry, and put it equal to zero on the all-ones line. This gives a literal **symmetric zero-diagonal** matrix C. No directed arc is assigned two incompatible orientations: the first and dual lanes encode the adjoint pair in one physical symmetric matrix. Its characteristic polynomial is t^(2n+1), since D is nilpotent.

If u is the dual copy of the source vector and v the first copy of the sink, their transported vectors satisfy
```
u^T (tI−C)^(-1) v = t^(-l−1) (A_1···A_l)[source,sink].
```
The Laurent expansion is finite; precisely length l can reach that layer from the source. The two quadratic self-pairings for u and v against the resolvent are zero, since each full lane remains isotropic and invariant.

## Turn the two-lane reading into a literal mixed coefficient

For each of u,v put two new zero-diagonal vertices with the identical contact vector into C, and no edge among the four new vertices. Their Schur corrections cancel in pairs. Mark one vertex of each pair and link it by an independently switchable seam to its own isolated leaf. The full board has 2n+7 vertices. With both marks off the determinant is t^(2n+7). The normalized response at each marked vertex is t^(-1) (the above zero self-pairing), and the mutual resolvent entry is t^(-2)u^T(tI−C)^(-1)v. Each leaf's response is t^(-1).

Consequently the mixed coefficient of the two squared seam colors is
```
t^(2n+3) + t^(2n−2l−1) [(A_1···A_l)[source,sink]]².
```
The first term is the known product of the two singleton responses. Subtract it to get the exact square of the ordered entry times a known monomial. Squaring is injective over the field and cannot erase nonvanishing. Four literal switch settings obtain the mixed coefficient; the first three are explicit and independent of the input matrix entries. In particular the marker that distinguishes the roles of the two lanes is what lets AB and BA be read separately.

For a finite noncommutative polynomial, let directed corridors share the marked source and sink, branch through disjoint intermediate layers, and pad to a common length by identity layers. A weighted entrance implements each scalar coefficient. The directed entry is the sum of the words; the same symmetric construction reads its square. Thus a matrix identity over the chosen even field can be tested by such marked cross-cuts. This does not claim every identity of arbitrary rings is encoded at a single fixed finite palette, or that an unlabeled tournament count recovers the mark. Weighted symmetric boards here are the same finite matrix/cross-cut comparison model as the earlier seam results.

## Replay

Literal matrix products over F_8 of lengths 1–4, widths 1–3 and six trials per case; all seven nonzero spectral specializations are checked by independent determinant elimination on the physical symmetric board. 504 checks, 413 with nonzero readout. The formal Schur identity proves the full polynomial statement rather than relying on interpolation from these points.
```js
const q=8;function fmul(a,b){let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&q)a^=11;}return z;}const M=Array.from({length:q},(_,a)=>Array.from({length:q},(_,b)=>fmul(a,b))),I=M.map(x=>x.indexOf(1));
const dot=(x,y)=>{let z=x&y,r=0;while(z){z&=z-1;r^=1;}return r;};
function hyper(n){
 const X=[],Y=[],N=2*n+1;let W=Array.from({length:2*n},(_,i)=>(1<<i)^(1<<(N-1)));
 while(W.length){const u=W.shift(),j=W.findIndex(v=>dot(u,v)),v=W.splice(j,1)[0];
 X.push(u);Y.push(v);W=W.map(w=>w^(dot(w,v)?u:0)^(dot(w,u)?v:0));}
 return [X,Y];
}
function det(A,t){
 const B=A.map((r,i)=>r.map((x,j)=>x^(i===j?t:0)));let z=1;
 for(let i=0;i<B.length;i++){let j=i;while(j<B.length&&!B[j][i])j++;if(j===B.length)return 0;[B[i],B[j]]=[B[j],B[i]];const p=B[i][i];z=M[z][p];
  for(let j=i+1;j<B.length;j++){const c=M[B[j][i]][I[p]];for(let k=i;k<B.length;k++)B[j][k]^=M[c][B[i][k]];}
 }
 return z;
}
const mul=(A,B)=>A.map((r,i)=>r.map((_,j)=>r.reduce((v,x,h)=>v^M[x][B[h][j]],0)));
const pow=(t,e)=>{let z=1;for(let i=0;i<e;i++)z=M[z][t];return z;};
let seed=1069;const rnd=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed&7;};
let checks=0,nonzero=0;
for(const width of [1,2,3])for(const len of [1,2,3,4])for(let trial=0;trial<6;trial++){
 const n=width*(len+1),N=2*n+1, D=Array.from({length:n},()=>Array(n).fill(0));
 const K=Array.from({length:len},()=>Array.from({length:width},()=>Array.from({length:width},rnd)));
 for(let h=0;h<len;h++)for(let i=0;i<width;i++)for(let j=0;j<width;j++)D[h*width+i][(h+1)*width+j]=K[h][i][j];
 let i=rnd()%width,j=rnd()%width, target=K.reduce(mul)[i][j];
 const [X,Y]=hyper(n), C=Array.from({length:N+6},()=>Array(N+6).fill(0));
 for(let a=0;a<N;a++)for(let b=0;b<N;b++)for(let i=0;i<n;i++)for(let j=0;j<n;j++)if((((X[i]>>a)&(Y[j]>>b))^((X[i]>>b)&(Y[j]>>a)))&1)C[a][b]^=D[i][j];
 for(let a=0;a<N;a++)for(const [v,l] of [[Y[i],N],[X[len*width+j],N+2]])for(let u=0;u<2;u++)C[a][l+u]=C[l+u][a]=v>>a&1;
 for(let t=1;t<q;t++){
  let p=0;
  for(let s=0;s<4;s++){C[N][N+4]=C[N+4][N]=s&1;C[N+2][N+5]=C[N+5][N+2]=s>>1&1;p^=det(C,t);}
  const want=pow(t,2*n+3)^M[pow(t,2*n-2*len-1)][M[target][target]];
  if(p!==want)throw Error(JSON.stringify({width,len,t,p,want,target}));
  checks++;nonzero+=+(target!==0);
 }
}
console.log({checks,nonzero});
```
