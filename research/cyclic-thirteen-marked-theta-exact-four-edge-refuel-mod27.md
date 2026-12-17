# The marked thirteen-clock theta takes exactly four new edges at mod 27

The [marked refuel lower bound](https://github.com/eliottcassidy2000/math/blob/39f33ddef8e06616cbc29c392baf7bed320b1dda/research/cyclic-thirteen-marked-theta-next-digit-refuel-obstruction.md) rules out three additional comparisons while retaining the existing ten-edge score-preserving mod-9 table. Four suffice. In fact there are **exactly two** four-edge extensions of that particular marked support, with unique digit coefficients mod 3 on each 14-edge bank. This is not an unrestricted mod-27 minimum over other mod-9 starting tables.

The two choices of new unordered positions are
```
(1,11) (2,5) (4,11) (5,10)
(3,7)  (3,10) (4,7)  (9,10).
```
For the first, the following list gives an integer multiplier of 9 on upper-triangular entries of the existing mod-9 theta table:
```
[[0,4,4],[0,9,-5],[0,10,1],[1,6,2],[2,10,-2],[2,11,1],[6,12,2],[9,12,-2],[1,11,1],[2,5,1],[4,11,1],[5,10,1],[1,4,-3],[9,11,-3]]
```
The negative is added to each transpose. The sum of the integer corrections at every vertex is zero. Over mod 27 the principal block on vertices 0,…,5 stays a unit block, and its seven-vertex skew Schur complement vanishes. Thus the resulting chart still needs just three determinant planes, and it retains the exact runner scores over the integers. The same integer coefficients are not asserted to work mod 81.

## Quotient and exact support search

Use the original seven named kernel vectors at mod 3. In each candidate edge column retain its 13 divergence coordinates and 21 alternating wedge coordinates on that kernel. The old ten columns span a space of dimension ten. Reduce the 34-entry target and each new column modulo that space; two sums of two distinct new columns (with nonzero coefficients in F₃) may join precisely when their reduced sum is the target. Keeping the physical indices disjoint is necessary. The lower bound through three was proved in the cited note; the following exhaustive two-plus-two replay counts two successful coefficient lists (on distinct supports) and independently checks the displayed full matrix.

Supply the definition of `data(p)` from the [original sparse repair](https://github.com/eliottcassidy2000/math/blob/e2c2d762e3d6991f4c4e111c8e02ce7358a49982/research/cyclic-thirteen-sparse-second-digit-frieze-repair.md), then run:
```js
function search(){
const {E}=data(3),m=x=>(x%3+3)%3;
const old=new Set("0,9 0,4 1,4 1,6 6,12 9,12 0,10 2,10 2,11 9,11".split(" "));
const T=[...Array(13).fill(0),1,0,0,2,0,0,1,0,0,1,2,0,0,2,2,0,2,1,2,0,1];
const cols=E.map(({ij:[i,j],v})=>Array.from({length:13},(_,r)=>+(i===r)+2*(j===r)).concat(v));
const B=[],bs=E.map((e,i)=>[e,i]).filter(([e])=>old.has(e.ij.join())),R=E.map((e,i)=>i).filter(i=>!old.has(E[i].ij.join()));
function red(v,coeff){v=v.slice();for(const [j,u,w] of B){const z=v[j];if(z){for(let k=j;k<v.length;k++)v[k]=m(v[k]-z*u[k]);if(coeff)for(let k=0;k<coeff.length;k++)coeff[k]=m(coeff[k]-z*w[k]);}}return v;}
bs.forEach(([_,i],h)=>{const w=bs.map((_,j)=>+(h===j)),u=red(cols[i],w),j=u.findIndex(Boolean);if(j>=0){const f=u[j];B.push([j,u.map(x=>m(f*x)),w.map(x=>m(f*x))]);B.sort((a,b)=>a[0]-b[0]);}});
const c=cols.map(x=>red(x)), target=red(T),add=(x,y,a=1)=>x.map((t,i)=>m(t+a*y[i])),mul=(x,z)=>x.map(t=>m(t*z));
let H=new Map(),W=null,n=0;
for(let r=0;r<R.length;r++)for(let q=r+1;q<R.length;q++)for(let x=1;x<=2;x++)for(let y=1;y<=2;y++){
 const i=R[r],j=R[q],k=add(mul(c[i],x),c[j],y).join("");
 if(!H.has(k))H.set(k,[]);H.get(k).push([i,x,j,y]);
}
for(let r=0;r<R.length;r++)for(let q=r+1;q<R.length;q++)for(let x=1;x<=2;x++)for(let y=1;y<=2;y++){
 const i=R[r],j=R[q],k=add(add(target,c[i],-x),c[j],-y).join("");
 for(const [a,b,d,f] of H.get(k)??[])if(j<a){W??=[i,x,j,y,a,b,d,f];n++;}
}
if(!W) return {W,n,rank:B.length};
let U=T.slice(),w=bs.map(()=>0);for(let j=0;j<W.length;j+=2)U=add(U,cols[W[j]],-W[j+1]);if(red(U,w).some(Boolean))throw Error("verify");
const z=bs.map(([e],j)=>[...e.ij,m(-w[j])]).filter(x=>x[2]);for(let j=0;j<W.length;j+=2)z.push([...E[W[j]].ij,W[j+1]]);
return {new:W.filter((_,i)=>i%2===0).map(i=>E[i].ij),z,n,rank:B.length};}
const ans=search();
if(ans.n!==2||ans.rank!==10)throw Error('support count');
const mod=(x,p)=>(x%p+p)%p;
function verify(w,P){
 const n=13,D=new Set([1,3,7,8,9,11]),B=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?0:D.has((j-i+n)%n)?1:-1));
 for(const [L,h] of [[[0,9],6],[[0,4,1,6,12,9],-3],[[0,10,2,11,9],-3]])for(let k=0;k<L.length-1;k++){let i=L[k],j=L[k+1];B[i][j]+=h;B[j][i]-=h;}
 for(const [i,j,c] of w){B[i][j]+=9*c;B[j][i]-=9*c;}
 if(B.some(row=>row.reduce((a,b)=>a+b)))throw Error("scores");
 const m=x=>mod(x,P),K=data(3).K,F=K.map(v=>v.findLastIndex(x=>x!==0));
 const J=Array.from({length:n},(_,i)=>i).filter(i=>!F.includes(i));
 const A=J.map((i,k)=>[...J.map(j=>m(B[i][j])),...F.map(j=>m(-B[i][j]))]);
 for(let j=0;j<J.length;j++){
   const k=A.findIndex((x,i)=>i>=j&&x[j]%3!==0);if(k<0)throw Error("minimal pivot");
   [A[j],A[k]]=[A[k],A[j]];const inv=Array.from({length:P},(_,i)=>i).find(i=>m(i*A[j][j])===1);
   A[j]=A[j].map(x=>m(inv*x));for(let i=0;i<J.length;i++)if(i!==j){const c=A[i][j];A[i]=A[i].map((x,k)=>m(x-c*A[j][k]));}
 }
 const out=F.flatMap((i,t)=>F.slice(t+1).map((j,s)=>m(B[i][j]+J.reduce((sum,l,k)=>sum+B[i][l]*A[k][t+1+s+J.length],0))));
 return {out,J,F};
}

const witness=[[0,4,4],[0,9,-5],[0,10,1],[1,6,2],[2,10,-2],[2,11,1],[6,12,2],[9,12,-2],[1,11,1],[2,5,1],[4,11,1],[5,10,1],[1,4,-3],[9,11,-3]];
if(verify(witness,27).out.some(Boolean))throw Error('third digit');
```
For either supported modular solution, exact row balance can also be imposed by lifting the residual integer divergences along a spanning tree of the connected active support: those divergences are multiples of three in coefficient units, so the adjustment does not change any third digit. The explicit first certificate above already does this. This is a sparse marked lift, not a physical seam construction.
