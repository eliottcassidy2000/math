# The two minimum mod-27 theta continuations separate at mod 81

The [exact four-edge mod-27 refuel](https://github.com/eliottcassidy2000/math/blob/e779274e4d8e4e5d2fdfc0b24214aff145d207b5/research/cyclic-thirteen-marked-theta-exact-four-edge-refuel-mod27.md) has two alternatives. Retaining their exact third-digit tables and preserving all runner scores, the first needs **two** new comparisons at modulus 81, and the second needs **three**. The first has exactly one minimum extension and the second has exactly three, over the two respective marked fourth-digit problems. Thus the two mod-27 choices are not equally good for later use. The better branch has 16 active comparisons at mod 81; the separate [unmarked 15-edit all-digit construction](https://github.com/eliottcassidy2000/math/blob/23b8c7ba1fffe1ee5a7f21eac90cc8520e98e968/research/cyclic-thirteen-all-digit-score-preserving-star-rank-repair.md) is not contradicted, because it need not retain this mod-9 table.

For the first branch the unique new positions are **(0,11), (1,9)**. For the second one minimum extension is **(1,12), (2,3), (2,6)**. Here are exact balanced coefficient arrays in upper-triangular orientation. At each stage add the stated multiple times 9 or 27 to the previous integer table, starting with the original ten-edge theta at mod 9.
```
branch 1, add 9: [[0,4,4],[0,9,-5],[0,10,1],[1,6,2],[2,10,-2],[2,11,1],[6,12,2],[9,12,-2],[1,11,1],[2,5,1],[4,11,1],[5,10,1],[1,4,-3],[9,11,-3]]
branch 2, add 9: [[0,9,-1],[0,10,1],[1,4,-1],[1,6,1],[2,10,-2],[2,11,2],[6,12,1],[9,11,-2],[9,12,-1],[3,7,1],[3,10,-1],[4,7,-1],[9,10,2]]
branch 1, add 27: [[0,9,5],[1,4,2],[1,6,1],[1,11,1],[4,11,2],[6,12,1],[9,11,2],[9,12,-1],[0,11,-5],[1,9,-4]]
branch 2, add 27: [[0,9,-2],[0,10,2],[1,4,-2],[2,10,-4],[3,7,2],[4,7,-2],[6,12,2],[9,10,2],[9,12,-4],[1,12,2],[2,3,2],[2,6,2]]
```
Both coefficient rows sum to zero at every vertex in the skew orientation, not only in the residue ring. The principal pivot on vertices 0,…,5 has unit determinant at both precisions and the seven-vertex Schur complement vanishes modulo 81 for the listed completions.

## Exact test and replay

Compute the Schur complement of each starting chart at mod 81, divide by 27, and negate mod 3. The result is the next 21-entry alternating target on the mod-3 kernel. The six principal pivot coordinates remain invertible, so the other seven specify the original free-column kernel basis in increasing order. Adjoin 13 score coordinates to the target and the columns. Reduction by the fourteen old positions leaves a sparse sum problem of rank 14 for each support. Hash all pairs of distinct new edges with nonzero coefficients, also including singletons and zero; the complementary-pair search now exhausts all extensions through size four. Different splits of a solution are deduplicated by their sorted physical edge and coefficient list.

Supply `data(p)` from the [original sparse replay](https://github.com/eliottcassidy2000/math/blob/e2c2d762e3d6991f4c4e111c8e02ce7358a49982/research/cyclic-thirteen-sparse-second-digit-frieze-repair.md).
```js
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

function search(w,support){
const {E}=data(3),m=x=>(x%3+3)%3;
const old=new Set(support);
const T=[...Array(13).fill(0),...verify(w,81).out.map(x=>m(-x/27))];
const cols=E.map(({ij:[i,j],v})=>Array.from({length:13},(_,r)=>+(i===r)+2*(j===r)).concat(v));
const B=[],bs=E.map((e,i)=>[e,i]).filter(([e])=>old.has(e.ij.join())),R=E.map((e,i)=>i).filter(i=>!old.has(E[i].ij.join()));
function red(v,coeff){v=v.slice();for(const [j,u,w] of B){const z=v[j];if(z){for(let k=j;k<v.length;k++)v[k]=m(v[k]-z*u[k]);if(coeff)for(let k=0;k<coeff.length;k++)coeff[k]=m(coeff[k]-z*w[k]);}}return v;}
bs.forEach(([_,i],h)=>{const w=bs.map((_,j)=>+(h===j)),u=red(cols[i],w),j=u.findIndex(Boolean);if(j>=0){const f=u[j];B.push([j,u.map(x=>m(f*x)),w.map(x=>m(f*x))]);B.sort((a,b)=>a[0]-b[0]);}});
const c=cols.map(x=>red(x)), target=red(T),add=(x,y,a=1)=>x.map((t,i)=>m(t+a*y[i])),mul=(x,z)=>x.map(t=>m(t*z));

const list=[[c[0].map(()=>0),[]]];
for(let i of R)for(let x=1;x<=2;x++)list.push([mul(c[i],x),[i,x]]);
for(let ii=0;ii<R.length;ii++)for(let jj=ii+1;jj<R.length;jj++)for(let x=1;x<=2;x++)for(let y=1;y<=2;y++){const i=R[ii],j=R[jj];list.push([add(mul(c[i],x),c[j],y),[i,x,j,y]]);}
const H=new Map();for(const [v,S] of list){const k=v.join("");if(!H.has(k))H.set(k,[]);H.get(k).push(S);}
let best=5,W=null,all=new Map();
for(const [v,S] of list)for(const U of H.get(add(target,v,-1).join(""))??[]){
 const z=S.length/2+U.length/2;if(z>best)continue;
 const pairs=[];let dupe=false;for(const a of [S,U])for(let i=0;i<a.length;i+=2){if(pairs.some(x=>x[0]===a[i]))dupe=true;pairs.push([a[i],a[i+1]]);}if(dupe)continue;
 if(z<best){best=z;all=new Map();}pairs.sort((a,b)=>a[0]-b[0]);all.set(JSON.stringify(pairs),pairs);W=pairs;
}
if(best===5)return {best,rank:B.length};
let U=T.slice(),f=bs.map(()=>0);for(const [i,x] of W)U=add(U,cols[i],-x);if(red(U,f).some(Boolean))throw Error("verify");
const cnew=bs.map(([e],j)=>[...e.ij,m(-f[j])]).filter(x=>x[2]).concat(W.map(([i,x])=>[...E[i].ij,x]));
return {best,rank:B.length,n:all.size,new:W.map(([i,x])=>[...E[i].ij,x]),cnew};
}
const W0=[[0,4,4],[0,9,-5],[0,10,1],[1,6,2],[2,10,-2],[2,11,1],[6,12,2],[9,12,-2],[1,11,1],[2,5,1],[4,11,1],[5,10,1],[1,4,-3],[9,11,-3]], W1=[[0,9,-1],[0,10,1],[1,4,-1],[1,6,1],[2,10,-2],[2,11,2],[6,12,1],[9,11,-2],[9,12,-1],[3,7,1],[3,10,-1],[4,7,-1],[9,10,2]];
const S0=["0,9","0,4","1,4","1,6","6,12","9,12","0,10","2,10","2,11","9,11","1,11","2,5","4,11","5,10"], S1=["0,9","0,4","1,4","1,6","6,12","9,12","0,10","2,10","2,11","9,11","3,7","3,10","4,7","9,10"];
const B0=[[0,9,5],[1,4,2],[1,6,1],[1,11,1],[4,11,2],[6,12,1],[9,11,2],[9,12,-1],[0,11,-5],[1,9,-4]], B1=[[0,9,-2],[0,10,2],[1,4,-2],[2,10,-4],[3,7,2],[4,7,-2],[6,12,2],[9,10,2],[9,12,-4],[1,12,2],[2,3,2],[2,6,2]];
const ans=[search(W0,S0),search(W1,S1)];
if(ans.map(a=>[a.best,a.n,a.rank].join()).join('|')!=='2,1,14|3,3,14')throw Error('search');
for(const [w,b] of [[W0,B0],[W1,B1]]){
 const M=new Map(w.map(([i,j,x])=>[[i,j].join(),x]));
 for(const [i,j,x] of b)M.set([i,j].join(),(M.get([i,j].join())??0)+3*x);
 const z=[...M].map(([k,x])=>[...k.split(',').map(Number),x]);
 if(verify(z,81).out.some(Boolean))throw Error('fourth digit');
}
```

The assertion is about these two prescribed third-digit charts and their marked extensions, not the optimal repair after revisiting earlier digits.
