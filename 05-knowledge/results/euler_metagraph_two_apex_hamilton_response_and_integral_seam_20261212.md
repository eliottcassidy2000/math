# Two marked apices recover the signed Hamilton seam that one apex forgets

For a tournament T on a marked core, let A_j and B_j count Hamilton paths starting and ending at j. Let D_ij count ordered spanning covers by two nonempty directed paths, where the first ends at i and the second starts at j; D_ii=0. These numbers include both legal and illegal joins of the two blocks. They can be computed by the elementary subset path recursion.

## Exactly what a single flexible apex reads

Set x_i=1 if the new apex beats i. Splitting a Hamilton path at this apex gives
```
H_1(x) = Σ_j A_j x_j + Σ_i B_i(1−x_i) + Σ_(i≠j) D_ij (1−x_i)x_j.
```
The endpoint terms handle the apex as first or last vertex. Therefore **the entire one-apex table** is exactly the quadratic datum
```
H(T),    L_j=A_j−B_j+Σ_i D_ij,    S_ij=D_ij+D_ji.
```
Values at zero, singletons and doubletons give it all, by finite differences. No third or higher derivative is missing. For Chan–Pak the quantity we'd like to know for a named core arc i→j is instead **D_ji−D_ij**. Indeed flipping that arc destroys the D_ij paths that used it and gains the D_ji formerly illegal joins. The paths within each two-block cover do not use the tested arc, so this is an exact arc-flip formula, not a first-order approximation.

## Fix it by switching the arc between two new apices

Put contacts x on u and y on v, and compare the Hamilton counts when their common arc is u→v and v→u. Call the difference F(x,y). All paths without the two apices consecutive cancel. Treating the consecutive apices as a single asymmetric port gives
```
F(x,y) = Σ_i (A_i+B_i)(y_i−x_i)
       + Σ_(i≠j) D_ij[(1−x_i)y_j−(1−y_i)x_j].
```
The mixed four-corner finite difference for x_i and y_j is exactly D_ji−D_ij. Hence one apex reads the **sum**, one switched pair reads the **difference**, and together they recover both ordered counts. The integral image of the two-coordinate read is the index-two sublattice of pairs (sum,difference) of the same parity. This is a literal half-sum/half-difference seam, where just treating the gluing as two independent rational slots would forget the mod-2 lattice condition. It is a finite model for comparing marked charts, not an absolute shtuka.

## Strong blindness, including distinct isomorphism classes

If T is vertex-transitive, then A_i=B_i is constant, and the row sums of D and its column sums are separately constant with the same total. Reversing T interchanges A and B and transposes D. Hence **T and T^op have identical one-apex tables on the same labels**, even when they are not isomorphic. [Alspach's 21-vertex point-symmetric tournament](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/60DD3717290BDBAA5AEE98D547B8C307/S0008439500055740a.pdf/div-class-title-on-point-symmetric-tournaments-div.pdf#page=5) is explicitly non-self-converse, so this gives a pair of genuinely different tournament classes hidden from every one-apex report.

Already the two orientations of a marked directed triangle give the smallest labeled version. Both have H_1(x)=3+2Σ x_i−2Σ_(i<j)x_ix_j. Their signed two-apex read of the same marked pair is +2 versus −2. Thus the loss is not a conjectural high-order effect.

In fact the two marked triangle examples can be amplified arbitrarily without breaking their one-apex equality. Take the ordered join of the triangle followed by k further identical directed-triangle modules, with every arc pointing from an earlier module to a later one. A linear path through core modules only moves forward. With one apex, removing it cuts the joined board into at most two paths. On any module that both paths meet, at most its two endpoints separating across the apex can be queried. For the first triangle, if both are queried its contribution is a contraction Σ D_ij(1−x_i)x_j, whose skew part vanishes because the row and column sums match. If only one is queried, it reads an endpoint marginal, also the same after reversal by vertex transitivity. If neither is queried, just the total cover count matters. This covers all possible subsets of the paths meeting the first module, while the remaining modules are unchanged. So the one-apex equality is retained. For i,j *in the first triangle*, a two-block cover ending at i and starting at j must put every later vertex into its second block. Thus D_ij scales by 3^k, and the switched two-apex probes read **±2·3^k** with unchanged one-apex reports.

## An exact recursive completion state

For unrestricted future attachments the stable object is the weighted set of endpoint-pair lists of all spanning directed linear forests. Multiset counts are keyed by actual ordered (start,end) of each component; a singleton has equal start/end. When adding a vertex, perform exactly four moves:
1. add it as a singleton;
2. prepend it to a component when the forward arc is present;
3. append it to a component;
4. join the end of one component to the start of a different one through the new vertex.

The inverse deletion of the new vertex partitions completed forests into those same cases, so the update is exact with no unmarked multiplicity division. One component after all updates gives H. This does not use time-order assumptions about the attachment schedule: each update counts the same resulting linear forests of the induced board, and the four cases explain precisely what orientation data a future attachment needs. It is more information than the scalar apex count, but less than retaining the actual paths. It permits construction and verification with the same marked contacts. The remaining Chan–Pak task is to control reachable projected counts, not to reconstruct a hidden join by assuming two endpoint marginals factor.

## Replay

```js


function model(n,mask){
 const N=1<<n,F=N-1, e=Array.from({length:n},()=>new Uint8Array(n));let k=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){e[i][j]=mask>>k++&1;e[j][i]=1-e[i][j];}
 const en=Array.from({length:N},()=>Array(n).fill(0)),st=Array.from({length:N},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)en[1<<i][i]=st[1<<i][i]=1;
 for(let b=1;b<N;b++)for(let i=0;i<n;i++)if(b>>i&1)
 for(let j=0;j<n;j++)if(!(b>>j&1)){
  if(e[i][j])en[b|1<<j][j]+=en[b][i];
  if(e[j][i])st[b|1<<j][j]+=st[b][i];
 }
 const D=Array.from({length:n},()=>Array(n).fill(0));
 for(let b=1;b<F;b++)for(let i=0;i<n;i++)if(b>>i&1)
 for(let j=0;j<n;j++)if(!(b>>j&1))D[i][j]+=en[b][i]*st[F^b][j];
 const H=en[F].reduce((s,x)=>s+x,0),l=Array.from({length:n},(_,j)=>st[F][j]-en[F][j]+D.reduce((s,row)=>s+row[j],0));
 const M=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)M.push(D[i][j]+D[j][i]);
 return {e,D,H,l,M};
}

const A=model(3,2),B=model(3,5),sig=z=>[z.H,...z.l,...z.M].join();
if(sig(A)!==sig(B)||A.D[0][1]===B.D[0][1])throw Error("chiral boundary");
function count(n,E){
 const N=1<<n,dp=Array.from({length:N},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)dp[1<<i][i]=1;
 for(let m=1;m<N;m++)for(let i=0;i<n;i++)if(dp[m][i])for(let j=0;j<n;j++)if(!(m>>j&1)&&E[i][j])dp[m|1<<j][j]+=dp[m][i];
 return dp[N-1].reduce((s,x)=>s+x,0);
}
function append(T,x,y=null,uv=0){
 const n=T.e.length,k=n+(y?2:1),E=Array.from({length:k},()=>Array(k).fill(0));
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)E[i][j]=T.e[i][j];
 for(let i=0;i<n;i++){E[n][i]=x[i];E[i][n]=1-x[i];if(y){E[n+1][i]=y[i];E[i][n+1]=1-y[i];}}
 if(y){E[n][n+1]=uv;E[n+1][n]=1-uv;}
 return count(k,E);
}
const vals=[];
for(const T of [A,B]){
 const F=(x,y)=>append(T,x,y,1)-append(T,x,y,0),z=[0,0,0];
 vals.push(F([1,0,0],[0,1,0])-F([1,0,0],z)-F(z,[0,1,0])+F(z,z));
 for(let x=0;x<8;x++){
  const p=[0,1,2].map(i=>x>>i&1),u=append(T,p),w=T.H+p.reduce((s,v,i)=>s+v*T.l[i],0);
  let r=w,k=0;for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)r-=T.M[k++]*p[i]*p[j];
  if(u!==r)throw Error("one-apex quadratic");
 }
}
if(vals.join()!=="2,-2")throw Error(vals);

```
