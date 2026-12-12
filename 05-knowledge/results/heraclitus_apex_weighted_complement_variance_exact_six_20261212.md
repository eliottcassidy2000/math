# Six weighted masks are sharp for fixed-wing mean and variance with complements

Dec. 12, 2026. [Hardy's weighted fixed-wing result](hardy_paired_apex_census_through_order_eight_and_weighted_minimum_20261212.md) needs four masks to preserve the mean. For preserving both the mean and variance, with the two masks in each complement pair receiving identical positive weights, the worst-case optimum is **six distinct masks**. This is a fixed named wing, not one common bank for all labeled cores.

For a mask x and its complement, record the point (H(x)+H(−x), H(x)^2+H(−x)^2). The target is the uniform average of all such points. Every point in a finite planar convex hull is a combination of at most three vertices: for four or more positive coefficients there is an affine dependence, and moving along it up to the first zero eliminates one coefficient. Here all coefficients can be rational because the points and target are integral or rational. Thus three complement pairs always suffice. The support optimum is one pair if a point equals the target, two if a segment between two points contains the target, and three otherwise. This is an exact planar test, not an upper bound from a generic moment count alone.

## Sharp at three vertices

For the descending transitive triangle the complement pairs, named by their mask in 0,…,3 with contacts into the apex marked 1, give
```
mask               0      1       2      3
(H(x),H(−x))      1,1    5,1     3,3    5,1
pair point        2,2    6,26    6,18   6,26
```
The fair target is (5,18), with unique positive barycentric weights 1/4, 1/2, 1/4 on (2,2), (6,26), (6,18), so no two pairs suffice. Within each pair split the pair's probability equally. The fair Hamilton mean is 5/2 and its variance is 11/4.

## Exact small-wing census

For each named n-core through order five, subset Hamilton-path dynamic programming computed all 2^n count values. The table records the minimum *number of pairs* under real probabilities; the exact rational test gives the same answer.
```
order       one pair   two pairs   three pairs
1                1            0             0
2                0            2             0
3                0            2             6
4                0            0            64
5                0           80           944
```
Thus all four-vertex wings need six, and the two named orientations of the directed triangle still need only four. Compare [Nemenyi's Paley-specific moment results](nemenyi_paley_fixed_apex_variance_exact_16_masks_20261212.md): their no-complement weighted question is distinct, and a fit of the mean alone does not decide the planar test.

## Replay

```js
function run(A){
 const n=A.length, end=1<<n, HC=[];
 for(let m=0;m<end;m++){const k=n+1,N=1<<k,dp=Array.from({length:N},()=>Array(k).fill(0));
 const edge=(i,j)=>i===n?!(m>>j&1):j===n?!!(m>>i&1):A[i][j];
 for(let i=0;i<k;i++)dp[1<<i][i]=1;
 for(let s=1;s<N;s++)for(let i=0;i<k;i++)if(dp[s][i])for(let j=0;j<k;j++)if(!(s>>j&1)&&edge(i,j))dp[s|1<<j][j]+=dp[s][i];
 HC.push(dp[N-1].reduce((s,x)=>s+x,0));
 }
 const X=HC.reduce((s,x)=>s+x,0),Y=HC.reduce((s,x)=>s+x*x,0);
 const P=[];for(let m=0;m<end/2;m++){const a=HC[m],b=HC[end-1-m];P.push({m,x:a+b,y:a*a+b*b});}
 const D=end/2,U=P.map(({x,y})=>[D*x-X,D*y-Y]);
 const det=(a,b)=>a[0]*b[1]-a[1]*b[0],dot=(a,b)=>a[0]*b[0]+a[1]*b[1];
 for(let i=0;i<U.length;i++){if(U[i].every(x=>x===0))return {min:1};for(let j=0;j<i;j++)if(det(U[i],U[j])===0&&dot(U[i],U[j])<0)return {min:2};}
 for(let i=0;i<U.length;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++){let b=[det(U[j],U[k]),det(U[k],U[i]),det(U[i],U[j])];if(b.every(x=>x>0)||b.every(x=>x<0))return {min:3,pts:[P[i],P[j],P[k]],coeff:b,X,Y,den:end,HC};}
 throw Error('none');
}
function A(n,m){let a=Array.from({length:n},()=>Array(n).fill(false)),r=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){a[i][j]=!!(m>>r++&1);a[j][i]=!a[i][j];}return a;}
for(let n=1;n<=5;n++){let counts=[0,0,0,0];for(let m=0;m<2**(n*(n-1)/2);m++)counts[run(A(n,m)).min]++;console.log(n,counts.slice(1));}
```
