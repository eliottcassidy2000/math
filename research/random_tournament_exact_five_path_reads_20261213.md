# The four-edge path term matters at five reads

Four reads first make it possible to observe the four-edge path Fourier term, but the optimum ignores it. Five reads are different: the normalized Hamilton count, not just its quadratic wedge part, gives a strictly different optimization.

After at most five reads, the exact posterior has only the wedge term and the two types of degree-four support: a path on five vertices or two disconnected wedges. In units a=2/(n(n−1)), their coefficients are respectively 1, 1/d and 2/d, where d=(n−2)(n−3). As usual each term carries its orientation sign. The next posterior increment is ± the sum of terms which are completed by the next arc, evaluated with that arc set positive. In the code the gain is scaled by d² before the Bellman recursion. Arithmetic stays exact (the averaging denominator is a power of 2). Fresh vertices are interchangeable, so only a named pair, a named-to-fresh pair, or a fresh pair must be tried.

At n=6 the optimum is 18771/1152 in units a², versus 127/8 for the wedge objective. The actual optimal tree contains a branch with five reads that completes a four-edge path. At n=5 the corresponding exact optimum is 4251/288. The table from the replay lists further orders; it is not an all-order proof.

```js
function solve(depth,nMax, scale=1, rich=true){let D=[1,-1], E=new Map([["0,1",1]]); function delta(i,j){let g=Array.from({length:D.length+2},()=>[]);for(let [e,z] of E){let [a,b]=e.split(",").map(Number);g[a].push([b,z]);g[b].push([a,-z])}let sum=0;function walk(v,U,len,p,ok){if(!len){if(ok)sum+=p;return}for(let [w,z] of g[v])if(!(U>>w&1))walk(w,U|1<<w,len-1,p*z,ok||(v===i&&w===j)||(v===j&&w===i));}g[i].push([j,1]);g[j].push([i,-1]);for(let v=0;v<g.length;v++)walk(v,1<<v,4,1,false);let W=[];for(let v=0;v<g.length;v++)for(let a=0;a<g[v].length;a++)for(let b=a+1;b<g[v].length;b++){let [u,x]=g[v][a],[w,y]=g[v][b];W.push([(1<<v)|(1<<u)|(1<<w),x*y,(v===i&&(u===j||w===j))||(v===j&&(u===i||w===i))]);}for(let a=0;a<W.length;a++)for(let b=a+1;b<W.length;b++)if(!(W[a][0]&W[b][0])&&(W[a][2]||W[b][2]))sum+=4*W[a][1]*W[b][1];return sum/2;}function F(k){if(!k)return [0,[]];let n=D.length,A=[],max=0;for(let i=0;i<=n;i++)for(let j=i+1;j<=n+1;j++){if(j===n+1&&i!==n)continue;let key=i+','+j;if(j>=nMax||E.has(key))continue;let q=((D[i]||0)-(D[j]||0))**2;max=Math.max(q,max);A.push([i,j,key,q]);}let best=-1,act=[];for(let [i,j,e,q] of A){q=(scale*((D[i]||0)-(D[j]||0))-(rich?delta(i,j):0))**2;E.set(e,1);while(D.length<=j)D.push(0);D[i]++;D[j]--;let a=F(k-1);D[i]-=2;D[j]+=2;E.set(e,-1);let b=F(k-1);D[i]++;D[j]--;D.length=n;E.delete(e);let v=q+(a[0]+b[0])/2;if(v>best){best=v;act=[i,j,q,a,b]}}return [best,act]}return F(depth-1)}
for(let n=5;n<=10;n++){
  let d=(n-2)*(n-3);
  console.log(n,solve(5,n,d)[0]*8,8*d*d);
}
```
