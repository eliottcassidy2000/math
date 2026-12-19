# Mirror-fixed Hamilton paths: an exact variance on the owner tournament

Continue [Riemann's owner-tournament reduction](https://github.com/eliottcassidy2000/math/blob/b3553b41fb00dcace92ba21724d90401c83b17cf/research/riemann-chan-pak-mirror-path-owner-tournament.md). Fix the owner tournament U on m mirror pairs, and choose separately and uniformly the sign on each cross-pair arc pattern and each within-pair arc. Every choice yields a tournament with a fixed-point-free involutive anti-automorphism. Let X be the number of its literally mirror-fixed Hamilton paths. Then

    E[X]=m!,
    Var(X)= Σ_(nonempty token sets S) N_U(S)^2.

Here a token is one named pair of constraints on the same owner bit, and N_U(S) is the number of pair orders containing all the named tokens. The formula prices the conditional spread of the fixed contribution; it does not estimate the full Hamilton path count or assert Chan–Pak coverage.

## Two orders can correlate only by reusing a named collision

Fix an order π of the pairs. Each consecutive arc imposes one owner's bit, and the seam imposes the last pair's bit. A bit is queried at most twice. If there are c doubled bits, there are c unread bits, and its lift count X_π is 2^c exactly when each doubled bit's two required values agree, otherwise zero. Each doubled bit uses two independent sign variables with an XOR constraint. They are disjoint across owners, so E[X_π]=1.

The precise token is either:
- an interior owner v with its two neighbors {a,b}, both arcs in U pointing out from v; or
- a final owner v with its previous neighbor a and its seam sign, with v→a in U.

For an interior token the two adjacency requirements have opposite traversal signs; reversing the triple negates both required values and leaves their XOR equation unchanged. The final token always uses the same traversal direction and seam condition. Thus an identical token in two orders is the same equation. Two different tokens at one owner give distinct nonzero binary linear forms, hence two independent conditions, even if they share one sign variable. Other owners use disjoint variables. It follows that

    E[X_π X_σ] = 2^(number of common tokens of π and σ).

Expand 2^c−1 over nonempty subsets of the common tokens and sum over π and σ to get the variance identity. In particular there are no negative covariances between named orders.

## A path-forest evaluation for each term

For a proposed set S, demand the two undirected neighbor edges of each interior token and the one edge of its possible final token. Two different tokens at one owner, or two different final tokens, are incompatible. The demanded edges must form a linear forest; a final token must name an endpoint v of its component, with the specified last neighbor. Apart from these conditions, the forest is enough: each interior token then occurs whenever the named path pieces are read contiguously.

If e is the number of demanded edges and b is the number of nontrivial path components, contracting the pieces gives

    N_U(S) = 2^b (m−e)!                  without a final token,
    N_U(S) = 2^(b−1) (m−e−1)!            with a final token,

and zero for incompatible demands. A final token fixes both orientation and position of its component. The single-token terms give the simple lower bound

    Var(X) ≥ ((m−2)!)² [binom(m,2)+4 Σ_v binom(outdeg_U(v),2)]   (m≥2).

For m=3 no two tokens can occur in one order, so this is equality: variance 3 for a cyclic owner triangle, and 7 for a transitive owner triangle, even though both means are 6. For m≥2 the mean m! is even and each fixed count is odd, since reflection has 2-cycles on the other paths and the full count is odd. In particular the sign choices realize some values on each side of the mean.

## Exact finite replay

The script enumerates every sign setting for four small owner tournaments and checks the first moment and joint-token second moment against literal halved path constraints.

```js
function solve(A){
 const m=A.length,E=Array.from({length:m},()=>Array(m).fill(-1));let b=m;
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)E[i][j]=E[j][i]=b++;
 function P(a){if(a.length===m)return [a];return Array.from({length:m},(_,i)=>i).filter(x=>!a.includes(x)).flatMap(x=>P([...a,x]));}
 const orders=P([]),tokensByOrder=[],counts=new Map;let first=0,second=0;
 for(const a of orders){
  const tokens=[],own=Array.from({length:m},()=>[]);own[a[m-1]].push(-1);
  for(let i=0;i<m-1;i++){const u=a[i],v=a[i+1];if(A[u][v])own[u].push(v);else own[v].push(u);}
  own.forEach((s,i)=>{if(s.length===2)tokens.push(i+":"+s.sort((x,y)=>x-y).join(","));});
  tokensByOrder.push(tokens);
  for(let j=1;j<2**tokens.length;j++){let k=tokens.filter((_,i)=>j>>i&1).join(";");counts.set(k,(counts.get(k)||0)+1);}
 }
 for(let s=0;s<2**b;s++){
  let total=0;
  for(const a of orders){
   const seen=Array(m).fill(-1);seen[a[m-1]]=s>>a[m-1]&1;let ok=true;
   for(let i=0;i<m-1;i++){
    const u=a[i],v=a[i+1],f=A[u][v],o=f?u:v, bit=(s>>E[u][v]&1)^(f?0:1);
    if(seen[o]>=0&&seen[o]!==bit){ok=false;break;}seen[o]=bit;
   }
   if(ok)total+=2**seen.filter(x=>x<0).length;
  }first+=total;second+=total*total;
 }
 const mean=first/2**b,variance=second/2**b-mean**2;
 if(mean!==orders.length||[...counts.values()].reduce((a,v)=>a+v*v,0)!==variance)throw Error("moments");
 return variance;
}
const got=[];
for(const m of [3,4])for(const cycle of [false,true]){
 const A=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>i<j));
 if(cycle){A[0][2]=false;A[2][0]=true;}
 got.push(solve(A));
}
if(String(got)!=="7,3,93,75")throw Error("fixtures");
```
