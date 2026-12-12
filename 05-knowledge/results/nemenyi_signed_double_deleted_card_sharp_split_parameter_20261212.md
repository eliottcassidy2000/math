# Deleted signed doubles reduce to exactly one transitive split parameter

In a [one-vertex-deleted signed double](https://github.com/eliottcassidy2000/math/commit/238a286db34b27f8bf90c8e92ee007c2e8c555d7) whose odd antitwin component is a path of size \(2m+1\), the apparent \(2(m+1)\) labeled completion choices reduce to **one parameter with \(m+2\) values** at the level of recovered bases. This bound is sharp for every \(m\), even when the completions are distinguished only by their bases' cyclic-triangle counts.

## 1. The parameter

Use the unique matching on the even antitwin paths of the card and let \(U\) be the tournament on their inside-arc tails. On the odd path \(v_0,\ldots,v_{2m}\), all even vertices compare alike to these tails. Split \(U\) into \(P\), the tails they beat, and \(Q\), the tails beating them. Put \(M=m+1\).

For \(a=0,\ldots,M\), form a base \(B(a)\) by adding two transitive blocks of sizes \(a,M-a\) to \(U\). The first block beats the second and sees \(U\) according to \(P,Q\) as above. The second sees \(U\) oppositely. These are exactly the possible bases of the unmarked completions, with possible isomorphisms among the list.

Indeed, when the unmatched vertex is \(v_{2j}\), the matched tails on its left have even indices, those on its right odd indices. Each side is transitive and every left tail beats every right tail, by the alternating-distance rule of the antitwin path. If \(v_{2j}\) is the tail of the new pair it beats both sides and shares the left side's comparison to \(U\), making \(a=j+1\). If its new partner is the tail, that tail loses to both sides and shares the right side's comparison to \(U\), making \(a=j\). This also gives exactly why most labeled options repeat. For a full odd antitwin cycle the separate rotational argument still gives at most two completions.

## 2. A quadratic triangle read

Put \(c=e_U(P,Q)\), \(d=e_U(Q,P)\), and let \(\tau\) count cyclic triples. Counting by the number of vertices in \(U\) gives
\[
 \tau(B(a))=\tau(U)+ac+(M-a)d+a(M-a)|Q|.
\]
One vertex in the first block makes a cycle with a \(P\)-to-\(Q\) arc; a vertex in the second uses its opposite direction. For one vertex in each block, the outside vertex must be in \(Q\). No other triangles are variable. If \(Q\ne\varnothing\), given the base cyclic-triangle count there are at most two possible parameters. In particular it determines the parameter uniquely whenever \(|Q|\) does not divide \(c-d\), since a collision of two distinct integer arguments would force \(|Q|(a+a'-M)=c-d\). This is a conditional base statistic, not a claim that the one card itself determines the statistic.

## 3. Sharpness with only four outside pairs

Choose \(U\) on four vertices, with \(P=\{p\}\), \(|Q|=3\), and \(p\) beating exactly two of the three \(Q\) vertices. Make \(Q\) transitive with the vertex beating \(p\) last. Outside the odd path take the signed double of \(U\), with the usual internal \(+\to-\) pairs. Assign the comparisons of the even path vertices to its \(+\) tails by \(P,Q\), extend oppositely to its minus vertices, and invert all those cross comparisons on odd path vertices. Inside the path use the alternating-distance tournament.

Its intended path is genuinely an odd antitwin component. The adjacent antitwin edges already saturate each interior path vertex's one incoming and one outgoing allowance. The two endpoints have identical comparisons to outside vertices, so they cannot close into another antitwin edge. For a cross antitwin at either endpoint, comparison to the **partner** of the proposed outside vertex requires that outside pair correspond to a member of \(P\); comparison to the remaining plus tails would then force the vertex \(p\) either to beat all of \(Q\) or to lose to all of \(Q\), respectively. Neither is true. The outside has the intended perfect matching. This works also for the single-vertex path by checking the two possible directions to the outside pair. Thus all \(m+2\) parameters occur.

Here \(c-d=1\), \(|Q|=3\), and \(\tau(U)=2\). The quadratic \(2+M+a+3a(M-a)\) takes distinct values on all the parameters, proving sharpness at that odd-path size by an isomorphism invariant. The whole signed double determines its base, so distinct bases give distinct completions.

## Exact replay

Checks all 1,122 oriented completion choices in the constructed cards for \(m=0,\ldots,32\), verifies the recognition path and the literal triangle formula, and confirms exactly \(m+2\) distinct triangle values at every size.

```js
function directedAnti(S){
 const N=S.length,out=Array(N).fill(-1),ins=Array(N).fill(-1);
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(S[i].every((s,k)=>k===i||k===j||s===-S[j][k])){
  const a=S[i][j]===1?i:j,b=i+j-a;
  if(out[a]!==-1||ins[b]!==-1)throw Error("degree");
  out[a]=b;ins[b]=a;
 }
 return [out,ins];
}
function brute(S){
 const N=S.length,[A,B]=directedAnti(S);
 function count(used){
  if(!used)return 1;
  const i=31-Math.clz32(used&-used),m=used^(1<<i);let c=0;
  for(const j of [A[i],B[i]])if(j>=0&&(m>>j&1))c+=count(m^(1<<j));
  return c;
 }
 return Array.from({length:N},(_,i)=>count(((1<<N)-1)^(1<<i)));
}
function formula(S){
 const N=S.length,[A,B]=directedAnti(S),P=[];
 for(let i=0;i<N;i++)if(B[i]===-1){
  const p=[];for(let j=i;j!==-1;j=A[j])p.push(j);P.push(p);
 }
 if(!P.length)return Array(N).fill(1);
 if(P.flat().length!==N)throw Error("path/cycle mix");
 const odd=P.filter(p=>p.length%2),ans=Array(N).fill(0);
 if(odd.length===1)odd[0].forEach((a,k)=>{if(!(k%2))ans[a]=1;});
 return ans;
}
function make(n,m){
 const N=2*n-1,S=Array.from({length:N},()=>Array(N).fill(0));
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
  const s=j<=2*m?(j-i)%2?1:-1:i<=2*m?((i+j)%2?-1:1):1;
  S[i][j]=s;S[j][i]=-s;
 }return S;
}
function base(S,a,sign){
 const N=S.length,[A,B]=directedAnti(S),V=[];
 for(let i=0;i<N;i++)if(i!==a&&(B[i]===-1||B[i]===a)){
  for(let j=i;j!==-1&&j!==a;){V.push(j);j=A[A[j]];}
 }
 if(V.length!==(N-1)/2)throw Error("bad extraction");
 return [...V,a].map(x=>[...V,a].map(y=>S[x][y]*(x===a||y===a?sign:1)));
}

const U=[[0,1,1,-1],[-1,0,1,1],[-1,-1,0,1],[1,-1,-1,0]];
function trib(S){let n=0;for(let i=0;i<S.length;i++)for(let j=i+1;j<S.length;j++)for(let k=j+1;k<S.length;k++)
 if(S[i][j]===S[j][k]&&S[i][j]===S[k][i])n++;
 return n;
}
function card(m){
 const c=2*m+1,N=c+8,S=Array.from({length:N},()=>Array(N).fill(0));
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
  let x;
  if(j<c)x=(j-i)%2?1:-1;
  else if(i<c)x=((i+(j-c)%2)%2?-1:1)*(((j-c)/2|0)===0?1:-1);
  else {const a=i-c,b=j-c;x=(a/2|0)===(b/2|0)?1:((a-b)%2?-1:1)*U[a/2|0][b/2|0];}
  S[i][j]=x;S[j][i]=-x;
 }return S;
}
let checks=0;
for(let m=0;m<=32;m++){
 const S=card(m),f=formula(S),M=m+1;
 if(f.some((x,i)=>x!==(i<=2*m&&i%2===0?1:0)))throw Error("recognition");
 const T=new Set;
 for(let j=0;j<=m;j++)for(const sign of [1,-1]){
  const a=j+(sign===1?1:0),v=trib(base(S,2*j,sign));
  if(v!==2+M+a+3*a*(M-a))throw Error([m,a,v]);
  T.add(v);checks++;
 }
 if(T.size!==m+2)throw Error("collision");
}
console.log({checks});
```
