# Erdős #902: exact substitution rule and a structural exclusion for the first open case

[Problem #902](https://www.erdosproblems.com/902) asks for the least order \(f(k)\) of a tournament where every \(k\)-set has a common external beater. Let \(\gamma(T)\) be the least size of a set that beats every vertex outside itself. The condition is \(\gamma(T)>k\): a set with no common beater beats every outside vertex. The first unknown case is \(k=4\). We do not determine \(f(4)\); we reduce the structure of a minimum candidate and exclude all nontrivial substitutions over vertex-transitive quotients.

## Exact marked substitution cost

Let \(Q[T_v:v\in V(Q)]\) replace each vertex of the quotient tournament by a nonempty tournament, each cross comparison following \(Q\). For each quotient dominating set \(D\), mark whether \(Q[D]\) has a source, i.e. a vertex that beats every other member. A source, if one exists, is unique. Write \(\gamma_t(Q)\) for the minimum size of a dominating set with no source, and \(\tau_Q(v)\) for the least size of a dominating set rooted at source \(v\); an unavailable case has cost \(+\infty\). Then
\[
 \gamma(Q[T_v])=
 \min\Bigl\{\gamma_t(Q),\ \min_v [\tau_Q(v)+\gamma(T_v)-1]\Bigr\}.
\]
The distinction is between ordinary and total directed domination; compare [the general digraph lexicographic-product literature](https://combinatorialpress.com/ars-articles/volume-120-ars-articles/domination-in-lexicographic-product-digraphs/).

Indeed the chosen modules must form a quotient dominating set. Where a chosen module is beaten by another chosen module, one selected vertex suffices to represent it. If a source module occurs, none of the other chosen modules helps dominate it, so its own minimum dominating set is necessary. Conversely these prescriptions suffice in all modules. This proves the formula and shows exactly what mark is lost if one keeps only the quotient domination number.

If \(Q\) has no source, \(\gamma_t(Q)\le\gamma(Q)+1\): start with a minimum dominating set; if it has a source \(v\), add an outside vertex that beats \(v\). The new vertex is itself beaten by the original set, and all the other old members were beaten by \(v\). Thus substitution over a source-free quotient gains at most one. When the same inner tournament \(U\) is used everywhere, the formula is \(\min(\gamma_t(Q),\gamma(Q)+\gamma(U)-1)\). A successive tower over the same source-free outer quotient cannot keep raising \(\gamma\) once the total-domination ceiling has been attained. If the quotient does have a source, the product's domination number is precisely that of its source module.

## Shape of an order-minimal \(S_4\) witness

Suppose a minimum-order tournament with \(\gamma\ge5\) has a nontrivial substitution presentation \(Q[T_v]\) with at least two quotient vertices and at least one nonsingleton module.

- The quotient cannot have a source: its source module would itself be a strictly smaller witness.
- The quotient cannot have \(\gamma\ge5\), by the same order minimality. The total-domination ceiling thus forces \(\gamma(Q)=4\) and \(\gamma_t(Q)=5\).
- Let \(L(Q)\) be the set of sources of the dominating four-sets of \(Q\). Every module at a vertex of \(L(Q)\) needs \(\gamma(T_v)\ge2\); the smallest choice is a directed triangle. No module outside \(L(Q)\) needs more than a singleton. Indeed all other source-rooted supports have at least five members, and \(\gamma_t(Q)=5\). These replacements preserve the inequality \(\gamma\ge5\), so order minimality forces the minimum choices at every vertex.

In particular the price of this construction is exactly \(|Q|+2|L(Q)|\), not three times the quotient order in general. This also proves that **every proper nonsingleton module** of a minimum \(S_4\) witness is a directed triangle: apply the argument to the partition consisting of that module and all outside vertices as singletons. The directed triangles obtained this way are disjoint, since two intersecting modules have a union that is a module, and a union of two distinct triples cannot be the entire tournament here. This is a restriction on minimum witnesses, not on all tournaments with \(S_4\).

## No vertex-transitive outer quotient

If \(Q\) is vertex-transitive then a nonempty \(L(Q)\) is the whole vertex set. Such a lift therefore has exactly \(3|Q|\) vertices at minimum. The proven \(f(3)=19\) bound (see [Graham–Spencer, 1971](https://doi.org/10.4153/CMB-1971-007-1) for the result and original reference) and the existing 67-vertex Paley \(S_4\) construction leave only quotient orders 19 and 21, because vertex-transitivity forces a regular tournament and hence an odd order. Neither works:

- At 19, prime degree and Cauchy's theorem make any vertex-transitive tournament circulant. The full labelled cyclic sign-set scan finds two with no dominating triple, and both have a totally dominating four-set.
- At 21, none of the 1,024 cyclic sign sets and none of the [22 noncirculant vertex-transitive tournaments in McKay's complete catalogue](https://users.cecs.anu.edu.au/~bdm/data/digraphs.html#vtt) avoid a dominating triple.

Thus a minimum \(S_4\) tournament either has no nontrivial proper module at all, or its nontrivial substitution quotients have to break vertex-transitivity; the latter may still exist. In particular padding a standard cyclic or other vertex-transitive tournament by recursive tournament modules is not a route to the open minimum. This is independent of the [November preprint's stronger order lower bounds](https://github.com/Vittal-Mukunda/erdos-902-schutte/blob/schutte-paper-v1/paper/schutte_lower_bounds.tex); it does not resolve its remaining order-52 branches.

## Exact replay

The source [digraph6 catalogue file](https://users.cecs.anu.edu.au/~bdm/data/othervttourn21.d6) contains 22 rows. The [format](https://users.cecs.anu.edu.au/~bdm/nauty/nug28.pdf#page=81) stores the adjacency matrix row by row. Save the catalogue text beside the following JavaScript as othervttourn21.d6 (the catalogue itself is not reproduced here). The replay uses integer bit masks for quotients and BigInt for the Paley construction.

```js
function go(n){
const h=(n-1)/2,F=(1<<n)-1,all=new Uint32Array(n);let eligible=0,total4=0,noTotal=0;let bad=[],first=[];
const combos3=[],combos4=[];
for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++){
  combos3.push([a,b,c,(1<<a)|(1<<b)|(1<<c)]);
  for(let d=c+1;d<n;d++)combos4.push([a,b,c,d]);
}
for(let m=0;m<1<<h;m++){
  let row=0;for(let d=1;d<=h;d++)row|=1<<(m>>(d-1)&1?d:n-d);
  for(let i=0;i<n;i++)all[i]=((row<<i)|(row>>>(n-i)))&F;
  let bad3=false;for(const [a,b,c,s] of combos3)if((all[a]|all[b]|all[c]|s)===F){bad3=true;break}
  if(bad3)continue;
  eligible++;
  let got=null;
  for(const q of combos4){const [a,b,c,d]=q;if((all[a]|all[b]|all[c]|all[d])===F){got=q;break}}
  if(got){total4++;if(!first.length)first=[m,got];}
  else {noTotal++;bad.push(m);}
}
return {n,eligible,total4,noTotal,first,bad};
}

const fs=require("fs");
const lines=fs.readFileSync("othervttourn21.d6","utf8").trim().split(/\s+/);
if(lines.length!==22)throw Error("catalogue size");
let noncirc=0;
for(const row of lines){
 const n=row.charCodeAt(1)-63;
 if(!row.startsWith("&")||n!==21||row.length!==76)throw Error("format");
 const M=Array(n).fill(0),F=(1<<n)-1;
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){
  const k=i*n+j,z=((row.charCodeAt(2+Math.floor(k/6))-63)>>(5-k%6))&1;
  M[i]|=z<<j;
 }
 for(let i=0;i<n;i++){
  if((M[i]>>i)&1)throw Error("loop");
  for(let j=i+1;j<n;j++)if(((M[i]>>j)&1)+((M[j]>>i)&1)!==1)throw Error("not tournament");
 }
 let got=false;
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)
  if((M[a]|M[b]|M[c]|(1<<a)|(1<<b)|(1<<c))===F)got=true;
 if(!got)throw Error("new candidate");
 noncirc++;
}
function paleyS4(){
 const p=67, M=Array(p).fill(0n),sq=new Set();
 for(let i=1;i<=33;i++)sq.add(i*i%p);
 for(let v=0;v<p;v++)for(let u=0;u<p;u++)if(sq.has((v-u+p)%p))M[v]|=1n<<BigInt(u);
 let count=0,min=100;
 for(let a=0;a<p;a++)for(let b=a+1;b<p;b++)for(let c=b+1;c<p;c++)for(let d=c+1;d<p;d++){
   let h=M[a]&M[b]&M[c]&M[d],r=0;
   for(;h;h&=h-1n)r++;
   if(r<min)min=r;count++;
 }
 return {count,min};
}
const c19=go(19),c21=go(21),p67=paleyS4();
if(c19.eligible!==2||c19.total4!==2||c21.eligible!==0||p67.count!==766480||p67.min!==1)throw Error("expected counts");
console.log({c19,c21,noncirc,p67});

```

## Consequence at infinitely many levels

The minimum-witness structure above works for every \(k\ge2\): in a proper substitution of a minimum \(S_k\) tournament the source-free quotient must have \(\gamma(Q)=k\), \(\gamma_t(Q)=k+1\), and exactly the possible sources of minimum dominating sets are inflated to directed triangles. If a vertex-transitive quotient is available at that minimum, all of its vertices are such sources, so
\[
                               f(k)\ \ge\ 3 f(k-1).
\]
The [Erdős probabilistic upper bound recorded by Graham–Spencer](https://doi.org/10.4153/CMB-1971-007-1) is \(f(k)=O(k^2 2^k)\), so this cannot hold for all sufficiently large k. Thus there are infinitely many k for which **no** order-minimal \(S_k\) tournament admits any nontrivial substitution over a vertex-transitive quotient. This does not require any claim on the asymptotic order of \(f(k)\) beyond the classical upper bound.
