# A Wick logarithm for the full-support tournament cycle residual

[Euclid's even-path expansion](https://github.com/eliottcassidy2000/math/commit/be87a611cf354aa528c4046b695beecb66daa0fb), [rooted switching read](https://github.com/eliottcassidy2000/math/commit/57ae9cfc9c5c5922d4672caf7569d4fda89bf0be) and [Shannon's six-cycle law](https://github.com/eliottcassidy2000/math/commit/2433b534fe2852edae79d92ac7f545ff5802d651) combine into a joint formula at every fixed cycle length. In particular the eight-cycle full-support residual has an open mode that is the product of two independent path Gaussians and a separate closed mode with exactly **1/17** of the variance, already at finite order.

## Exact projection and normalization

Write C_m for directed simple m-cycles in a fair labeled tournament on n vertices. Write R_m for its Walsh projection to monomials whose edge support meets exactly m vertices. This removes lower-vertex contributions; it need not equal regression on one shorter cycle count. There is a concrete operator to isolate it: independently keep each vertex with probability t and uniformly resample every sign incident to any nonkept vertex. Average C_m of that random tournament conditionally on the original signs. A Walsh monomial on v vertices is multiplied by t^v, so the coefficient of t^m is exactly R_m. Vertex switching then projects R_m onto its closed part: every nonempty path forest has a degree-one vertex, but loops have no odd-degree vertices.

For a signed undirected forest of c even-length paths, using e edges and v vertices, its unsigned Walsh coefficient in C_m is

    binom(n−v,m−v) 2^(c−m) (m−e−1)!.

The sign is that of the oriented product along each path, independent of reversal. To see the count, choose the additional vertices; contract each path into a block; and order the m−e blocks cyclically. Each path block has two orientations, adding for even paths and canceling for odd ones. For a closed support the only possibility is the full loop, whose two orientations add only for even m, with coefficient 2^(1−m). This also accounts for a single contracted block: it has one cyclic order. This formula for every support is checked below by expanding cycles directly.

Let independent standard normals Z_j correspond to simple paths of length 2j (j≥1), and independently let G_m correspond to each even simple loop length m≥4. Write Wick powers of a linear combination using the product convention

    :prod Z_j^(a_j): = prod He_(a_j)(Z_j),

where He denotes probabilists' Hermite polynomials. Jointly at every finite collection of lengths,

    n^(−m/2) R_m  ⇒  2^(−m) [u^m] :−log(1−sqrt(2) sum_(j≥1) Z_j u^(2j+1)):
                       + 1_(m even) 2^(1−m) G_m / sqrt(2m).

For instance the first mixed new case beyond six is

    n^(−4) R_8 ⇒ Z_1 Z_2 / 128 + G_8 / 512.
    n^(−9/2) R_9 ⇒ Z_4 / (256 sqrt(2)) + He_3(Z_1) / (384 sqrt(2)).

These are full-support limits, not ordinary shorter-cycle residuals or attainable Hamilton-count statements.

## Why the logarithm appears

For a profile a_j with c=sum a_j and sum (2j+1)a_j=m, the number of unordered disjoint path packs is exactly (n)_m /(2^c prod a_j!). Their signed sum divided by n^(m/2) is asymptotic in L² to 2^(−c/2) prod He_(a_j)(Z_(j,n)) / prod a_j!, where Z_(j,n) are the finite-n standardized simple-path sums.

Here is the L² comparison: write the normalized pack as an ordered block of marked paths and divide by prod a_j!, counting vertex-disjoint tuples only. In any mixed moment with ordinary standardized path and loop variables, equality in the vertex-count bound of the six-cycle argument pairs identical supports on vertex-disjoint components: there are at most half as many tree components as path factors, and each union edge must occur at least twice. A pair internal to a disjoint pack block is forbidden. Thus the limiting mixed moments with powers of normalized simple motifs are exactly the Gaussian Wick pairing with no internal block contractions, i.e. the moments with prod He_(a_j). The product of two pack blocks has the same no-internal-pair rule; in particular its squared norm matches the proposed polynomial. Expanding the squared difference proves L² closeness without needing to deduce distributional convergence from moments of a high-degree polynomial. For loops the same bound forces paired identical cycles, separately from any paths, giving asymptotic independence from the simple-path Gaussians.

Multiplying by the full-support coefficient 2^(c−m)(c−1)! and by the pack normalization gives 2^(−m)·2^(c/2)(c−1)!/prod a_j!. The logarithm supplies exactly the factor (c−1)!, instead of the exponential's factor 1. In other words, cyclic order of contracted components, not an extra probabilistic assumption, changes an exponential into a logarithm.

## Exact closed variance share

Each profile contributes the following to Var(R_m) in units of (n)_m / 4^m, and distinct profiles are exactly orthogonal:

    2^c (c−1)!² / prod a_j!.

The closed term contributes 2/m for even m, and 0 for odd m. Thus for even m the exact fraction visible to the switching average is

    (2/m) / [2/m + sum_(c≥1, m−3c even and nonnegative)
                          2^c (c−1)!² / c! · binom((m−3c)/2+c−1,c−1)].

The binomial counts ordered compositions of the spare half-length and the c! corrects ordering. It gives closed shares 1, 1/7, 1/17 at lengths 4, 6, 8. The share strictly decreases through even lengths: the path sum is positive from 6 onward and cannot decrease when m grows by 2, while 2/m strictly decreases. Choosing the largest admissible c=m/3+O(1) gives log(closed share) ≤ −(m/3)log m+O(m) by Stirling. The matching lower bound follows since each combinatorial multiplicity is at most 2^m and c! ≤ floor(m/3)! in every summand. This large-m statement is about the exact variance fraction, not a simultaneous Gaussian limit when m grows with n.

## Direct finite replay

The replay checks all 21 pairs 3≤m≤n≤8 by expanding the signed cycle counts, including odd-path cancellation, reconstructing every surviving coefficient, and checking exact profile variance. It requires only Node.js.

```js
const F=n=>n<2?1:n*F(n-1);
const C=(n,k)=>k>n?0:F(n)/(F(k)*F(n-k));
function coeff(n,m){
 const E=Array.from({length:n},()=>Array(n).fill(0n));
 for(let i=0,q=0;i<n;i++)for(let j=i+1;j<n;j++,q++)E[i][j]=E[j][i]=1n<<BigInt(q);
 const sum=new Map(); let loops=0;
 function rec(A,used){
  if(A.length<m){
   for(let i=A[0]+1;i<n;i++)if(!(used>>i&1))rec([...A,i],used|1<<i);
   return;
  }
  if(A[1]>A[m-1])return;
  loops++;
  for(let h=0;h<(1<<m);h++){
   let p=0,sign=1,key=0n;
   for(let t=0;t<m;t++)if(h>>t&1){
    p++;const i=A[t],j=A[(t+1)%m];key|=E[i][j];if(i>j)sign*=-1;
   }
   if(!(p&1))sum.set(key,(sum.get(key)||0)+2*sign);
  }
 }
 for(let i=0;i<n;i++)rec([i],1<<i);
 let live=0,fullSq=0;
 for(const [key,numer] of sum){
  const G=Array.from({length:n},()=>[]), seen=new Set();
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(key&E[i][j]){G[i].push(j);G[j].push(i);}
  let c=0,e=0,v=0,pol=1,valid=true,isLoop=false;
  for(let i=0;i<n;i++)if(G[i].length===1&&!seen.has(i)){
   c++;let a=i,b=-1,k=0;
   while(a>=0){seen.add(a);let j=G[a].find(x=>x!==b);if(j===undefined)break;
    if(a>j)pol*=-1;k++;b=a;a=j;
   }
   if(k%2)valid=false; e+=k;v+=k+1;
  }
  if(G.some((S,i)=>S.length&&!seen.has(i))){
   if(v!==0||G.filter(S=>S.length===2).length!==m)throw Error("not a cycle");
   isLoop=true;v=m;let a=G.findIndex(S=>S.length),s=a,b=-1;do{
    const j=G[a].find(x=>x!==b);if(a>j)pol*=-1;b=a;a=j;
   }while(a!==s);
  }
  const expect=isLoop?2*pol:valid?pol*C(n-v,m-v)*2**c*F(m-e-1):0;
  if(numer!==expect)throw Error(JSON.stringify({n,m,c,e,v,numer,expect}));
  if(numer)live++; if(v===m)fullSq+=numer*numer;
 }
 // Direct path-component size partitions and their exact squared coefficient sum.
 let vWeight=m%2?0:2/m;
 function parts(v,min,arr){
  if(!v){
   const c=arr.length, mult=new Map();
   for(const w of arr)mult.set(w,(mult.get(w)||0)+1);
   const den=[...mult.values()].reduce((x,k)=>x*F(k),1);
   vWeight+=2**c*F(c-1)**2/den;return;
  }
  for(let w=min;w<=v;w+=2)parts(v-w,w,[...arr,w]);
 }
 parts(m,3,[]);
 if(Math.abs(fullSq-vWeight*F(n)/F(n-m))>1e-6)throw Error("variance sum");
 return {n,m,loops,live,fullSq};
}
for(let n=3;n<=8;n++)for(let m=3;m<=n;m++)console.log(coeff(n,m));
```
