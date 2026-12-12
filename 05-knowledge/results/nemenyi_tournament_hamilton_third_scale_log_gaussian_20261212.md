# At the third Hamilton-path scale, the logarithm leaves a new Gaussian

In a uniformly random \(n\)-vertex tournament, let \(H\) count directed Hamilton paths, \(\mu=n!/2^{n-1}\), and write \(W=4(C_3-\mathbb E C_3)\) for the signed wedge sum. Put \(M=(n)_3/2\), the number of wedges, and define \(Z_n=W/\sqrt{M}\). Then:
\[
\left(Z_n,\ n^{3/2}\!\left[\frac H\mu-1-\frac{2W}{(n)_2}
                     -\frac{2(W^2-M)}{(n)_4}\right]\right)
\Rightarrow
\left(Z,\ \frac{\sqrt2}{3}Z^3+\sqrt2 Z+4G\right),
\]
where \(Z,G\) are independent standard normals. The third residual is not just the next Hermite polynomial of the triangle fluctuation. Overlapping wedges introduce new independent information.

For the logarithm the cubic term cancels. A purely Gaussian independent residual is
\[
\left(Z_n,\ n^{3/2}\!\left[\log(H/\mu)+\frac{1}{n-3}
             -\left(\frac{2}{(n)_2}+\frac{4(n-4)}{(n)_4}\right)W\right]\right)
\Rightarrow (Z,4G).
\]
Both statements concern random tournaments, not which exact Hamilton-path counts are attainable.

## The overlap correction

Use the independent skew sign entries as in [Euclid's cycle and path dictionary](https://github.com/eliottcassidy2000/math/commit/be87a611cf354aa528c4046b695beecb66daa0fb). Let \(D\) sum products over unordered pairs of vertex-disjoint wedges, \(T\) over unordered triples of vertex-disjoint wedges, and \(P\) sum the signs of length-four paths. Let \(S\) be the signed four-edge star sum, its sign the product of the four arrows directed from the center in the reference monomial, and \(F\) the signed fork sum, a three-valent center with one arm lengthened. Give a fork the sign obtained by pairing its two short arms into one wedge and its long arm into the other.

Among two distinct wedges, overlap at precisely one vertex gives a five-vertex tree. Each path and each fork has one wedge pairing, while each star has three. If the wedges share an edge at the same center, the remaining wedge enters with a negative sign and there are \(n-3\) choices for the other endpoint of the shared edge. If their whole union is a triangle, the remaining wedge enters with positive sign, once. If the shared edge bridges two disjoint remaining edges, summing over the four possible endpoints cancels by skew symmetry. Overlaps at two or more vertices with no shared edge leave only four-edge monomials on at most four vertices, with bounded coefficients. Hence the exact decomposition is
\[
W^2-M=2D+2(P+3S+F)-2(n-4)W+Q,\qquad
\|Q\|_2=O(n^2).
\]
Here \(Q\) is twice the signed contribution of the no-shared-edge overlaps on at most four vertices. This checks the leading mechanisms behind the [six-cycle overlap calculation](https://github.com/eliottcassidy2000/math/commit/2433b534fe2852edae79d92ac7f545ff5802d651), but the Hamilton-path coefficients mix the shapes differently.

For three wedges,
\[
W^3-3MW=6T+O_{L^2}(n^4).
\]
The terms with repetitions are exactly \((3M-2)W\). For the remaining error, square the sum of triples of distinct wedges with overlap. A nonzero term among the resulting six copies requires each edge, and hence each vertex, to appear at least twice. There can be at most nine distinct vertices. Equality would force paired identical wedge copies: when every vertex appears exactly twice, two endpoints on a repeated edge must have the same partner copy, and connectivity propagates that partner. Since all wedges within either triple are distinct, all such pairs would run across the triples. An overlap inside either triple then produces a vertex appearing more than twice. Thus only diagrams on at most eight vertices survive, giving the stated \(L^2\) bound.

## Recover the two limits

The path dictionary gives coefficient \(2^c/(n)_k\) in \(H/\mu\) for \(c\) even path components with \(k\) edges. Up through the third scale this yields
\[
H/\mu=1+\frac{2W}{(n)_2}+\frac{4D+2P}{(n)_4}
          +\frac{8T}{(n)_6}+O_{L^2}(n^{-2}).
\]
Indeed for \(k=6\) the terms with \(c\le 2\) have variance \(O(n^{-4})\). For \(k\ge8\), orthogonality and the motif count bound the variance summed over a fixed multiset of component lengths by \(2^c n^c/(n)_k\). Use \((n)_k\ge (n/e)^k\), \(c\le k/2\), and at most \(2^k\) such length multisets to sum a geometric tail of order \(n^{-4}\).

Substitution gives the linear correction \(4(n-4)W/(n)_4\), the cubic \(4(W^3-3MW)/(3(n)_6)\), and the new term \((-2P-12S-4F)/(n)_4\). The normalized connected statistics
\[
\left(\frac{W}{n^{3/2}},\frac P{n^{5/2}},\frac S{n^{5/2}},\frac F{n^{5/2}}\right)
\]
converge jointly to independent centered normals with variances \(1/2,1/2,1/24,1/2\). For any fixed joint moment, a nonzero diagram uses at most half as many distinct vertices as its total number of vertex appearances. When it attains this count every vertex appears twice; the same connectivity argument pairs identical edge masks of the same shape, with disjoint supports between pairs. Their signs square away. This gives the Gaussian pairing moments; all smaller diagrams vanish after normalization. The inverse automorphism orders are the four limiting variances. In particular the independent third-scale contribution has variance \(4/2+144/24+16/2=16\).

Since \(H/\mu-1=O_P(n^{-1/2})\), the cubic Taylor expansion of \(\log(1+x)\) has an \(O_P(n^{-2})\) remainder. Its quadratic term subtracts the square of the leading wedge component, leaving \(-2M/(n)_4=-1/(n-3)\); the coefficient discrepancy on \(W^2\) is only \(O_P(n^{-2})\). The cubic Taylor terms cancel the cubic wedge correction, and their linear Wick terms cancel each other up to \(O_P(n^{-2})\). This leaves precisely the linear coefficient and independent Gaussian in the second display. The expansion only needs the high-probability event \(|H/\mu-1|<1/2\).

## Exact finite replay

The replay checks the signed overlap decomposition on 112 tournaments, separating pairs by shared vertices and shared edges.

```js
function choose(V,k) {
 if(!k)return [[]];
 return V.flatMap((x,i)=>choose(V.slice(i+1),k-1).map(a=>[x,...a]));
}
function paths(S) {
 let p=0,n=S.length;
 function walk(a,b,s,k,z){
  if(k===5){if(a<b)p+=z;return;}
  for(let c=0;c<n;c++)if(!(s>>c&1))walk(a,c,s|1<<c,k+1,z*S[b][c]);
 }
 for(let a=0;a<n;a++)walk(a,a,1<<a,1,1);
 return p;
}
function verify(S) {
 const n=S.length,V=S.map((_,i)=>i), wedges=[],w4=new Map();
 let star=0,fork=0;
 for(const c of V) {
  const a=V.filter(j=>j!==c);
  for(const [x,y] of choose(a,2)){
   const e=(1n<<BigInt(Math.min(c,x)*n+Math.max(c,x)))|
           (1n<<BigInt(Math.min(c,y)*n+Math.max(c,y)));
   wedges.push([1<<c|1<<x|1<<y,e,-S[c][x]*S[c][y]]);
  }
  for(const x of choose(a,4))star+=x.reduce((r,j)=>r*S[c][j],1);
  for(const u of a)for(const v of a)if(v!==u)
   for(const [x,y] of choose(a.filter(j=>j!==u&&j!==v),2))
    fork-=S[c][x]*S[c][y]*S[c][u]*S[u][v];
 }
 let w=0,d=0,o=0,q=0,shared=0;
 for(let i=0;i<wedges.length;i++){
  const [a,e,x]=wedges[i];w+=x;
  for(let j=0;j<i;j++){
   const [b,f,y]=wedges[j],t=a&b;
   if(!t)d+=x*y;
   else if(!(t&(t-1)))o+=x*y;
   else if(e&f)shared+=x*y;
   else q+=x*y;
  }
 }
 if(o!==paths(S)+3*star+fork)throw Error("five-vertex dictionary");
 if(shared!==-(n-4)*w)throw Error("shared bridge accounting");
 if(w*w!==wedges.length+2*(d+o+q+shared))throw Error("exact square");
}
let checks=0,state=61212;
for(let n=5;n<=11;n++)for(let t=0;t<16;t++){
 const S=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  state=(Math.imul(state,1664525)+1013904223)>>>0;
  S[i][j]=state>>>31?1:-1;S[j][i]=-S[i][j];
 }
 verify(S);checks++;
}
console.log({checks});```
