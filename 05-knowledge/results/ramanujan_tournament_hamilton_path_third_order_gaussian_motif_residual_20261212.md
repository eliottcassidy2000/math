# Third-order Hamilton-path fluctuations: the cubic triangle term and an independent Gaussian

Let H count directed Hamilton paths in a uniformly random labeled tournament on n vertices, and μ=n!/2^(n−1). Let W=4(C₃−E C₃) be the signed wedge statistic from [Euclid's Fourier dictionary](https://github.com/eliottcassidy2000/math/commit/be87a611cf354aa528c4046b695beecb66daa0fb). Set N=(n)₃/2 and Z_n=W/√N. Extending [the quadratic triangle prediction](https://app.slack.com/archives/C0CR5PHT4LR/p1797076140919239), define
```
R_n = n^(3/2) [H/μ − 1 − 2W/(n)₂ − (Z_n²−1)/n].
```
Then jointly
```
(Z_n,R_n)  →  (Z, (√2/3)(Z³+3Z) + 4G),
```
where Z and G are independent standard normals. Thus the next triangle-only correction removes the displayed cubic and leaves, on the third scale, a normal error with variance 16 independent of the limiting triangle fluctuation. The independent term is composed of exactly three signed trees on five vertices: the four-edge path, the degree-three fork, and the four-leaf star. This is a statistical statement, not a Chan–Pak attainability result.

## Exact overlap identity

For an even oriented path use the product of its skew signs, independent of reversal. Let P be the sum over undirected four-edge paths. Let F be the fork sum: one degree-three vertex c with leaves a,b and neighbor d, where d has its own leaf e; assign sign X_(a,c,b) X_(c,d,e). Let S be the sum over four-leaf stars, with sign the product of the four signs out of the center. Let D and T sum products over respectively two and three unordered pairwise vertex-disjoint wedges. Then
```
W² − N − 2D = −2(n−4)W + 2P + 2F + 6S + R,
```
where R has L² norm O(n²).

Indeed identical wedges supply N. Two distinct wedges sharing an edge give a quadratic term. For any remaining wedge, sharing the third edge at its center gives n−3 contributions with a minus sign, and closing a triangle gives one with a plus sign. The order of the two factors doubles this coefficient. A pair of disjoint output edges instead has four possible joining edges and its signs cancel in pairs (take either one of the two endpoints of one output edge, while fixing the chosen endpoint of the other). Edge-disjoint wedges meeting at one vertex give exactly the three listed trees. The path and fork each have one partition into wedges, and the star has three, all with the specified signs. Wedges with four edges on at most four vertices give R. Its Walsh coefficients are bounded, with O(n⁴) masks, giving the L² bound.

## Extraction from the Hamilton expansion

A union of c disjoint even paths with k total edges has normalized coefficient 2^c/(n)_k. Consequently
```
H/μ = 1 + 2W/(n)₂ + (2P+4D)/(n)₄ + 8T/(n)₆ + E,
||E||₂ = O(n^−2).
```
For a fixed multiset of path lengths the number of terms is (n)_(k+c)/(2^c times the product of multiplicity factorials). Its variance contribution is bounded by 2^c e^k n^(c−k), using (n)_k≥(n/e)^k. At k=6 any omitted type has c≤2; at k≥8, c≤k/2 and the number of even length patterns is bounded by 2^k, so the sum of the squared norms is O(n^−4) by orthogonality and a geometric bound. Inserting the overlap identity in this expansion gives
```
H/μ − 1 − 2W/(n)₂ − 2(W²−N)/(n)₄
  = [4(n−4)W − 2P − 4F − 12S]/(n)₄ + 8T/(n)₆ + O_L²(n^−2).
```
The quadratic term on the left is (Z_n²−1)/(n−3); replacing n−3 by n costs O_L²(n^−2).

## Joint limit and the independent motifs

The sums W,P,F,S become independent standard normals when each is divided by its own standard deviation. Here is a joint moment proof. In a product of connected tree monomials only patterns with every edge occurring an even number of times can contribute. Within a union component having r input copies, the number of vertices is at most half the number of edge occurrences plus one. The normalization allocates half that number plus r/2. Therefore at leading order every component has exactly two copies (one copy would leave a singly used edge); equality requires identical masks inside each pair and disjoint vertices across pairs. Pairings match the same tree type and have positive square signs. The leading moments are thus exactly the joint moments of independent Gaussian variables, and patterns with fewer vertices are lower order. The fixed-size Gaussian moments determine the joint distribution.

The variances of P,F,S are respectively (n)₅/2,(n)₅/2,(n)₅/24. Their combination on the third scale has variance 2+8+6=16. For T, the sixth-degree Walsh masks give Var(T)=(n)₉/(2³·3!). Their correlation with W³ is exactly 6 Var(T), since all three disjoint wedges must be chosen once, in any order, while their correlation with W is zero. The Gaussian moment proof gives the limiting squared norm 6 of Z_n³−3Z_n. Comparing norms and the cross term therefore gives
```
6T/N^(3/2) − (Z_n³−3Z_n) → 0 in L².
```
On the third scale the explicit W term contributes 2√2 Z and the T term contributes (√2/3)(Z³−3Z). Adding them yields the stated cubic. The variance of the full third-order remainder tends to 76/3, of which 16 is invisible to this triangle-only correction.

## Exact overlap replay

The replay on n=5 through 9 enumerates wedge pairs as Walsh masks, checks the contracted wedge coefficient and cancellation of other quadratic terms, and checks the signs and multiplicities of the three connected five-vertex types. The limit proof is all-order.

```js
const fact=(n,k)=>Array.from({length:k},(_,i)=>n-i).reduce((a,b)=>a*b,1);
for(let n=5;n<=9;n++){
 const V=Array.from({length:n},(_,i)=>i),E=[],idx=V.map(()=>[]);
 for(const a of V)for(let b=a+1;b<n;b++){idx[a][b]=idx[b][a]=E.length;E.push([a,b]);}
 const bit=i=>1n<<BigInt(i),edge=(a,b)=>bit(idx[a][b]),sign=(a,b)=>a<b?1:-1;
 const W=[];
 for(const c of V)for(const a of V)for(let b=a+1;b<n;b++)if(c!==a&&c!==b)
  W.push([edge(a,c)|edge(c,b),sign(a,c)*sign(c,b),(1<<a)|(1<<b)|(1<<c)]);
 const over=new Map(),dw=new Map();
 function add(M,k,s){M.set(k,(M.get(k)??0)+s);}
 for(const [A,a,va] of W)for(const [B,b,vb] of W){
  if(va&vb)add(over,A^B,a*b);else add(dw,A^B,a*b);
 }
 if(over.get(0n)!==fact(n,3)/2||dw.size!==fact(n,6)/8||
    [...dw.values()].some(x=>Math.abs(x)!==2))throw Error("constant/disjoint");
 const Wsign=new Map(W.map(([k,s])=>[k,s]));
 for(const [k,s] of Wsign)if(over.get(k)!==-2*(n-4)*s)throw Error("wedge contraction");
 let P=0,F=0,S=0;
 for(const [K,z] of over)if(K&&z&&!Wsign.has(K)){
  const A=V.map(()=>[]);let m=0;
  for(const [j,[a,b]] of E.entries())if(K&bit(j)){A[a].push(b);A[b].push(a);m++;}
  if(m!==4)throw Error("stray quadratic");
  const U=V.filter(x=>A[x].length);if(U.length!==5)continue;
  const hub=U.find(x=>A[x].length===4),fork=U.find(x=>A[x].length===3);
  if(hub!==undefined){
   if(z!==6*A[hub].reduce((s,i)=>s*sign(hub,i),1))throw Error("star");S++;
  }else if(fork!==undefined){
   const d=A[fork].find(x=>A[x].length===2), [a,b]=A[fork].filter(x=>x!==d),e=A[d].find(x=>x!==fork);
   if(z!==2*sign(a,fork)*sign(fork,b)*sign(fork,d)*sign(d,e))throw Error("fork");F++;
  }else{
   let x=U.find(i=>A[i].length===1),last=-1,s=1;
   for(let j=0;j<4;j++){const y=A[x].find(i=>i!==last);s*=sign(x,y);last=x;x=y;}
   if(z!==2*s)throw Error("path");P++;
  }
 }
 if(P!==fact(n,5)/2||F!==P||S!==fact(n,5)/24)throw Error("motif counts");
}

```
