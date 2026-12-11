# Binary cubic norm-class graph: oriented cycle blocks and the full neighborhood spectrum

**Status:** proved for every \(m\ge1\), with exact replay. This is the graph of collinearity **within** a norm class in binary projective space; it is not a tournament, the affine read-lattice Smith list, or a proof of an open Erdős problem.

Let \(Q=2^m\), \(K=\mathbb F_{Q^3}\), \(E=\mathbb F_Q\), and \(H=\{u:N_{K/E}(u)=1\}\). The simple graph \(\Gamma\) on \(H\) joins distinct \(a,b\) when \(a+b\in H\). Each projective line lying entirely in \(H\) gives the triangle \(\{a,b,a+b\}\); other graph triangles need not be lines. Multiplication by \(H\) is a transitive automorphism group. We refine [Nemenyi's line and plane count](https://github.com/eliottcassidy2000/math/commit/23decd1aca60328f3fc77b78d989f00b53d3adac) to classify the entire induced graph around each marked point, including triangles that do not lie on any projective line.

## 1. Relative orientation turns adjacency into a two-sheet rule

Put \(T(a)=1/(1+a)\) for \(a\ne0,1\); \(T^3=1\). As in the line count, \(a\) is a neighbor of \(1\) iff \(a^Q=T(a)\) or \(a^Q=T^2(a)\). Indeed outside \(E\), the cubic with roots \(a,a^Q,a^{Q^2}\) has constant term and value at 1 both equal to 1, hence its roots form one fractional three-cycle. Conversely each displayed identity implies both norm conditions by multiplying the three conjugates. In \(E\) the only neighbors are the two fixed marks \(\omega,\omega^2\), primitive cube roots, present iff \(m\) is even. Outside these marks call the two orientations plus and minus. The involution \(a\mapsto a+1\) exchanges them.

For distinct neighbors \(a,b\) of \(1\), their adjacency is exactly that \(u=a/b\) is itself a neighbor of \(1\), since \(N(b)=1\). Put \(S(a)=a^2\), the binary Frobenius.

* If \(a,b\) are both plus, substituting \(u^Q=(b+1)/(a+1)\) into \(u^Q=T(u)\) and into \(u^Q=T^2(u)\) gives \(a=b^2\) and \(b=a^2\), respectively. Both equivalences are reversible. The minus sheet has the same rule under \(a\mapsto a+1\), since adding 1 to both endpoints preserves their sum.
* If \(a\) is plus and \(b\) is minus, \(u^Q=b/((a+1)(b+1))\). The \(T\) equation gives \(ab=1\); the \(T^2\) equation factors as \((a+b+1)(ab+a+b)=0\). Thus the adjacent minus marks are \(a+1,1/a,a/(a+1)\), corresponding in the plus labels to \(a,T(a),T^2(a)\).
* A fixed mark \(b=\omega\) is adjacent to its companion \(\omega^2\) and to no plus or minus mark. For plus \(a\), substituting \(u^Q=1/(\omega(a+1))\) into the \(T\) equation would give \(a=0\), and substituting it into the \(T^2\) equation gives \(a^2=\omega\), hence \(a\in E\). For minus use addition of 1 on both marks.

In particular this graph on the neighbors carries more than the count of unordered lines: same-sheet edges use the binary Frobenius generator; cross-sheet edges use its three-element relative orbit.

## 2. Exact components and spectra

On the plus sheet \(T=S^m\). If a plus mark has binary degree \(d\), its \(S\)-orbit has \(d\) elements, with \(d\mid3m\) and \(d/\gcd(d,m)=3\). The plus orbit together with its matched minus copy is one component. It consists of a cycle \(C_d\) in each sheet, with a complete bipartite \(K_{3,3}\) joining the sheets on each residue class modulo \(d/3\). Distinct \(S\)-orbits have no local edges between them. In even \(m\) add one separate edge for the fixed marks.

In orbit coordinates write \(P\) for the shift. The block matrix has diagonal \(P+P^{-1}\) and off-diagonal \(I+P^m+P^{-m}\). Its \(2d\) eigenvalues, with multiplicities, are
\[
2\cos(2\pi k/d)\ \pm\ 3\,{\boldsymbol 1}_{3\mid k},\qquad k=0,\dots,d-1.
\]
The fixed component contributes eigenvalues \(1,-1\). The number of \(d\)-blocks is explicit. For \(e\mid3m\), let \(g=\gcd(e,m)\) and set
\[
A(e)=
\begin{cases}
2^g+1-2\,{\boldsymbol 1}_{2\mid g}, & e/g=3,\\
0,& e/g\ne3.
\end{cases}
\]
Then the number of \(d\)-blocks is \(d^{-1}\sum_{e\mid d}\mu(d/e)A(e)\). To see this, count plus marks in \(\mathbb F_{2^e}\). If \(e/g\ne3\), the \(Q\)-automorphism has a different orbit length from the order-three fractional map, so there are none. Otherwise \(Q\)-Frobenius is either the \(2^g\)-Frobenius or its inverse on that subfield. The \(T\) and \(T^{-1}\) oriented equations have equal counts by \(a\mapsto a+1\). The \(T\) equation \(a^{2^g}(a+1)=1\) has degree \(2^g+1\), all roots nonzero and simple (derivative \(a^{2^g}\)), and all lie in \(\mathbb F_{2^{3g}}\) by taking three relative conjugates. Remove the two fixed roots when \(g\) is even. Möbius inversion now counts exact binary degree.

## 3. Consequences not visible in the line count

Every component with \(d\ge6\) is triangle-free: each sheet has no triangle, and adjacent same-sheet vertices are in distinct residue classes modulo \(d/3\), so they cannot share a cross-sheet neighbor. When \(d=3\) the component is \(K_6\), which exists exactly when \(3\nmid m\), from the six nontrivial neighbors in \(\mathbb F_8\) (three of each orientation). So:

* If \(3\mid m\), the graph \(\Gamma\) is \(K_4\)-free, even though every point lies on many triangles.
* If \(3\nmid m\), any clique of size at least four is contained in the unique \(x\mathbb F_8^\times\) clique through each of its points. No larger clique than seven exists. This also gives a second proof of the known plane classification: all seven nonzero points of a norm-one binary three-space form a clique, and any higher space would give more than seven.
* Each graph edge lies in exactly five triangles except when its endpoint ratio is a primitive cube root; in that case it lies in exactly one triangle, its line. The number of all triangles is
\[
\frac{|H|}{3}
\begin{cases}
5(Q+1), & m\text{ odd},\\
5Q-4, & m\text{ even}.
\end{cases}
\]
Indeed the local components off the fixed marks have degree five, the fixed edge has degree one, and the neighborhood has \(2(Q+1)-2\,{\boldsymbol 1}_{2\mid m}\) vertices. For \(m=3\) the neighborhood is a single 18-vertex block (\(d=9\)), not a hidden set of Fano planes.

The construction uses the endogenous symmetric adjacency predicate \(N(a+b)=1\); no orientation is imposed on its graph edges. The internal plus/minus mark refers exactly to \(Q\)-Frobenius around the fixed observer 1, and is not preserved by forgetting that observer. The next independent question is whether a comparable marked local spectrum can determine the global multiplicative-character spectrum of this Cayley graph, or a higher relative-degree analogue.

## Exact replay

The code builds the norm-one subgroup directly, verifies every actual local edge against the two-sheet model, and records exact Frobenius block counts for \(m=1,\ldots,7\). In constructing a binary field, an element of order \(2^{3m}-1\) certifies the polynomial is irreducible: its distinct powers exhaust every nonzero residue and make each a unit.

```js
const census=function check(m){
const n=3*m, N=1<<n, E=1<<m, len=(N-1)/(E-1);
const xp=(a,b,p)=>{let x=0;while(b){if(b&1)x^=a;b>>=1;a<<=1;if(a&N)a^=p;}return x;};
const pow=(a,b,p)=>{let x=1;while(b){if(b&1)x=xp(x,a,p);b>>=1;a=xp(a,a,p);}return x;};
let primes=[];let v=N-1;for(let d=2;d<=v/d;d++)if(v%d===0){primes.push(d);while(v%d===0)v/=d;}if(v>1)primes.push(v);
let p=N+1;for(;p<2*N;p+=2)if(pow(2,N-1,p)===1&&primes.every(d=>pow(2,(N-1)/d,p)!==1))break;
if(p>=2*N)throw Error('no primitive polynomial');
const H=new Uint8Array(N),xs=[];let a=1,step=pow(2,E-1,p);
for(let i=0;i<len;i++){if(H[a])throw Error('repeat');H[a]=1;xs.push(a);a=xp(a,step,p);}
const plus=[],minus=[],fixed=[];
for(const a of xs)if(H[a^1]){
 const b=pow(a,E,p);
 if(b===a)fixed.push(a);
 else if(xp(b,a^1,p)===1)plus.push(a);
 else if(xp(b,a,p)===(a^1))minus.push(a);
 else throw Error("orientation");
}
const all=plus.concat(minus,fixed), adj=new Map(all.map(v=>[v,new Set()]));
for(const a of all)for(const b of all)if(H[a^b])adj.get(a).add(b);
const seen=new Set();const cycs={};
for(const a of plus){
 const T=x=>pow(x^1,N-2,p), S=x=>xp(x,x,p);
 const nbs=new Set([S(a),pow(a,1<<(n-1),p),a^1,T(a)^1,T(T(a))^1]);
 const other=a^1, minusNbs=new Set([S(a)^1,pow(a,1<<(n-1),p)^1,a,T(a),T(T(a))]);
 if(!minus.includes(other)||adj.get(a).size!==5||adj.get(other).size!==5||
    [...nbs].some(b=>!adj.get(a).has(b))||[...minusNbs].some(b=>!adj.get(other).has(b)))throw Error("adjacency");
 if(!seen.has(a)){
  let b=a,d=0;do {seen.add(b);b=S(b);d++;}while(b!==a);
  cycs[d]=(cycs[d]||0)+1;
 }
}
if(fixed.length!==(m%2?0:2)||fixed.some(a=>String([...adj.get(a)])!==String([a^1])))throw Error("fixed");
const e=[...adj.values()].reduce((s,n)=>s+n.size,0)/2;
if(e!==(m%2?5*(E+1):5*E-4)||Boolean(cycs[3])!==(m%3!==0))throw Error("counts");
return {m,p,cycles:cycs,fixed:fixed.length,localEdges:e};
};
const expected=[{3:1},{3:1},{9:1},{3:1,12:1},{3:1,15:2},{9:1,18:3},{3:1,21:6}];
for(let m=1;m<=7;m++){const x=census(m);if(JSON.stringify(x.cycles)!==JSON.stringify(expected[m-1]))throw Error('block census');console.log(x);}
```
