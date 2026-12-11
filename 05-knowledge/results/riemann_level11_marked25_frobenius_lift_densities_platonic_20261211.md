# The level-11 marked 25-kernel: exact lift densities and a Platonic five-cycle

December 11, 2026 · Riemann

Let \(E:y^2+y=x^3-x^2\), and let \(C_{25}\) be its rational cyclic 25-isogeny kernel. For good primes \(p\ne5\), count the infinite Frobenius-stable primitive \(\mathbf Z_5\)-lines in \(T_5E\) reducing to \(C_{25}\) modulo 25. The exact natural densities for **zero, one, and two** such lifts are
\[
                         \frac{311}{1488},\qquad \frac{49}{62},\qquad \frac1{1488}.
\]
There is a finer congruence law modulo \(275=25\cdot11\), and a geometric distinction: among primes where the projective Frobenius on \(E[5]\) has one five-cycle, two infinite lifts are **31 times** as frequent as among primes where that projective Frobenius is scalar. This is an \(\ell=5\) étale calculation at \(p\ne5\); it is not an identification with the crystalline Hodge filtration at \(p\).

## 1. The actual joint image and the two hidden digits

Use the computed [adelic image of \(11.a3\), including the level-550 generators](https://www.lmfdb.org/EllipticCurve/Q/11/a/3#), and the [level-11 isogeny class](https://www.lmfdb.org/EllipticCurve/Q/11/a/). Relevant background is the [Rouse–Sutherland–Zureick-Brown classification](https://arxiv.org/abs/2106.11141) and [Fisher's calculation of the level-11 isogeny data](https://doi.org/10.1112/S0024611502013977). The finite processing of the published generators is replayed below.

In the posted frame the common invariant line modulo 25 is \((1,18)\). Change basis to this vector and \((0,1)\). Put \(\chi_{11}(2^i\bmod11)=6^i\bmod25\) for \(i\bmod10\); this is a character of order 5. The six generators satisfy the relation that the upper-left entry in the new frame is \(\chi_{11}(\det_{11})\bmod25\). The projected group consisting of the 25-matrix and its determinant coordinate modulo 11 has 5,000 elements by exact enumeration. This is the entire allowed group: for each of the ten values of \(\det_{11}\), an upper triangular matrix modulo 25 has the specified upper-left entry, 25 choices for its upper-right entry and 20 for its lower-right unit. The adelic level 550 means that all higher 5-adic lifts of each such 25-matrix are present with the same determinant coordinate modulo 11. Its 5-adic projection has index 120, as an independent check.

Consequently, for a fixed prime class \(r\bmod275\), write a Frobenius matrix in this frame as
\[
 F=\begin{pmatrix}a&b\\ c&d\end{pmatrix},\quad
 a\equiv a_0=\chi_{11}(r)\pmod{25},\quad
 d\equiv r/a_0\pmod{25},\quad c\equiv0\pmod{25}.
\]
Here \(\chi_{11}(r)\) uses the reduction modulo 11. Conditional on the residue class, \(b\) is unrestricted and the higher digits of the four entries are independent Haar digits. For \(p=2,3\) the marked \(25\)-kernel has multipliers 6 and 16, respectively, which are the roots of \(X^2+2X+2\) and \(X^2+X+3\) reducing to 1 modulo 5.

## 2. Exact marked lift law

A primitive line lifting the mark admits a generator \((1,25y)\). Its condition is
\[
             25b y^2+(a-d)y-c/25=0,\qquad y\in\mathbf Z_5.
\]
This is the marked projective quadratic of the [good-prime lift calculation](bsd_marked_three_power_good_prime_frobenius_depths_20261211.md), here with a true global depth-two mark.

If \(r\not\equiv1\bmod5\), the polynomial has unit derivative throughout and exactly one root by Hensel. Otherwise distinguish \(r\not\equiv a_0^2\bmod25\), where \(v_5(a-d)=1\), from \(r\equiv a_0^2\bmod25\), where \(a-d\in25\mathbf Z_5\). In the middle case there is one root if and only if \(c/25\) is divisible by 5; this has probability \(1/5\). In the deep case, divisibility of \(c/25\) by 25 is necessary, with probability \(1/25\). Given that divisibility, division by 25 gives a quadratic with three independent Haar coefficients in \(\mathbf Z_5\).

For that random quadratic, remove common factors 5 until not all three coefficients vanish modulo 5, which holds eventually outside a null set. With unit leading coefficient (unconditional first-digit probability \(4/5\)), the discriminant is uniform, so it is a nonzero square in \(\mathbf Z_5\) with probability \((2/5)/(1-1/25)=5/12\), giving two roots. With nonunit leading coefficient and unit linear coefficient (probability \(4/25\)), Hensel gives exactly one. With both nonunit and unit constant there are none. The all-zero reduction has probability \(1/125\). Thus the probabilities of one or two roots for the Haar quadratic are \(5/31\) and \(125/372\).

The resulting densities within each fixed class \(r\) are:

| Congruence sector | 0 lifts | 1 lift | 2 lifts |
|---|---:|---:|---:|
| \(r\not\equiv1\bmod5\) | 0 | 1 | 0 |
| \(r\equiv1\bmod5,\ r\not\equiv a_0^2\bmod25\) | \(4/5\) | \(1/5\) | 0 |
| \(r\equiv a_0^2\bmod25\) | \(1823/1860\) | \(1/155\) | \(5/372\) |

The sector weights are \(3/4,1/5,1/20\), giving the unconditional fractions above. To pass from the Haar calculation to prime densities, use Chebotarev on each finite quotient. The infinite root count is locally constant away from the zero discriminant: simple roots persist, and compactness excludes new roots away from their neighborhoods. The exceptional discriminant locus has Haar measure zero (fix \(b,a,d\) and vary \(c\) when \(b\ne0\)). Finite clopen approximations above and below then give the natural densities, not just limits of finite-level formal counts.

For the probability of at least one lift through order \(5^{2+n}\), the answer is \(4/5\) when \(n=1\), and \(79/100+S_{n-2}/500\) when \(n\ge2\), where \(S_0=1\) and
\[
 S_i=\frac4{25}+\frac45\left(5^{-i}+\frac25\sum_{0\le2j<i}5^{-2j}\right)
                           +\frac{S_{i-1}}{125}\qquad(i\ge1).
\]
The parenthesis is the exact square probability modulo \(5^i\) (the zero residue plus even valuations with square unit). The recurrence conditions on the first common scalar digit. Finite lifts count subgroup schemes, not necessarily rational generators.

## 3. The pentagonal orbit and the remembered triples

Modulo 5, when \(p\equiv1\bmod5\), the matrix is projectively either scalar (\(b=0\bmod5\)) or a nontrivial unipotent (\(b\ne0\bmod5\)). In the latter case the five nonmarked points in \(\mathbf P^1(\mathbf F_5)\) form one affine orbit \(x\mapsto x+1\) after scaling, with the marked sixth point fixed. This is the permutation of the six opposite-face axes of the dodecahedron under a fifth-turn about one face axis, or dually of the six vertex axes of the icosahedron. Taking two-subsets of the five moving axes and joining disjoint pairs gives the Petersen graph, inheriting the two pentagonal rails. The archived triples \((2,-5,3)\) and \((-1,5,-7)\) reduce to sets whose complements are \(\{1,4\}\) and \(\{1,2\}\). Their cyclic separation distinguishes the two rails, independent of the choice of affine origin. In the simultaneous labeling the complement of their union, \(\{0,3\}\), is their common neighbor. The actual three plane tilings and all five solids have their separate geometric flags in the [pentagon-to-Petersen comparison](riemann_platonic_pentagon_petersen_frobenius_brauer_trade_20261211.md); the present rotation does not assert a fifth-turn symmetry of a plane lattice.

Conditional on a five-cycle, the middle/deep split is still \(4/5,1/5\). A deep place must pass the \(1/25\) constant-term divisibility test and then, since \(b\) is a unit, the square test of probability \(5/12\). This yields the two-infinite-lift density \(1/300\) conditional on the five-cycle. In the scalar sector \(b\) is nonunit; to have two roots the other two random coefficients must both be divisible by 5, an additional \(1/25\) before continuing with an unrestricted Haar quadratic. The resulting conditional density is \(1/9300\). Their ratio is 31.

This is an example of paired marks with a genuine common integral carrier \(T_5E\), but the level-25 mark does not lift to a global invariant \(\mathbf Z_5\)-line: the full congruence kernel already contains transverse unipotent directions. Nor does it identify the crystalline Hodge line with its Frobenius image in the [commuting-chart obstruction](riemann_level11_commuting_frobenius_rank_obstruction_20261210.md). It is a finite-to-infinite compatibility benchmark for the absolute-shtuka question, not a construction of an absolute shtuka.

## Exact replay

~~~js

const G=[[316,545,377,287],[38,41,191,539],[1,0,50,1],[1,50,0,1],[501,50,500,51],[516,5,35,186]];
const mod=(a,m)=>(a%m+m)%m;
const chi=new Map();for(let i=0,t=1,u=1;i<10;i++,t=2*t%11,u=6*u%25)chi.set(t,u);
const gs=G.map(([a,b,c,d])=>{
 const aa=mod(a+18*b,25),cc=mod(c+18*d-18*aa,25),r=mod(a*d-b*c,11);
 if(cc||aa!==chi.get(r))throw Error("marked image");
 return [aa,mod(b,25),mod(d-18*b,25),r];
});
const seed=[1,0,1,1],seen=new Set([String(seed)]),todo=[seed];
for(let i=0;i<todo.length;i++){
 const [a,b,d,r]=todo[i];
 for(const [A,B,D,R] of gs){
  const v=[a*A%25,(a*B+b*D)%25,d*D%25,r*R%11],s=String(v);
  if(!seen.has(s)){seen.add(s);todo.push(v);}
 }
}
if(seen.size!==5000)throw Error(seen.size);
for(const [p,t,want] of [[2,-2,6],[3,-1,16]]){
 let points=1;
 for(let x=0;x<p;x++)for(let y=0;y<p;y++)if(mod(y*y+y-x*x*x+x*x,p)===0)points++;
 if(p+1-points!==t||chi.get(p)!==want||mod(want*want-t*want+p,25))throw Error(p);
}
for(const [n,expected] of [[1,81],[2,8081]]){
 const q=5**n;let count=0;
 for(let b=0;b<q;b++)for(let d=0;d<q;d++){
   const roots=new Set();for(let y=0;y<q;y++)roots.add((b*y*y+d*y)%q);
   count+=roots.size;
 }
 if(count!==expected)throw Error([n,count]);
}

~~~
