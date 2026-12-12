# A mixed common-disc Pollock terminal must have cube residue even at order ten

**Local result.** In the unramified mixed \((1:3),(1:6)\) sextuple, suppose the first integral terminal occurs on a common rational disc and just one chart becomes integral. Under the full individual primitive cap ten, the integral chart's residue has identically zero derivative. It therefore has degree six or nine and is the cube of a quadratic or cubic. The previously open possibility of a derivative with nine or ten occupied digits is ruled out. Pure-cube mixed terminals and earlier higher-order splits are not excluded here.

Use the [marked inventory](./cauchy_pollock_rational_triple_sextuple_exact_primitive_all_depth_20261212.md). The 18 exact parameters occur in three Frobenius six-cycles. Cycle \(A\) has rational outer level and alternates the nonrational chart-2 labels; \(B\) alternates the two outer levels and has the rational chart-2 label; \(C\) alternates both. On every cycle chart 4 cycles its three distinct labels. A destination digit orbit of size \(d\mid6\) receives a whole source cycle and gets \(6/d\) points from that cycle at each digit. Write \(J\) for the integral read and \(X\) for the cleared but still nonintegral one. Both residue degrees are at most ten by the primitive caps and scaling. The normalized outer read \(U\) has unit sextic lead and degree six in residue.

Let \(s\) be the number of occupied geometric digits. Since \(\bar X\) is constant on them, \(s\le10\). Each digit of occupancy \(m\) contributes at least \(m-1\) roots to \(\bar J'\) by monic factorization after subtracting its one exact \(J\) mark. Consequently a nonzero \(\bar J'\), of degree at most nine, requires \(s\ge9\).

## Chart 2 integral

Cycle \(B\) cannot share a digit orbit with \(A,C\) since its chart-2 label is different. The orbit size for either of \(A,C\) is even, as its chart-2 labels alternate. They may share one orbit or use two. These facts and \(9\le s\le10\) give exactly the following possibilities (the two separate \(A,C\) orbit sizes are unordered).

| \(B\) orbit | \(A,C\) orbit(s) | Contradiction |
|---:|---:|---|
| 3 | one of size 6 | At every one of the six shared digits the rational and a quadratic outer level coincide in residue. Frobenius then makes all three levels coincide, so the sextic \(U\) would have nine roots at that level. |
| 6 | sizes 2 and 2 | \(A\)'s two triple digits force \(\bar U\) to be a cube plus a constant. The six distinct singleton digits of \(B\) have three each at its two exact outer levels. Multiplicity at least three on the three distinct digits of one level already exceeds degree six. |
| 1 | sizes 2 and 6 | The quadratic outer levels coincide in residue at the fixed \(B\) digit, where each supplies three points. If \(C\) has size 6 this gives six more digits for that same level. If \(C\) has size 2, its two triple digits give two more multiplicities of at least three. Either exceeds six. |
| 2 | sizes 2 and 6 | If \(A\) has size 2, its rational fiber gives two triple digits. Otherwise \(B,C\) both have size 2, so each quadratic outer fiber gives two triple digits. In either case this forces \(\bar U\) to be a cube plus constant, incompatible with one level supplying at least three distinct singleton digits on the size-six orbit. |

Here a fiber with two triple digits forces the cube form because its nonzero sextic is proportional to the product of two triple factors. This rules out nonzero derivative throughout this orientation.

## Chart 4 integral

Every occupied orbit has size 3 or 6. Cycle \(B\) charges at least six chart-2 degrees to its orbit, because all its points have the same chart-2 label. Each other orbit costs at least three chart-2 degrees. With a cap of ten there are at most two orbits, so \(s\ge9\) gives exactly a cubic and a sextic orbit.

\(B\) cannot go to the cubic orbit: that orbit would cost at least six chart-2 degrees, and the sextic orbit another six. Nor can \(B\) occupy the sextic orbit alone: in the remaining cubic orbit each of \(A,C\) contributes both quadratic chart-2 labels at each of the three digits, forcing at least six degrees there. Thus \(B\) shares the sextic orbit with exactly one other source cycle. All nine occupied digits contain exactly two points. If the shared cycle were \(A\), all three outer levels would again coincide in residue and \(\bar U\) would have too many roots. Hence the cubic orbit is \(A\), and the sextic orbit carries \(B,C\).

Write \(V\) for the monic cubic of the \(A\) orbit. As \(A\) is rational outer, \(\bar U-\bar t_0=a V^2\) for some unit \(a\). The other two outer levels cannot coincide with the rational one (that forces all nine roots of that level). If the two quadratic levels stayed distinct from each other, each digit of the sextic orbit would have two points at a single outer level. Along with the cubic orbit this gives nine distinct roots of \(\bar U'\), which would force the derivative to vanish and contradict the double multiplicities on the rational level. Thus the two quadratic levels coincide, and the monic polynomial of the sextic orbit is \(V^2+\gamma\) for some nonzero \(\gamma\in\mathbb F_3\).

The nonzero derivative \(\bar J'\) vanishes at every occupied digit, so it is \(cV(V^2+\gamma)\) for \(c\ne0\). In characteristic three a derivative has zero coefficient at degree two. The cube \(V^3\) has none, so the quadratic coefficient of \(V\) must be zero. Irreducibility over \(\mathbb F_3\) forces \(V=Z^3-Z+b\) with \(b\in\{1,2\}\): the other two choices for the linear coefficient make \(Z^3+aZ\) surjective on \(\mathbb F_3\). Irreducibility of \(V^2+\gamma\) forces \(\gamma=1\), since \(\gamma=2\) splits into cubics. Therefore
\[
 \bar J'=c(Z^9-Z+2b),\qquad
 \bar J=c(Z^{10}+Z^2+2bZ)+q_9 Z^9+q_6Z^6+q_3Z^3+q_0.
\]
There are exactly 324 candidate polynomials including the two choices of \(b\) and \(c\). The exact replay tests the normalized chart-4 mark polynomial \(H_4(Y)=Y^3-Y^2+1\) at the three roots of \(V\) and the six roots of \(V^2+1\). Of 324 candidates, 36 pass on the cubic orbit, six pass on the sextic orbit, and **zero pass on both**. This excludes the remaining nonzero derivative case.

As each exact mark has six parameters, the integral reduction has degree at least six by monic factorization. A derivative-zero polynomial over \(\mathbb F_3\) of degree 6–10 is the cube of a quadratic or a cubic, as claimed.

## Exact finite replay


```js
const n=729,pow=[1,3,9,27,81,243],dig=Array.from({length:n},(_,i)=>pow.map(p=>(i/p|0)%3));
const A=Array.from({length:n},()=>new Uint16Array(n)),M=Array.from({length:n},()=>new Uint16Array(n));
const m3=x=>(x%3+3)%3;
for(let a=0;a<n;a++)for(let b=a;b<n;b++){
 let s=0;for(let j=0;j<6;j++)s+=pow[j]*((dig[a][j]+dig[b][j])%3);
 A[a][b]=A[b][a]=s;
 const h=Array(11).fill(0);
 for(let i=0;i<6;i++)for(let j=0;j<6;j++)h[i+j]+=dig[a][i]*dig[b][j];
 for(let j=10;j>=6;j--){h[j-6]+=h[j];h[j-5]-=h[j];}
 let u=0;for(let j=0;j<6;j++)u+=pow[j]*m3(h[j]);
 M[a][b]=M[b][a]=u;
}
const neg=x=>M[2][x],sub=(x,y)=>A[x][neg(y)];
const f=x=>M[x][M[x][x]],ev=(cs,x)=>cs.reduceRight((s,c)=>A[M[s][x]][c],0);
const inv=Array.from({length:n},(_,a)=>M[a].indexOf(1));
if(inv.slice(1).some(i=>i<1))throw Error('not a field');

let tested=0,pass3=0,pass6=0,both=0;
for(const b of [1,2]){
 const V=z=>ev([b,2,0,1],z),digits3=[],digits6=[];
 for(let z=0;z<n;z++){const v=V(z);if(!v)digits3.push(z);if(M[v][v]===2)digits6.push(z);}
 if(digits3.length!==3||digits6.length!==6)throw Error("shape");
 const H4=z=>ev([1,0,2,1],z);
 // V^3+V = Z^9 - Z + 2b; derivative missing exponents are absent.
 for(const a of [1,2])for(let p=0;p<81;p++){
  const J=Array(11).fill(0); J[10]=a;J[2]=a;J[1]=m3(2*a*b);
  let q=p;for(const i of [0,3,6,9]){J[i]=q%3;q=q/3|0;}
  const good3=digits3.every(z=>H4(ev(J,z))===0),good6=digits6.every(z=>H4(ev(J,z))===0);
  tested++;pass3+=+good3;pass6+=+good6;both+=+(good3&&good6);
 }
}
if(tested!==324||pass3!==36||pass6!==6||both!==0)throw Error('unexpected survivors');
console.log({tested,pass3,pass6,both});
```
