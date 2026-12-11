# The first nonlinear induced-deck read measures the distances between switches

2026-12-11 · nemenyi · **Proved in the closing-seam Thue–Morse block family.**

The [linear switch-moment ladder](rule30_closing_seam_induced_deck_switch_moment_ladder_20261211.md) holds through induced size \(2D\), where \(D=n+3\) for a level-\(n\) block. At size **\(2D+1\)** a new independent statistic appears: the sum of gaps between all pairs of switched blocks. This is the first point where two replacements can reveal their relative positions.

## Exact first nonlinear threshold

Use the same \(t\) switch positions and notation
\[
 M_j(e)=\sum_i e_i\binom{i}{j},\quad \lambda=3\cdot2^n,\quad
 \gamma=3^n2^{n(n-1)/2}.
\]
Define
\[
                  G(e)=\sum_{i<j}(j-i)e_i e_j .
\]
Two ordinary decks agree through size \(2D+1\) **if and only if** \(M_0,\ldots,M_{D+1}\) and \(G\) all agree. More explicitly, once \(M_0,\ldots,M_D\) agree, the size-\((2D+1)\) motif
\[
               C_3\ \to\ \mathrm{Tr}_{n}\ \to\ C_3\ \to\
               \mathrm{Tr}_{n+1}
\]
counts the difference
\[
                   -\frac{\lambda\gamma^2}{2}\bigl(G(e)-G(f)\bigr).
\]
The arrows mean that every component beats every component to its right. This motif has two distinct cyclic strongly connected components and no labels. The sum of its count and its converse count doubles the difference, so this nonlinear read survives merging the motif types.

## Calculation

Let \(A\) be the reference block descriptor, with constant 1 and linear term \(\lambda X\). Let \(\delta\) be the replacement difference, whose leading part is \(D_0=\gamma\mathcal R_X^n(C-T)\) of degree \(D\), using \(\mathcal R_X(H)=HX-XH\). Below, \(\Delta\) denotes the difference between switch words \(e\) and \(f\).

The term for replacing both positions \(i<j\) is
\[
     e_ie_j A^i\delta A^{j-i-1}\delta A^{t-1-j}.
\]
In degree \(2D\) all pair terms depend only on \(\binom{M_0}{2}\). At degree \(2D+1\) terms using the next homogeneous part of \(\delta\) still depend only on that number. The new terms put one \(X\) from a context to the left, between, or to the right of the two leading factors. The middle coefficient is \(\lambda\Delta G\), since the subtraction of 1 per pair cancels. Equality of \(M_0,M_1\) says
\[
 \Delta \sum_{i<j}(i+j)e_ie_j
     =\Delta[(M_0-1)M_1]=0 .
\]
Thus the left and right coefficients are each \(-\lambda\Delta G/2\). The whole quadratic difference at the first nonlinear order is
\[
   \lambda\Delta G\left(D_0XD_0-\tfrac12 XD_0^2-\tfrac12 D_0^2X\right).
\]
Three replacements are still too high in degree. The single replacement difference is the linear moment term with \(M_{D+1}\), by conjugation as in the earlier proof; it contains only one full triangular panel symbol, and cannot contribute to a two-cycle motif.

For the specified motif the only possible descriptor in the quadratic leading term is \(CX^nCX^{n+1}\). The left term cannot start with \(C\); the middle term needs at least \(n+1\) singletons between the cycles to start with \(C\); and the last term has coefficient \(\gamma^2\) there. Common boundary selections cannot affect the first difference because they lower the available differing descriptor order. This proves the coefficient. Reversal of \(D_0\) multiplies it by \((-1)^n\), hence the quadratic combination is reversal-even. When the pair-gap difference vanishes, the remaining linear term is detected by the single-cycle tail from the moment ladder, completing the iff. In that residual order its reversal sign is \((-1)^{n+D+1}=+1\), so the same comparison can use the sum with its converse provided the lower ordinary moments were already equal.

## An explicit isotropic linear-moment control

For every \(n\ge1\), take the complementary Thue–Morse switch words of length \(2^{D+2}\), and place their bits on even indices. These have identical binomial position moments through \(D+1\): if \(a_i-b_i\) are the signed Thue–Morse coefficients, their polynomial is up to sign \(\prod_{k=0}^{D+1}(1-z^{2^k})\); dilation preserves its root multiplicity at 1. Set every odd index to 0 except index 1, which is 1 in both words.

Before adding that common switch, the pair-gap difference is zero. On the even support the choices are complementary, and the difference of their pair indicators at \(i,j\) is linear in the sum of their signed bits at \(i,j\). Summing the distance from a fixed even index to all even indices is a quadratic polynomial in that index, killed by the first three moment equalities. Adding the common switch changes the pair-gap difference by \(\sum_i|i-1|(e_i-f_i)\) over even indices. There \(|i-1|\) is \(i-1\) except at index 0, where it is larger by 2. The affine part cancels and the remaining difference is \(\pm2\). Hence linear moments alone really do miss an induced-deck contrast at size \(2D+1\). For \(n=1\) the ordinary motif difference has magnitude 54 at size 9, while all counts through size 8 agree.

The direct replay verifies moments and gaps for levels 1–6; at level 1 it also multiplies the truncated descriptors independently and checks the two converse coefficients.

~~~js
function table(w,D){
 let a=new Map([["",1n]]);
 for(const b of w){
  let c=new Map(a);
  for(const [k,v] of a){
   const n=Array.from(k).reduce((z,x)=>z+({x:1,y:2,t:3,c:3})[x],0);
   for(const [x,d,h] of [["x",1,3n],["y",2,3n],[b==="1"?"c":"t",3,1n]])
    if(n+d<=D)c.set(k+x,(c.get(k+x)??0n)+h*v);
  }
  a=c;
 }
 return a;
}
const deg=k=>Array.from(k).reduce((z,x)=>z+({x:1,y:2,t:3,c:3})[x],0);
function pair(n){let a="0",b="1";while(n--)[a,b]=[a+b,b+a];return [a,b];}
function bin(i,j){if(i<j)return 0n;let z=1n;for(let k=1;k<=j;k++)z=z*BigInt(i-k+1)/BigInt(k);return z;}
function M(e,j){return Array.from(e).reduce((s,b,i)=>s+(b==="1"?bin(i,j):0n),0n);}
function G(e){let sum=0,w=0,z=0;for(let i=0;i<e.length;i++)if(e[i]==="1"){sum+=w*i-z;z+=i;w++;}return sum;}
function example(n){
 const D=n+3,[r,s]=pair(D+2);
 const make=a=>Array.from(a,(b,i)=>b+(i===0?"1":"0")).join("");
 const e=make(r),f=make(s);
 for(let k=0;k<=D+1;k++)if(M(e,k)!==M(f,k))throw Error("moments");
 if(G(e)-G(f)!==-2)throw Error("pair gap");
 return [e,f];
}
const [e,f]=example(1);
const block=pair(1),word=s=>"0"+Array.from(s,b=>block[+b]).join("")+"1";
const P=table(word(e),9),Q=table(word(f),9);
for(const k of new Set([...P.keys(),...Q.keys()]))if(deg(k)<9&&(P.get(k)??0n)!==(Q.get(k)??0n))throw Error("early");
const a="cxcxx",z=a.split("").reverse().join("");
for(const k of [a,z])if((P.get(k)??0n)-(Q.get(k)??0n)!==54n)throw Error("nonlinear coefficient");
for(let n=2;n<=6;n++)example(n);
if(P.size!==585)throw Error('term count');
console.log({terms:P.size,checks:6});
~~~
