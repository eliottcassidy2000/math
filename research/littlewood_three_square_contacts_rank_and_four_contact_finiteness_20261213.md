# The three-contact square-sum port is governed by elliptic rank

Start with the atlas’s [two-contact rational compiler](https://github.com/eliottcassidy2000/abstract-structures/commit/6bbdf8febb3ee427b36742aed6d9fb932a7cf5f3), where a conic lets one insert a label in any prescribed positive rank interval, and [the seeded three-contact obstruction](https://github.com/eliottcassidy2000/abstract-structures/commit/88f0564746c068be5802d40a5d783f6079d2372a), where the old labels 1,2,3 fail. The exact replacement for the conic's automatic density is positive Mordell–Weil rank.

**Theorem.** Fix three distinct positive rational labels a,b,c and any finite list D of distinct forbidden neighbors disjoint from them. The admissible rational x for which x+a,x+b,x+c are squares and x+d is not a square for d in D are dense in the positive real axis **if and only if**
```
E: y²=(x+a)(x+b)(x+c)
```
has positive rank over Q. In rank zero the set of eligible x is finite even before imposing the nonedges. Four fixed distinct labels, instead of three, always permit only finitely many simultaneous rational contacts. Multiplying all labels by a common rational square preserves these statements, and a common integer square at the end makes any finite construction integral.

## Why doubling gives the three required squares

An eligible x gives an E(Q) point by multiplying the three square roots, so rank zero implies finiteness by Mordell–Weil. Conversely take any non-torsion P∈E(Q). Let R=(u,v) be a nonzero multiple of P and write w=x(2R). The tangent line L(X) at R satisfies
```
L(X)² − (X+a)(X+b)(X+c) = −(X−u)²(X−w).
```
At a root e=−a,−b,−c this gives w−e=(L(e)/(u−e))². These denominators are nonzero because R is not a two-torsion point. Thus x(2mP) satisfies all three square conditions. The doubles lie in the identity component of E(R), and are dense there because a non-torsion element of the real circle group generates a dense subgroup. The branches above x>0 are in that component, connected to infinity along the right-hand branch of the cubic. Every positive interval therefore contains infinitely many distinct x(2mP).

## Why each unwanted fourth contact removes finitely many values

For d distinct from a,b,c, put z²=x+d. The same point gives a rational point on
```
y²=(z²+a−d)(z²+b−d)(z²+c−d).
```
The sextic has six distinct roots over the algebraic closure: the three constants are pairwise distinct and nonzero. The smooth projective hyperelliptic model has genus two. By [Faltings's theorem](https://geodesic.mathdoc.fr/item/IM_1983__73_143051/) it has finitely many rational points, hence finitely many x. Deleting a finite union of these obstructions and the finitely many old labels preserves density. The same genus-two curve establishes the four-contact finiteness assertion without assuming positive rank. This is an arithmetic bottleneck, not a real one or a single-prime local one: at each finite prime, a p-adically large square x makes every factor x+a_i a square by the local square-neighborhood of 1. No uniform bound, effective forbidden list, or arbitrary 3-degenerate induced-label theorem is claimed.

## Examples

* For 1,2,3, write t=x+2. Then the necessary equation is y²=t³−t. A nonzero point with t>2 gives the rational right triangle with legs (t²−1)/|y| and 2t/|y| and area one, contrary to [Fermat's original square-area descent, translated in Arithmetica](https://cs.uwaterloo.ca/~cbruni/CO480Resources/references/CO480MayAug2017/arithmetica.pdf#page=305). This is the seeded failure from the two-contact card.
* For 3,8,15, P=(1,24) lies on E. Doubling gives x(2P)=−311/144, so on the integral short model x'=9x+78, y'=27y, the doubled x' is 937/16. Nagell–Lutz integrality of torsion on a short integral model shows P has infinite order. In particular every positive interval works for these three anchors. For example x(4P)=1186583249569/108377907264 lies in (10,11), gives rational square roots for x+3,x+8,x+15, and misses 24: the numerator of x+24 has 5-adic valuation one and the denominator is prime to 5.

## Exact example replay (Node)

```js
console.log((()=>{
const abs=x=>x<0n?-x:x;function gcd(a,b){while(b)[a,b]=[b,a%b];return abs(a);}
function Q(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero");if(d<0n){n=-n;d=-d;}let g=gcd(n,d);return [n/g,d/g];}
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),neg=a=>[-a[0],a[1]], sub=(a,b)=>add(a,neg(b)),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]);
const str=a=>a.map(String).join("/"),C=n=>Q(BigInt(n));
function db([x,y]){const m=div(add(add(mul(C(3),mul(x,x)),mul(C(52),x)),C(189)),mul(C(2),y));
 const w=sub(sub(mul(m,m),C(26)),mul(C(2),x)), z=sub(mul(m,sub(x,w)),y);
 return {P:[w,z],roots:[-3,-8,-15].map(e=>{const h=add(y,mul(m,sub(C(e),x)));return div(h,sub(x,C(e)));})};}
let p=[C(1),C(24)], ans=[];
for(let i=0;i<4;i++){let a=db(p);p=a.P;ans.push([p.map(str),a.roots.map(str),Number(p[0][0])/Number(p[0][1])]);}
if(ans[0][0][0]!=="-311/144" || ans[1][0][0]!=="1186583249569/108377907264")throw Error("doubling");
let N=1186583249569n+24n*108377907264n;if(N%5n!==0n||N%25n===0n||108377907264n%5n===0n)throw Error("nonedge");
return ans.slice(0,2);})());
```


## A one-exception family: (3,8,k²−1)

For every integer k≥4 except k=6 this triple admits dense insertion. At k=6 its **only** positive three-contact insert is x=1. In the shifted variable t=x−1 write E_k as y²=(t+4)(t+9)(t+k²), with P=(0,6k). After passage to the integral short model with abscissa Z=9t+3(13+k²), the doubled abscissa is
```
Z(2P)=((36+13k²)/(4k))²−6(13+k²).
```
If k is odd or 4|k, the displayed square has negative 2-adic valuation. If any prime ≥5 divides k, its valuation in this term is negative too. If 27|k, use 3 instead: the numerator has 3-adic valuation exactly 2 and the denominator at least 3. Thus Nagell–Lutz proves P non-torsion except possibly k=6 or k=18 (k=2 is below the family). For 18 the replay gives Z(4P)=52656918499/53831569, not integral. For 6 the chosen P has order three and the entire curve has rank zero: set u=x+3, then write u=4(Z−3), y=8W+4Z+4; the resulting curve W²+ZW+W=Z³−19Z+26 is [LMFDB 30.a6 / Cremona 30a2](https://www.lmfdb.org/EllipticCurve/Q/30/a/6), with rank zero and twelve rational torsion points. The original u-coordinates give all twelve points: infinity; (u,y)=(−32,0),(−5,0),(0,0); and (−20,±60),(−8,±24),(4,±36),(40,±360) on y²=u(u+5)(u+32). Only u=4 and u=40 correspond to positive x. The latter is x=37 and already x+3=40 is not a square. Thus the triple 3,8,35 works at precisely one real rank position, even though 3,8,15 and every other member in this family allow all positive intervals.

```js
console.log((()=>{
const abs=x=>x<0n?-x:x;function gcd(a,b){while(b)[a,b]=[b,a%b];return abs(a);}
function Q(n,d=1n){n=BigInt(n);d=BigInt(d);if(!d)throw Error("zero");if(d<0n){n=-n;d=-d;}let g=gcd(n,d);return [n/g,d/g];}
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),neg=a=>[-a[0],a[1]], sub=(a,b)=>add(a,neg(b)),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]);
const str=a=>a.map(String).join("/"),C=n=>Q(BigInt(n));

function db([x,y],k){const A=13n+k*k,B=36n+13n*k*k;
 const m=div(add(add(mul(C(3),mul(x,x)),mul(C(2n*A),x)),C(B)),mul(C(2),y));
 const w=sub(sub(mul(m,m),C(A)),mul(C(2),x));
 return [w,sub(mul(m,sub(x,w)),y)];}
return [4n,5n,6n,18n].map(k=>{const p=[C(0),C(6n*k)],r=db(p,k), t=db(r,k);return [String(k),r.map(str),t.map(str),str(add(mul(C(9),t[0]),C(3n*(13n+k*k))))];});
})());
```
