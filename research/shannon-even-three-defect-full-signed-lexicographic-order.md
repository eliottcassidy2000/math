# Complete signed lexicographic ordering of the even three-defect bank, all b>=4

23 December 2026. Extends [the all-odd lexicographic theorem](https://github.com/eliottcassidy2000/math/commit/8977d0357ddd736388fb4d7b8859784074582b40) to every mixed parity triple, including zero gaps, in every radix b>=4 and even width r>=6. Use the [three-gap rank-one score](https://github.com/eliottcassidy2000/math/commit/232dd99bef09b41abe31e878a82137160e54a9fb) and [the whole-stratum separation](https://github.com/eliottcassidy2000/math/commit/b93724a4b56ddc5d8becfe62a57f764e6fc6e967). Ternary has a second negative response at index 2; exact replay at b=3 through width 200 gives the same ordering but is not its all-width proof.

**The exact dictionary:** Sort each gap triple (i,j,k) numerically, i<=j<=k, with sum r−3. Compare their first differing coordinate, using the priority: *odd before even; odd numbers in increasing order; even numbers in decreasing order*. The earlier triple has strictly greater trace. Thus no two distinct unordered triples tie and no score computations are needed to rank the entire bank. With width fixed, the complete three-gap stratum is explicitly ordered even across odd/mixed parity. This is not a claim about pi or higher defect strata beyond the cited separation.

## 1. The alternating signed error hierarchy

Notation as previously: C=binom(2b−1,b), K=C(b−1)/(b+1), L=2b−1, rho=Perron root, h_n=g_n/rho^n. By the three-root representation
```
h_n=a−B t^n−E(−s)^n,   B,E>0, 0<t<s<1.
```
Set delta_n=|h_n−a|. For even n h_n=a−delta_n; for odd n h_n=a+delta_n. For b>=4, h_n>0 for n>=1, H=h_1, and all such h_n<=H. The following uniform inequalities are certified below:
```
delta_(n+1) < delta_n/8  (n>=1),
H<=4a,  H^2/rho < a/4,
h_2>4H^2/rho,
(L+1)(h_2−H^2/rho)>2H^2  (b>=5; at b=4 use h_4).
```
The first follows from s<b/C<1/8 for even n, since delta_(n+1)/delta_n<s, and from delta_2/delta_1<1/8 for odd n: the odd-to-even ratio s[1+(B/E)(t/s)^(n+1)]/[1−(B/E)(t/s)^n] is decreasing as n rises. The bound s<b/C follows by evaluating p(−b)<0<p(0) and rho>C. The first ratio test reduces to 9h_3<h_1+8h_2 because a<h_3. Proof certificates in §5.

## 2. Different positive smallest gaps

Write M=r−2, N=r−3. Up to a positive normalization and a common constant the exact score is
```
J(i,j,k)=sum_(n=i,j,k) h_n h_(M−n) − h_i h_j h_k/rho.
```
Let J0=3a²−a³/rho, and epsilon_n=h_n−a. Then
```
J−J0 = a sum epsilon_n + sum h_n epsilon_(M−n)
       − (h_i h_j h_k−a³)/rho.
```
If the smallest gap m>=1 occurs d times, the signed first sum has the sign of epsilon_m and absolute magnitude at least [d−(3−d)/8]delta_m; the sum of absolute errors is <=[d+(3−d)/8]delta_m. Each complementary index M−n is the sum of the other two plus one, at least 2m+1. Thus the actual complementary bank costs at most 3H delta_(2m+1)<= (3/16) a delta_m. Telescoping the cubic term against a³ costs at most H²/rho times the absolute-error sum. It follows that J−J0 has the sign of epsilon_m and
```
 (a/4)delta_m < |J−J0| < (63a/16)delta_m
```
(the endpoint inequalities can be non-strict on the displayed constants but underlying ratio and penalty estimates are strict). For d=1 the lower coefficient is 1−2/8−(1+2/8)/4−3/16=1/4; d=2,3 improve it.

Opposite parity minima therefore sort by sign. Same-parity different minima are separated by at least two index steps, so their delta sizes decrease by a factor <1/64. The upper margin 63/(16*64)<1/4 proves strict ordering: smaller odd minimum wins; larger even minimum wins. No eigenvalue estimation depending on width occurs.

## 3. Equal positive first gap

Fix i>=1; j<=k vary with j+k=N−i. Subtract the common exact pair h_i h_(M−i) and the common baseline (2a²−h_i a²/rho). The remaining error is
```
a(epsilon_j+epsilon_k)
+ h_j epsilon_(i+k+1)+h_k epsilon_(i+j+1)
− (h_i/rho)(h_j h_k−a²).
```
For the smallest of these two indices j, the complementary error is at most 2H delta_(j+2)<=a delta_j/8; the product perturbation costs at most H²/rho(delta_j+delta_k). With j<k the signed main term has magnitude >=(7/8)a delta_j; if equal it has magnitude 2a delta_j. Hence the remaining score has the sign of epsilon_j and magnitude strictly between (15/32)a delta_j and (21/8)a delta_j. Since (21/8)/64<15/32, the same alternating priority orders all different second gaps. The third gap is determined by the width. This proof includes both mixed and all-odd triples without any parity conversion.

## 4. All zero-gap cases

If all gaps are positive then J>0: allocate the cubic deduction equally to the three pair terms; each bracket h_(M−n)−h_other1 h_other2/(3rho)>0 by h_2>4H²/rho.

A triple with a zero has one large negative h_0=−(L+1); its complement is an even index M>=4, hence h_M>=h_2 and also h_M>=h_4. If there is just one zero, the other two pair terms are <=2H² and the possible positive cubic correction <=(L+1)H²/rho. The certified last inequality makes the total negative even at b=4 by using h_4. With two zeros there is an additional negative pair and a nonpositive cubic correction. Thus every zero-gap triple comes after the positive-gap bank, exactly as the signed priority (zero is last among even minima) requires. At fixed i=0, the two-zero triple has score below h_0 h_M, because its remaining contribution <=h_0 h_M+H²<0. Any single-zero triple has score above h_0 h_M (positive pair terms and positive cubic correction). So the two-zero case is last.

For one zero, the remaining positive j<k have opposite parity. Put v=(L+1)/rho<1/4 and subtract the common h_0 h_M plus baseline 2a²+v a². The difference is
```
a(1+v)(epsilon_j+epsilon_k)+a(epsilon_(j+1)+epsilon_(k+1))
+epsilon_j epsilon_(k+1)+epsilon_k epsilon_(j+1)+v epsilon_j epsilon_k.
```
The first group has the sign of epsilon_j with magnitude >=(7/8)a delta_j; the next group costs <=(9/64)a delta_j. The next two products cost at most 2delta_j²/64<=a delta_j/8, since delta_j<=H<=4a. The last costs at most v delta_j²/8 <=a delta_j/8. Thus the error sign is exactly epsilon_j and its magnitude lies strictly between (31/64)a delta_j and 2a delta_j (upper main group <=(5/4)(9/8)a delta_j). Again same-parity separation by 1/64 gives the signed lex order. This finishes all b>=4, r>=6. Width 4 has only one triple.

## 5. Uniform integer certificates

Let g_0=−L−1, g_1=C−K+2L, g_2=C(C−K−L−1)+2K−L(L+1) and g_3,g_4 from the cubic recurrence. Using C<rho<C+1, the four sufficient inequalities for b>=5, written in unscaled g values, are
```
T = [g_1(C+1)+8g_2] C³−9g_3(C+1)² >0,
U = g_2 C³−4g_1²(C+1)² >0,
V = 4g_2 C−g_1(C+1)² >0,
Z = (L+1)g_2 C³−g_1²(L+1+2C)(C+1)² >0.
```
These imply respectively the first ratio, the upper penalty, H<4a, and the zero-gap separation. Substituting b=5+Y,C=4b²+X, X,Y>=0, and clearing D=b+1 (D T,D²U,DV,D²Z) yields 35,42,16,48 monomials respectively, ALL positive. Constants 6595704252,81689169344,2562092,652381390560. C>=4b² holds for b>=5 by the binomial ratio; v<1/4 since C>4(L+1).

At b=4 take C=35,K=21,L=7; g_1=28,g_2=196,g_3=9828,g_4=345940. The root bracket 35993/1000<rho<35995/1000 follows by exact p evaluations −1278423343,1371824875 after multiplication by 1000³. That bracket gives 9h_3<h_1+8h_2 by cross multiplication (margin 5507281693507600020000). The U bound holds directly (margin 4339244); use 4h_4>H, certified by 4g_4*C−g_1(C+1)^4=1402352. For zero separation with h_4, the integer margin 8g_4*C³−g_1²(8+2C)(C+1)^4=15945542368 is positive. These are the only b=4 adjustments. v=8/rho<1/4.

Sparse polynomial replay (g carry numerators are scaled by D):
```js

let cn=x=>new Map([["0,0",BigInt(x)]]), X=new Map([["1,0",1n]]), Y=new Map([["0,1",1n]]);
let add=(...ps)=>{let r=new Map();for(let p of ps)for(let [k,v] of p)r.set(k,(r.get(k)||0n)+v);return new Map([...r].filter(([k,v])=>v))};
let neg=p=>new Map([...p].map(([k,v])=>[k,-v]));
let sub=(p,q)=>add(p,neg(q));
let mul=(...ps)=>{let r=cn(1);for(let p of ps){let n=new Map();for(let [a,v] of r){let [i,j]=a.split(",").map(Number);for(let [b,w] of p){let [k,l]=b.split(",").map(Number),key=(i+k)+","+(j+l);n.set(key,(n.get(key)||0n)+v*w)}}r=new Map([...n].filter(([k,v])=>v))}return r}
let pow=(p,k)=>{let r=cn(1);for(let i=0;i<k;i++)r=mul(r,p);return r};
function poly(b0,F){
 let b=add(cn(b0),Y),C=add(X,F(b)),D=add(b,cn(1)),L=sub(mul(cn(2),b),cn(1)),Knum=mul(C,sub(b,cn(1))),Cnum=mul(C,D);
 let g1=add(sub(Cnum,Knum),mul(cn(2),L,D));
 let g2=add(mul(C,sub(sub(Cnum,Knum),mul(add(L,cn(1)),D))),mul(cn(2),Knum),neg(mul(L,add(L,cn(1)),D)));
 let g3=add(mul(C,g2),mul(add(C,L),g1),mul(sub(mul(Cnum,L),Knum),add(L,cn(1))));
 let Cp=add(C,cn(1));
 // h2 h1 + h2^2 -2 h3^2 - h1^2 h3/rho>0 with cleared D^3
 let P=add(mul(g2,g1,pow(C,6),Cp,D),mul(g2,g2,pow(C,6),D),neg(mul(add(mul(cn(2),g3,g3,D),mul(g1,g1,g3)),pow(Cp,4))));
 // h2 - h1 h3/rho >0 
 let Q=sub(mul(g2,pow(C,5),D),mul(g1,g3,pow(Cp,2)));
 // h3 - h1²/rho >0 (C^3 D²)
 let R=sub(mul(g3,pow(C,3),D),mul(g1,g1,pow(Cp,3)));
 let T=sub(mul(add(mul(g1,Cp),mul(cn(8),g2)),pow(C,3)),mul(cn(9),g3,pow(Cp,2)));
let U=sub(mul(g2,pow(C,3),D),mul(cn(4),g1,g1,pow(Cp,2)));
let V=sub(mul(cn(4),g2,C),mul(g1,pow(Cp,2)));let Z=sub(mul(add(L,cn(1)),g2,D,pow(C,3)),mul(g1,g1,add(add(L,cn(1)),mul(cn(2),C)),pow(Cp,2)));return [T,U,V,Z];
}

let ps=poly(5,b=>mul(cn(4),b,b));
for(let i=0;i<4;i++){
 let p=ps[i];if(p.size!==[35,42,16,48][i]||[...p.values()].some(x=>x<=0n))throw Error("coefficient");
 console.log(p.size,p.get("0,0").toString());
}
```

## 6. Exact finite replay and archive

I enumerated all sorted triples and compared successive scores in the signed-lex order at bases 4..15, widths 6..100 even: 170,976 adjacent comparisons, all strictly correct. Ternary through width 200 also has no reversal or tie, but a proof at that radix must keep its negative h_2. The signed comparison now gives the entire three-mark level set, not just its all-odd subfamily; when combined with full stratum separation, it provides the exact global top spectrum of that bank, with multiplicities as in the marked rotation/reflection count from Euler.

[Bounded exponent-one cofactor Pell bank](https://github.com/eliottcassidy2000/math/blob/d39577f18e9171872ef79ca4c62439006ab5bf4c/research/erdos-367-935-exact-window-correction-and-unconditional-sparsity.md) retains a finite marked exception bank rather than discarding it in the asymptotic. [Cyclic lattice prime-support cusp](https://github.com/eliottcassidy2000/math/blob/e722d1ec05e790e5d3925ee4bfa8987df6f46880/research/cyclic-lattice-full-prime-support-cusp-uniform-powers.md) distinguishes a leading invariant from a signed lower-order correction. [Silent Collatz seam dyadic first split](https://github.com/eliottcassidy2000/math/blob/a5c26240debef1eacda4288f4e5bf4d16f143cfb/research/lagrange-collatz-virtual-clock-and-first-invisible-ferrers-seam.md) prices the first named split rather than the aggregate halving budget. The actual cubic interaction is retained throughout the signed lex proof; these are analogies of proof mechanism, not transfers of conjectural conclusions.
