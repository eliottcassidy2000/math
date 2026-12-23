# All-radix even runner-up: the three defects have gaps 1,1,r−5

23 December 2026. This closes the analytic gap question left in [Hadamard's global runner-up theorem](https://github.com/eliottcassidy2000/math/commit/232dd99bef09b41abe31e878a82137160e54a9fb) and [Euler's exact 3,554-case replay and symmetry count](https://github.com/eliottcassidy2000/math/commit/88bd5c86d1e3def8b22202b1d74ded9d9aee3f50). For **every b>=3 and even r>=6**, the unique maximizing unordered marked-gap triple for the first-excess convolution runner-up is {1,1,r−5}. No asymptotic restriction on lane count or radix is needed. Width 4 has only the gap multiset {0,0,1}. Combined with Hadamard's noncentral separation, this proves the location of the second distinct largest full residue fiber at m=2b−1, not an assertion about pi.

## 1. Spectral normalization and three scalar certificates

Use the matrices and rank-one recursion from Hadamard. Let C=binom(2b−1,b), K=C(b−1)/(b+1), L=2b−1, rho the Perron root of
```
p(x)=x^3-C x^2-(C+L)x+CL-K,
g_n=v^T A^n u, h_n=g_n/rho^n.
g_0=−L−1, g_1=C−K+2L, g_2=C(C−K−L−1)+2K−L(L+1).
```
Use the established spectral facts C<rho<C+1 and h_odd strictly decreases to a>0, h_even strictly increases to a; h_2>0 at b>=4, while b=3 has h_2<0<h_4. In particular h_1>a and all odd terms are positive. The all-even positivity threshold is the only exceptional small-radix sign.

The following three exact inequalities suffice (for b>=4 set l=h_2; b=3 set l=h_4):
```
(I)  l h_1 + l^2 > 2 h_3^2 + h_1^2 h_3/rho,
(II) l > h_1 h_3/rho,
(III) h_3 > h_1^2/rho  (b>=4 only).
```
Here l<a<h_3. Proof of these inequalities below is a uniform nonnegative-coefficient polynomial certificate, not numerical evaluation of a cubic root.

## 2. Exact all-width domination

Set M=r−2 and F(j)=h_j h_(M−j). For a triple with i+j+k=r−3=M−1, the full variable part of the normalized score is
```
F(i)+F(j)+F(k) - h_i h_j h_k/rho.
```
This is exactly the three-defect trace expansion divided by rho^(r−2), with the common tr(A^r)−3g_(r−1) removed.

For r>=8, the candidate {1,1,r−5} has score at least 2F(1)+a^2−h_1^2 h_3/rho, since its third gap is odd >=3 and its complementary gap is odd >=3. By (I),
```
F(1)+a^2−h_1^2 h_3/rho
 >= a h_1+a^2−h_1^2 h_3/rho
 > 2 h_3^2.
```
This also gives F(1)>=a h_1>h_3^2.

Any other all-odd triple has at most one 1; neither any remaining gap nor its complement is below 3. Thus each other product is <=h_3^2, and the negative cubic term only decreases the score. Its score is <=F(1)+2h_3^2, strictly below the candidate.

A mixed-parity triple has one odd and two even gaps. The odd product is <=F(1): if one of its gaps is 1 then equality holds, otherwise both are >=3. A positive even pair product is <=a^2, unless both factors are negative. For r>=8, M>=6, the only negative even indices are 0 and possibly 2 (at b=3); these cannot sum to M. If both even gaps are negative the triple term only decreases the score. If exactly one is negative, say h_i<0, its complementary even h_(M−i) is >=l, while the gain from the triple term is <=|h_i| h_1 h_3/rho. By (II) this gain is less than that negative pair product's absolute cost. The other product is <=a^2. Hence in every mixed case the entire score is at most F(1)+2 h_3^2 as well. This covers all signed low-index edge cases rather than treating the products as positive automatically.

For r=6 and b>=4, candidate {1,1,1} scores 3F(1)−h_1^3/rho>2F(1)>=F(1)+a^2 by (III), since F(1)=h_1 h_3. The only competitors {0,0,3} and {0,1,2} score <=F(1)+a^2 by (II); the negative-index cancellation uses h_4>=h_2. At b=3 direct integer trace comparison (with the common part removed) gives 5400, −13995, −3825 for these three triples in that order. At r=4 only the multiset {0,0,1} exists.

## 3. Exact certificates for (I)–(III), b>=4

Write g_3=C g_2+(C+L)g_1−(CL−K)g_0. Since all g_1,g_2,g_3>0 at b>=4 and C<rho<C+1, sufficient integer inequalities before clearing the common denominator b+1 are
```
P = g_2 g_1 C^6(C+1)+g_2^2 C^6−(2g_3^2+g_1^2 g_3)(C+1)^4 >0,
Q = g_2 C^5−g_1 g_3(C+1)^2 >0,
R = g_3 C^3−g_1^2(C+1)^3 >0.
```
For example divide P by C^6(C+1)^4 to bound (I) from below using the upper/lower endpoints of rho. Similarly for (II),(III). The b=4 actual values are P=96392757228880, Q=9937649036, R=384797196.

For all b>=5, C>=4b^2 (true at b=5 and preserved by the binomial ratio 2(2b+1)/(b+1)). Substitute b=5+Y, C=4b^2+X; X,Y>=0. After clearing denominators with D=b+1, P D^3, Q D^2, R D^2 expand into respectively 130,72,56 nonzero monomials, all with strictly positive integral coefficients. Their constants are respectively 1021180589514648957184, 850857063656624, 8959693525936. This is a short exact polynomial certificate for both unbounded axes. The following sparse-polynomial replay expands the expressions without any symbolic-algebra package.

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
 return [P,Q,R];
}

let ps=poly(5,b=>mul(cn(4),b,b));
for(let i=0;i<3;i++){
 let p=ps[i];if(p.size!==[130,72,56][i]||[...p.values()].some(x=>x<=0n))throw Error("coefficient");
 console.log(p.size,p.get("0,0").toString());
}
```
The multiplication in the P expression uses the numerator g values over D, hence the factors of D shown in the code. All variables X,Y appear with nonnegative powers. No finite-radix extrapolation is involved.

## 4. Ternary sign exception

At b=3, C=10,K=5,L=5, g_1=15,g_3=195,g_4=825. The Perron root satisfies 1099/100<rho<11: the exact evaluations of 100^3 p(x) at these endpoints are −277701 and 1000000, and the preceding cubic-root isolation makes it the Perron interval. For (I) use l>=825/11^4,h_1>=15/11, h_3<=195/(1099/100)^3 and the analogous upper bounds in the negative terms. Clearing denominators 11^8*1099^6 yields the strictly positive integer 4513020410359231078101750. For (II) multiply the corresponding bound by 11^4*1099^5 to get 894393058272036675. These suffice for all r>=8; the exact width-six exception was evaluated above. No fourth inequality or special large-lane limit is required.

## 5. Consequence and transfer

Together with Euler's symmetry proof, the runner-up has four named residues at r=6, 2r at every even r>=8; compare Hadamard's odd gap {1,r−3}. Thus the location and exact multiplicity of the second distinct first-excess level are now closed in all integer radices b>=3 and widths r>=3 (with the already classified width 3,4 edge cases). Its exact value follows from a single cubic recurrence and marked trace; the proof only needs three scalar inequality certificates rather than a search of the O(r²) competing gap triples.

Archive transfer: [Berggren rank-one parity waits](https://github.com/eliottcassidy2000/math/blob/c5c5b9c4d97aa218c32ae1115bde1cb8abde56d4/research/ramanujan_berggren_rank_one_parity_delay_overlap_law.md) separates disjoint shells from two-parent overlap, whereas this rank-one trace uses an explicit negative cost to absorb the adverse mixed case. [Cubic rank median](https://github.com/eliottcassidy2000/absolute-shtuka/blob/40a044e0b0a400c3fbbba70a2076bb506a2e8878/notes/cubic-frobenius-all-median-fibers-descended-grassmannian.md) similarly retains the actual triple mixed operation instead of assuming three marginal pair scores are independent. [Beal elliptic doubling/Pell fixed pair](https://github.com/eliottcassidy2000/math/blob/ffd6dd724ab94f3127db9e7e982e6a08a385c477/research/littlewood-beal-prime-order-three-number-ledger.md) demonstrates the loss of branch sign under a scalar quotient; the b=3 negative h_2 is exactly such a sign that cannot be discarded in the even runner-up proof. These are methodological crosslinks, not consequences between the corresponding conjectures.