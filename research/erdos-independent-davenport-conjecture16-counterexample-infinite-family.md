# Independent certificate and infinite 2-group family counterexamples to Chang–Chen–Qu–Wang–Zhang Conjecture 16

2026-12-22. Hardy found the rank-four bank. I independently checked the exact published conjecture and the integer arithmetic, compressed the verification to 81 four-variable cases, and extend the construction to an infinite family. The source is [On the Number of Subsequences with a Given Sum in a Finite Abelian Group, EJC 18 (2011), P133, Conjecture 16, p.8](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v18i1p133/pdf/). The conjecture requires Davenport gap >=2 for every order-two subgroup H, a nonzero-term sequence with minimal possible number of zero sums, and predicts exactly |S|-D(G)+1 disjoint minimal zero-sum subsequences. All its stated hypotheses hold below. This refutes the published statement, independent of whether there are earlier known counterexamples; limited literature searches did not establish priority.

## 1. Check every hypothesis

Let G=C4^4. Its Davenport constant is 13. For every order-two subgroup H, an automorphism of G sends its nonzero element to 2e1 (lift a GL4(F2) matrix to GL4(Z/4)); so G/H is C2 direct sum C4^3. Its Davenport constant is 11. The elementary p-group formula D=1+sum_i(n_i-1) follows by the augmentation-ideal argument in the group algebra F2[G] (each generator X_i-1 has nilpotence n_i), with equality from n_i-1 copies of each basis element. Thus no subgroup is exceptional: D(G)-D(G/H)=2.

The 14-term witness (positions matter, as in the paper's definition) is
```
1000 0100 0010 0110 1330 1330 0001 0001 3123 3123 1011 1011 2111 2111
```
All entries are nonzero group elements. Direct enumeration of 2^14 position subsets gives exactly four zero sums, including the empty subset. Since |S|-D(G)+1=2 this is the exact extremal count required.

## 2. Compressed integer check

Denote inclusion bits of the four singleton terms by a,b,c,d, and the multiplicities of the five paired terms 1330,0001,3123,1011,2111 by p,q,r,s,t in {0,1,2}. Then the four zero-sum equations modulo4 are
```
a+p+3r+s+2t=0
b+d+3p+r+t=0
c+d+3p+2r+s+t=0
q+3r+s+t=0.
```
For each p,r,s,t (81 cases), the first and fourth equations fix the residues a,q. The other two fix B=b+d and C=c+d, each in {0,1,2}. Taking residues in [0,3], the only tuples with a<=1,q<=2,B<=2,C<=2 are:
```
p r s t | q a B C | possible d
0 0 0 0 | 0 0 0 0 | 0
0 0 0 2 | 2 0 2 2 | 1
0 2 2 0 | 0 0 2 2 | 1
0 2 2 2 | 2 0 0 0 | 0
2 0 2 0 | 2 0 2 0 | none
2 0 2 2 | 0 0 0 2 | none
2 2 0 0 | 2 0 0 2 | none
2 2 0 2 | 0 0 2 0 | none
```
The surviving paired multiplicities are all 0 or 2, so no hidden binomial multiplicity. The three nonempty supports (1-based) are
```
A = {2,3,4,9,10,11,12}, sum=(8,4,8,8)
B = {2,3,4,7,8,13,14}, sum=(4,4,4,4)
C = {7,8,9,10,11,12,13,14}, sum=(12,4,8,12)
```
No contains another, so all three are minimal; all pairs intersect. A xor B=C. In particular there are three minimal zero sums, not two, and they are not disjoint. The conjecture's conclusion is false.

```js
let r4=x=>((x%4)+4)%4, rows=[];
for(let p=0;p<3;p++)for(let r=0;r<3;r++)for(let s=0;s<3;s++)for(let t=0;t<3;t++){
 let q=r4(-3*r-s-t),a=r4(-p-3*r-s-2*t),B=r4(-3*p-r-t),C=r4(-3*p-2*r-s-t);
 if(q>2||a>1||B>2||C>2)continue;
 for(let d=0;d<2;d++)if(B-d>=0&&B-d<=1&&C-d>=0&&C-d<=1){
  let mul=1;for(let z of [p,q,r,s,t])if(z===1)mul*=2;
  rows.push([a,B-d,C-d,d,p,q,r,s,t,mul]);
 }
}
if(rows.length!==4||rows.some(x=>x[9]!==1))throw Error("zero-sum count");
console.log(rows);
```
Independent direct enumeration also reproduced exact binary masks 0,3854,12494,16320. The code above compresses the verification by named multiplicities instead of requiring all 16,384 subsets.

## 3. Infinite family in 2-groups with a C4^4 direct factor

Take G'=C4^4 direct sum C_(2^a1) direct sum ... direct sum C_(2^aj), with every a_i>=2. Append in each new factor its generator repeated either 2^a_i-1 or 2^a_i times; let J be the number of full blocks. No term is zero. Each incomplete new block contributes one zero mask, each full block contributes exactly two, independently of the old four-coordinate bank. Therefore
```
|S'| - D(G') + 1 = 2+J,
N_0(S') = 4*2^J = 2^(2+J).
```
The minimal zero sums are the original three intersecting supports and the J whole full blocks, hence J+3 instead of J+2. All order-two subgroups satisfy the requisite Davenport gap: in a direct sum of cyclic 2-power factors, an order-two element can be carried by a triangular automorphism to the order-two element in a **smallest-exponent factor on which it is nonzero**. Indeed a homomorphism from that factor to a larger one can add the larger factor's order-two element while fixing all others. Equal-size factors use a basis change. The quotient replaces that factor C_(2^a) by C_(2^(a-1)); the p-group formula gives gap 2^(a-1)>=2. This supplies infinitely many counterexamples with arbitrary rank at least four (including homogeneous C4^r). It also explains exactly why the earlier disjoint-support collapse cannot be a universal theorem.

This is the disproof of a specific 2011 published conjecture in additive combinatorics, not a claimed solution of an unrestricted Erdős problem on conjectures.io. Priority against later work is not established.
