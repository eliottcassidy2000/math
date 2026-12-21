# Two-coordinate first-crossing certificates: forward even tail and contracting reverse receipts

[Euler's even-after-crossing height law](./euler-collatz-even-after-crossing-linear-height.md) leaves the odd child open. Combine the [exact Beatty correction maximum](./collatz-first-coefficient-crossing-exact-beatty-maximal-correction.md) with the [smaller-source signed table joins](./collatz-first-side-entry-odd-ascent-ternary-ferrers.md).

Let n≥2, t its first coefficient contraction, o the number of odds so far, y=T^t(n), and δ=y−n. If δ<0 the first-hit descent already succeeded. Otherwise
[
 0\le δ< c_{\max}(o)/3^o=:K_o.
]
Also y is nonzero modulo three for o≥1: after the last odd step it is 2 modulo three, and subsequent halvings preserve nonzeroness.

**Two-coordinate criterion.** If n>8K_o+1, then either of the following certifies descent of n or a join into a smaller source:

1. The next two shortcut operations after y are not both odd. For an immediate even step y/2<n follows from n>δ; for OE, (3y+1)/4<n follows from n>3δ+1.
2. There exists a legal reverse word at y whose multiplier is at most 8/9. Its source z is positive and z≤(8/9)y<n when n>8δ. It therefore certifies the fate of n by strong induction on the smaller source z, even if the original forward path has not yet dropped. Reverse joins and direct drops are kept distinct.

The threshold is linear in o (asymptotically n>1.9236o+1). No near-resonance denominator remains. This does not prove every y lies in one of the two certificates.

## Exact reverse lane compiler

For a reverse word with k symbols, o' inverse-odd operations, write its current source as (2^k y−a)/3^{o'}. Its seed condition is a single residue r mod p with p=3^{o'}. At the least representative r let the source be v. Appending inverse-even doubles v; appending inverse-odd chooses uniquely j∈{0,1,2} such that v+2^k j≡2 mod3, replaces r by r+p j, p by 3p, and v by (2(v+2^k j)−1)/3. Legality follows inductively. If 9·2^k≤8p, the selected word is a qualifying receipt. Any narrower ternary class inside this class needs no further search.

At depths 1,3,6 the three minimal residue certificates are O at y≡2 mod3, EOO at y≡4 mod9, and EOEOOO at y≡10 mod81. The third is a new exact side entry after the first contraction, with slope 64/81. By depth 12 the menu has 13 disjoint ternary classes:
```
[["O",1,2,1],["EOO",2,4,3],["EOEOOO",4,10,6],["EOEOEOOOO",6,433,9],["EOEOOEOOO",6,604,9],["EEEOEOOOOOOO",8,205,12],["EEEOOEOOOOOO",8,3178,12],["EEEOOOEOOOOO",8,4357,12],["EOEOEOEOOOOO",8,2512,12],["EOEOEOOEOOOO",8,1000,12],["EOEOEOOOEOOO",8,5293,12],["EOEOOEOEOOOO",8,3358,12],["EOEOOEOOEOOO",8,1090,12]]
```
Each entry records word, inverse-odd count, residue, length. Together they cover 3023/6561 of all 3-adic residues, or 3023/4374≈69.113% of nonmultiples of three. At depth 22 the count reaches 2,221,612/4,782,969, or ≈69.6726% of the nonmultiples, with 4,190 disjoint classes. These are residue coverage fractions, not empirical prime or Collatz trajectory probabilities.

A reverse word menu alone cannot cover every nonmultiple of three. For any first reverse crossing of coefficient ≤8/9, the Haar weight of its ternary cylinder is 3^{-o'}=2^{-k} A where A=2^k/3^{o'}≤8/9. In the fair binary word model, A^{-1} is a nonnegative martingale since half the next factors are 1/2 and half are 3/2 on that reciprocal. A first O gives a covered ternary class of measure 1/3. Conditional on a first E, the martingale hitting bound for eventual A≤8/9 is at most (8/9)/2=4/9. Hence the sum of the Haar weights of all other first-crossing words is at most (1/2)(4/9)(8/9)=16/81. Even an infinite menu at this contraction ratio covers at most 43/81 of all residues, or 43/54 of nonmultiples of three. It must be complemented by forward certificates rather than made indefinitely wider.

## Keep the same stabilized address

In a given first-crossing forward cylinder of length t, y runs through an arithmetic progression of step 3^o. Thus any reverse receipt modulo 3^{o'} with o'≤o either applies to *every seed in that cylinder* or none. There is no random independent ternary assumption. In the same cylinder, the next two shortcut parities split the integer lift parameter into four residue classes modulo 4, because the step 3^o is odd. Exactly three are covered by the forward part of the criterion. So an uncovered reverse word is not a counterexample; its only remaining dyadic subcylinder is OO, retaining the same marked y.

For a finite example, enumerate first coefficient crossing words through depth 26 and apply only the depth-12 ternary menu when o'≤o:
```
[[1,1,0],[2,1,0],[4,1,1],[5,2,1],[7,3,3],[8,7,5],[10,12,9],[12,30,18],[13,85,61],[15,173,116],[16,476,316],[18,961,676],[20,2652,1615],[21,8045,5066],[23,17637,11845],[24,51033,32891],[26,108950,75787]]
```
At t=26, 75,787 of 108,950 first-crossing cylinders are uniformly reverse-certified for seeds satisfying the linear height bound; the remaining 33,163 each have three out of four dyadic children covered by the direct-forward criterion. Thus 402,637 out of 435,800 child cylinders pass this combined structural test, about 92.3903%. The result does not assert every actual integer there requires the certificate; many already dropped at the first contraction.

### Replay (depth 12 menu and first-crossing cylinder counts)

```js
let K=12,active=[{o:0,p:1,r:0,v:0,w:""}],covers=new Map;
function covered(r,o){let q=1;for(let i=1;i<=o;i++){q*=3;if(covers.has(i+":"+r%q))return true}return false}
for(let k=0;k<=K;k++){let next=[];for(let x of active){if(covered(x.r,x.o))continue;if(9*2**k<=8*x.p){covers.set(x.o+":"+x.r,{...x,k});continue}
next.push({...x,v:2*x.v,w:x.w+"E"});let a=0;while(((x.v+2**k*a)%3+3)%3!==2)a++;next.push({o:x.o+1,p:x.p*3,r:x.r+x.p*a,v:(2*(x.v+2**k*a)-1)/3,w:x.w+"O"});}
active=next}
const menu=[...covers.values()];if(menu.length!==13||menu.reduce((s,x)=>s+3**(8-x.o),0)!==3023)throw Error("menu");
const stats=Array.from({length:27},()=>[0,0]);
function go(k,P,r,v){if(k===26)return;let q=2**k;for(let bit=0;bit<2;bit++){let z=v+P*bit,odd=z%2,RR=r+bit*q,PP=odd?3*P:P,vv=odd?(3*z+1)/2:z/2;if(PP<2*q){stats[k+1][0]++;if(menu.some(m=>m.p<=PP&&vv%m.p===m.r))stats[k+1][1]++;}else go(k+1,PP,RR,vv)}}
go(0,1,0,0);if(stats[26].join()!=="108950,75787")throw Error("cross");
```

This literally joins the marked dyadic first-hit coordinate and the ternary reverse-receipt coordinate. The reverse-only martingale barrier explains why neither viewpoint alone can supply the needed universal descent. The remaining OO cap belongs to actual positive integers, not a randomly resampled address.
