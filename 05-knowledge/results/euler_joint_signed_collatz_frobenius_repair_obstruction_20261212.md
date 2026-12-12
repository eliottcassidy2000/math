# The two signed inverse clocks cannot be repaired independently

Take the actual inverse affine clocks U±(x)=(p+1)x±1 modulo p^r, and their field-digit comparisons V±=(I+N)x±e_0, with r a power of the odd prime p so that the Frobenius interpretation exists. Each U sign is a single p^r-cycle. Each V sign is a union of p^r/(pr) cycles of length pr, by the [affine Frobenius return](./euler_27_collatz_frobenius_carry_moore_elliptic_20261212.md). A free relabeling for either sign separately costs p^r/(pr) successor edits when r≥p: cut a cyclic order into equal length-pr pieces and close them. But **one** relabeling that serves both signs must pay in total at least **p^(r−1)** successor edits and at least **p^(r−1)−1** summed matrix rank, over every field.

Indeed U+ U−^−1 is ordinary addition by 2, one long cycle. V+ V−^−1 is digitwise addition by 2 in the first slot, a disjoint union of p^(r−1) p-cycles. Each shorter target cycle must miss a directed edge in any proposed conjugacy, or its image would be a proper full cycle of the long clock. The Hamming discrepancy of the compound is at most the sum of the two original discrepancies. For rank use the same triangle inequality for products of invertible matrices, and the difference in nullities of P−I for the two compound permutations. Thus the two-sign obstruction can exceed the sum of the two sign-isolated optima by a factor at least r/2. This is a quantitative restriction no one-clock histogram can see.

## At 27, the joint lower bound is already strict

The separate optima cost three apiece. The compound gives nine, but **nine is impossible** for one common relabeling. If the sum of the two errors were exactly nine, each would have to help cut the long addition-by-two cycle into exactly nine consecutive three-site runs. Reason: the compound error is at most nine, and each of its target 3-cycles needs one cut. So the missing ordinary successors are precisely the ends of three-site runs along the long cycle, all in a single residue modulo 3. Every original source in the other two residue classes has both signed moves preserved. Call the omitted source class r0.

Write A=U−, B=U+, and use the same letters with primes for the field operators. If the two preserved residue classes are a,a+1, then AB operates entirely through those classes on a. At x=a+3t (using a in {0,1,2}), it acts on t modulo 9 by t→7t+5a+1. If a=0 or 2, its cube translates by a nonzero multiple of 3, whereas (A'B')³ is identity: its linear part is (I+N)^2 and its displacement e_1 is killed by N². Thus a must be 1 and r0=0.

Now in source class 1 two forced return words are AB and B^−2 A. (The latter goes through 0, then traces a preserved edge backward to 2, then another backward to 1.) They act on t by 7t+6 and 7t+3 respectively. In particular the second preserves the fixed set of the first, namely t≡2 mod 3. In the field chart with coordinates (a,b,c), the corresponding returns are (I+N)^2 x+e_1 and (I+N)^2 x−e_1−e_2. The first fixes exactly a=b=1, while the second shifts b to b+1 there. It does not preserve the fixed set. This is a contradiction independent of how the labels within that set were chosen.

The joint 27-state optimum therefore lies in **[10,19]**. The upper endpoint is a literal relabeling checked below, not a claim of optimality. The general lower bound and strict 27 obstruction are independent of this computational upper witness.

```js

const mod=(a,m)=>((a%m)+m)%m,bal=x=>mod(x+1,3)-1,H=[-1,1],N=27,R=Array.from({length:N},(_,i)=>i);
function V(x,e){let a=bal(x),b=bal((x-a)/3),c=bal((x-a-3*b)/9);return mod(bal(a+e)+3*bal(a+b)+9*bal(b+c),27);}
const U=H.map(e=>R.map(x=>mod(4*x+e,27))),T=H.map(e=>R.map(x=>V(x,e)));
const inv=f=>R.map(x=>f.indexOf(x)),Ut=U.map(inv),Tt=T.map(inv);

const p=[7,26,9,19,23,24,25,8,6,10,11,21,13,20,18,22,2,12,4,5,15,16,14,3,1,17,0];
if(new Set(p).size!==27)throw Error("not labeling");
const e=U.map((g,j)=>g.reduce((s,v,i)=>s+ +(p[v]!==T[j][p[i]]),0));
if(e.reduce((s,v)=>s+v,0)!==19)throw Error(e);

```
