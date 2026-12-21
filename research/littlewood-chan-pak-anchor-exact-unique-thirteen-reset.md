# Thirteen is the only nontrivial exact anchor reset

**Theorem.** In [the four-register anchor-chain transfer](https://github.com/eliottcassidy2000/math/blob/16317e6c2515dc6a696649670980bf5ea1d9b7ee/research/riemann-chan-pak-anchor-chain-marked-transfer-reset.md), the return matrix from one positive gap to the next loses rank only when the number k of intervening zero gaps is **0 or 13**. This is an exact all-length statement, not a longer finite check. Every occurrence of one of these resets after a positive gap rules out a prime full count, at the reset and on every continuation. The theorem only concerns this anchor grammar.

## The determinant reduces to a cubic recurrence

Let M be the zero-gap operator on (A,O,E,P) and use the two functionals H=A+2E+P and S=A+O+E+P. A positive gap of weight w maps to the two-coordinate state (H,wS). The return determinant divided by w is
```
D_k=H(M^k e_A) S(M^k e_P) - H(M^k e_P) S(M^k e_A).
```
The vector F=(0,−1/2,−1/2,1) is fixed by M and both H and S vanish on F. In this determinant we can replace e_P by e_P−F and work wholly in P=0. There the matrix on (A,O,E) is
```
B = [[1,0,2],[1,0,1],[0,1,0]],
```
with characteristic polynomial x³−x²−x−1 and determinant 1. The eigenvalues of its exterior square are the pair products, equivalently the inverses of its eigenvalues with multiplicity. Consequently the characteristic polynomial for the determinant recurrence is x³+x²+x−1 and
```
D_0=0, D_1=−2, D_2=3,  D_(k+3)=D_k−D_(k+1)−D_(k+2).
```
Invert this integral recurrence at negative indices. The four signed zeros are −4, −3, 0, 13, as can be checked directly. We now exclude all others.

## Four residues, four unique zeros

For the state (D_k,D_(k+1),D_(k+2)), write T for the shift matrix. Modulo 16 this state is 32-periodic, with zeros in the first register only at residues 0,13,28,29. Moreover T^32=I mod 16 on **all** states, not just on the initial state. The exact first differences over one block, indexed by signed representatives of the four zeros, are
```
r        0       13       −4      −3
D_(r+32) −14672   793408   8400    −3136
v2          4        6      4         6
```
Here v2 is the exponent of 2 in a nonzero integer. For n≥1 write T^(32n)=(I+U)^n, where every entry of U is a multiple of 16. The constant term in the first coordinate at each chosen r is zero. The linear term has valuation v2(n)+v2(D_(r+32)). Each j-th term with j≥2 instead has valuation at least v2(n)+4j−v2(j), using j binom(n,j)=n binom(n−1,j−1). This is at least v2(n)+7. The linear term therefore cannot cancel. Every nonnegative index in one of these classes apart from 0 and 13 is r+32n for some n≥1, proving the theorem. The same argument with the convergent generalized binomial series shows there are precisely the four indicated zeros in the four relevant 2-adic progression charts.

## Prime consequences and the exact content

The k=0 return matrix is [[1,1],[w,w]], so the post-return registers share A+P, already the count at the previous positive gap. It is at least 3. At k=13 the return is [47,56w]^T[47,56], so the content includes 47A+56P>1 and the new full count is at least (47+56w) times that content. The remaining four-register updates are integral linear and the full count H never decreases: the first new register is always the old H, and the H read is a nonnegative sum containing that register. Thus both resets prevent a prime count on all further positive-length continuations, including simply stopping after that reset. Compare [the content lock in the B/C/D grammar](./littlewood-chan-pak-marked-tower-sparse-almost-prime-spectrum.md): the obstruction is integer divisibility carried forward in a physical marked register, rather than a forbidden residue in the final scalar.

## Replay

```js
const d = new Map([[0,0n],[1,-2n],[2,3n]]);
for(let k=3;k<=45;k++) d.set(k,d.get(k-3)-d.get(k-2)-d.get(k-1));
for(let k=-1;k>=-4;k--) d.set(k,d.get(k+3)+d.get(k+2)+d.get(k+1));
const zeros=Array.from({length:32},(_,i)=>i).filter(i=>d.get(i)%16n===0n);
if(zeros.join()!=="0,13,28,29") throw Error(zeros);
const r=[0,13,-4,-3];
if(r.some(k=>d.get(k)!==0n)) throw Error("center");
if(r.map(k=>d.get(k+32)).join()!=="-14672,793408,8400,-3136") throw Error("linear");
for(let j=0;j<3;j++){
  let a=Array.from({length:3},(_,i)=>Number(i===j));
  for(let k=0;k<32;k++) a=[a[1],a[2],(a[0]-a[1]-a[2]+32)%16];
  if(a.some((v,i)=>v!==Number(i===j))) throw Error("matrix");
}
```
