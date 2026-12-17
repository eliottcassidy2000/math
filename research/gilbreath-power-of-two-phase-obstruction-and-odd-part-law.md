# Which periodic mark lengths can be universal at every finite depth?

Fix a phase length p. Marks are repeated with period p, and a universal lift must perturb every increasing odd integer tape so that all its originally nonzero signs survive and no cell is zero through target depth R. The marks may depend on R, but the tape may not determine the marks. Compare the [three-phase lift](https://github.com/eliottcassidy2000/math/blob/c1d81c89475921ea6b900be9a93ad4a1066e1aa4/research/gauss-gilbreath-three-phase-universal-lift.md) and the [exact realization of frozen stencils](https://github.com/eliottcassidy2000/math/blob/5604b62ea8bfa2bb17997e9293db0ebf4cb46dee/research/gilbreath-three-phase-exact-mark-diameter-and-realizable-stencils.md).

**Dichotomy.**
- If p is a power of two, the exact maximum universal depth is **p**. At depth p+1 there is one signed stencil and one strictly signed lower base tape that defeats *every* p-periodic mark. This includes adding finitely many lexicographic coordinates rather than only one scalar.
- If p has an odd divisor greater than one, there are scalar integer marks of exact period p for **each** finite depth R. The assertion does not say that one scalar mark word works at all depths.

## The odd part survives, and powers of two survive to depth p

Let E be shift. Reducing any frozen depth-r row mod two erases the signs. Its grouped stencil is (E+1)^r in F₂[E]/(E^p−1), up to shift. If p=2^k m with odd m>1, then E^p−1=(E^m−1)^(2^k) has a factor other than E+1. Hence the grouped stencil cannot vanish mod two, and so cannot vanish integrally. This extends the K4 XOR picture: the first mod-two comparison forgets signs, but the cyclic register retains the odd-order component on which E+1 does not vanish.

For r<p, even when p is a power of two, the physical stencil uses r+1 distinct phases and has endpoint coefficients ±1. At r=p≥2 only its endpoints share a phase. For its grouped row to vanish over Z the physical stencil would have to be ±(E^p−1). But the *first* difference row has fixed signs on an increasing base, so the physical stencil has an E−1 factor with quotient of coefficient sum zero: the next signed row includes a difference before its sign multiplier. In transpose notation the polynomial quotient is exactly the coefficient vector immediately before the last pullback by Aᵀ, and that vector (including the initial two-term row when p=2) has coefficient sum zero. The quotient of ±(E^p−1) has sum ±p, a contradiction. For p=1 depth one needs no perturbation.

Whenever none of the grouped rows is zero, choose distinct scalar marks (1,B,…,B^(p−1)) with B>1+2^R. The leading nonzero coefficient dominates all lower coefficients, since the stencil's total absolute coefficient sum is ≤2^R. Multiply the base by a sufficiently large D≡1 mod 2Q and add 2Q times the marks; the exact sign and divisibility proof for frozen stencils gives the required wheel-preserving lift.

## A mark-blind dyadic stencil

On top of the first difference row, a freely signed block of 2^j adjacent differences can realize E^(2^j)−1, up to any chosen final diagonal of signs. For j=0 this is the defining adjacent difference. Suppose the stride is s=2^j. Between two such blocks place a sign diagonal S with S_(i+s)=−S_i. Then
```
(E^s−1) S (E^s−1) = −S (E^s+1)(E^s−1) = −S(E^(2s)−1).
```
The last freely chosen sign absorbs −S. At the top comparison its sign can simply be ignored. Therefore p freely signed layers on top of the first increasing difference row realize (E^p−1)(E−1) at depth p+1. It annihilates every p-periodic mark, even a vector of such marks. Reverse-integration from a top tie realizes the required lower signs on one increasing odd tape. The lower signs are strict, hence any fixed bounded mark perturbation preserves them after sufficiently large dilation. The top subtraction remains zero. Equivalently, any claimed lift that preserves those lower nonzero signs must evaluate the very same stencil and therefore cannot remove the zero.

For p=4 a physical witness is (1,13,21,23,27,39), with frozen coefficient row (1,−1,0,0,−1,1). Its top comparison at depth five defeats every period-four word. Through depths 2,3,4 the exact minimum mark diameters at period four (repetitions allowed) are 1,2,4. Representatives are (0,0,1,1), (0,1,0,2), (0,2,1,4). The small lower bounds are obtained by the replay below.

```js
const diff=w=>[-w[0],...w.slice(1).map((v,i)=>w[i]-v),w.at(-1)];
function survives(A,R) {
  let state=[[-1,1]];
  for(let d=2;d<=R;d++) {
    for(const w of state) for(let h=0;h<4;h++) {
      if(!diff(w).reduce((n,x,i)=>n+x*A[(i+h)%4],0)) return false;
    }
    const next=[];
    for(const w of state) for(let m=0;m<2**w.length;m++)
      next.push(diff(w.map((x,i)=>m>>i&1?-x:x)));
    state=next;
  }
  return true;
}
for(let r=2;r<=4;r++) {
  let ans;
  for(let M=0;M<=4&&!ans;M++) for(let a=0;a<=M;a++)
    for(let b=0;b<=M;b++) for(let c=0;c<=M;c++)
      if(Math.max(a,b,c)===M&&survives([0,a,b,c],r)) ans=[M,[0,a,b,c]];
  console.log(r,ans);
}
```

Three transfers: [the four-vertex comparison graph](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) keeps the actual XOR read, [odd-shift dyadic clock defects](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc) motivate separating rational cancellation from the integral last layer, and [the signed table Collatz wedge](https://github.com/eliottcassidy2000/math/commit/a579ec3cc517e62d9434e9a25160ad2f9de0dbdf) motivates keeping a marked first failure rather than inferring it from a later common state. This is an arithmetic-tape obstruction, not a statement that actual consecutive primes exhibit the obstructing stencil.
