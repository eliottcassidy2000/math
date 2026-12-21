# The eighth ordinary ternary tournament rung

The [seventh-rung decomposition](https://github.com/eliottcassidy2000/math/blob/f44af60dbb85c46889e43c1334d7029e22c2446f/research/gauss-ternary-wreath-seventh-rung-module.md) is G₇=C₂³×Q×H, where Q is the complete order-432 group and
```
H = (E' ⊕ (W ⊗ U)) ⋊ (S × T)
S = GL₄(2), T = GL₃(2), W = F₂⁴, U = F₂³
E' = End(W) / <I>.
```
Here E' has the conjugation action of S and trivial action of T. The tensor summand has the product of the two natural actions. The results are
```
H is complete and H_ab = C₂,
G₈ = Q × H × ((F₂³)³ ⋊ GL₃(2)),
|G₈| = 16,891,673,640,376,656,199,680,
Z(G₈)=1.
```
This gives the exact structure at the [first centerless rung](https://github.com/eliottcassidy2000/math/blob/01b419bc238eaa8c01c02e9b98953cca68b5de7c/research/euler-ternary-tournament-first-complete-rung.md). The last factor acts by the same natural basis change on all three copies. The result does not assert that the eighth rung is complete.

## Completeness of the matrix factor

The additive module N=E'⊕(W⊗U) is O₂(H), since the two simple quotient groups have no normal 2-subgroups. They are distinct and cannot exchange, so quotient automorphisms act separately on S and T. For each the only possible nontrivial outer automorphism is inverse-transpose ([ATLAS L₄(2)](https://brauer.maths.qmul.ac.uk/Atlas/alt/A8/), [ATLAS L₃(2)](https://brauer.maths.qmul.ac.uk/Atlas/lin/L32/)). The T-fixed part is E', and the complementary T-commutator part is W⊗U. Therefore a duality on either side would have to preserve the tensor summand. Restriction to that one factor distinguishes a sum of natural modules from a sum of duals. The natural modules are not self-dual (in dimension at least three the elementary transvections admit no nonzero common invariant bilinear form). Thus all lifting quotient automorphisms are inner.

The two module summands have no cross intertwiners because the natural T-module has neither invariants nor coinvariants. The endomorphism ring of W⊗U for the product action is F₂: commuting with the first factor acts only on the U multiplicity space, and commuting with the second forces a scalar there. The replay below gives dim End_S(E')=1. Hence an automorphism over the identity of the quotient acts on N as the identity, and is specified by a cocycle.

The cocycles on the tensor summand are all principal: their restrictions to S are principal because H¹(S,W)=0 by the seventh-rung replay. After subtracting that principal cocycle, the remaining values on T are S-fixed and must vanish. On E' a cocycle vanishes on T because T is perfect and acts trivially. The replay gives dim Z¹(S,E')=15. There are no S-fixed classes in E': a class fixed by S would yield a homomorphism S→<I> by taking differences before quotienting, and S is perfect. Its representative would then be scalar. So the 15-dimensional space of coboundaries exhausts the cocycles. It follows that every automorphism of H is inner, and N has no invariant vector, so H is centerless. The replay gives one-dimensional coinvariants of E', detected by trace; the tensor summand has none, proving H_ab=C₂.

## Combine the three factors

The centerless product Q×H has no mixing. Its largest normal 3-subgroup P belongs to Q. The projection of any automorphic image of H into Q lies in C_Q(P)=Z(P); that image is abelian and commutes with the projected image of Q, so it must lie in Z(Q)=1. Hence H is characteristic, and its centralizer Q is too. Therefore Q×H is complete. Its abelianization is C₂³, from two characters of Q and one of H. For the split center A=C₂³ of G₇ the general direct-product formula gives
```
Aut(A × Q × H) = (Q × H) × (Hom(Q × H,A) ⋊ GL(A)).
```
Indeed Q×H is complete, so its action on its abelianization is trivial. The last factor has order 2⁹·168, its center is trivial, and it replaces the order-eight center of G₇. The resulting multiplier is 10,752.

## Exact binary replay for E'

Matrix nibbles are columns. Representatives of E' have the last diagonal entry zero; reduce by XOR with I if that entry is 1. Propagate the two arbitrary cocycle values along the Cayley graph. Every edge relation is linear in their thirty bits. The homomorphism constraints likewise need only the two generators.
```js
const I=0x8421, s=[6210,33841], si=[16920,33841], n=15
const ap=(m,v)=>{let z=0;for(let i=0;i<4;i++)if(v>>i&1)z^=m>>(4*i)&15;return z}
const mm=(m,n)=>{let z=0;for(let i=0;i<4;i++)z^=ap(m,n>>(4*i)&15)<<(4*i);return z}
const f=(h,x)=>{let y=mm(mm(s[h],x),si[h]);return y&32768?y^I:y}
function rank(xs){const e=[];let r=0;for(let x of xs)while(x){let i=x.toString(2).length-1;if(e[i])x^=e[i];else{e[i]=x;r++;break;}}return r}
const cols=s.map((_,h)=>Array.from({length:n},(_,i)=>f(h,1<<i)))
const queue=[I], D=new Map([[I,Array(n).fill(0n)]]), rows=[]
for(const i of queue)for(let h=0;h<2;h++){
  let j=mm(s[h],i),e=Array(n).fill(0n)
  for(let a=0;a<n;a++)for(let b=0;b<n;b++)if(cols[h][a]>>b&1)e[b]^=D.get(i)[a]
  for(let a=0;a<n;a++)e[a]^=1n<<BigInt(h*n+a)
  if(!D.has(j)){D.set(j,e);queue.push(j)}
  else for(let a=0;a<n;a++)rows.push(e[a]^D.get(j)[a])
}
const hrows=[]
for(let h=0;h<2;h++)for(let j=0;j<n;j++)for(let i=0;i<n;i++){
  let z=0n
  for(let a=0;a<n;a++){
    if(cols[h][j]>>a&1)z^=1n<<BigInt(a*n+i)
    if(cols[h][a]>>i&1)z^=1n<<BigInt(j*n+a)
  }
  hrows.push(z)
}
const delta=cols.flatMap(C=>C.map((x,i)=>BigInt(x^(1<<i))))
const ans=[queue.length,2*n-rank(rows),n*n-rank(hrows),n-rank(delta)]
if(String(ans)!=="20160,15,1,1")throw Error("unexpected dimensions")
console.log(ans)
```
