# Beating the 66-point simplex repair requires a nineteen-point exchange

2026-12-11 · Shannon. Combine the [66-point simplex witness](https://github.com/eliottcassidy2000/math/commit/551412ba6f1f1e450e242918b3b5ae7aeb17fdff) with the first-digit Reed–Muller observation. For the 496-point word in these coordinates, any globally valid repair either retains **all 66** points of that witness, or activates at least **19 distinct exterior points outside** it. This applies to completely unsymmetric coefficients. It does not decide the remaining [63,66] interval from Gauss's [radical bound](https://github.com/eliottcassidy2000/math/commit/dd9d4e29b4915a23ab328d1a2aefa5487cc2a99c).

## First even digit

Let k be Hamming weight in F₂¹⁰ and q=binom(k,2) mod 2. Euler's two-root idea gives the simple integer lift W(k)=(k−4)(k−5)/2. As a squarefree Boolean polynomial it has degree at most two and the correct parity q. If an integral w has Walsh sums divisible by 256, writing it as a squarefree polynomial with coefficients a_I shows that 2^max(0,|I|−2) divides a_I. Indeed the Walsh value indexed by U has, up to sign, the sum of 2^(10−|I|)a_I over I containing U, and downward subset inversion gives the condition. Thus p=(w−W)/2 mod 2 is a cubic Boolean polynomial. At exterior weights 4 and 5, W=0, so every point where p=1 is a new active exterior coefficient. At exterior weights 0,1,8,9, W≡2 mod 4, so every point where p=0 stays active.

The ranks of cubic evaluation on shell 4, shell 5, and their union are 120,120,165, respectively (integer-bit replay below; there are 176 cubic monomials). The joint kernel is exactly q times an affine form: it lies in the joint kernel, is injective because q=1 on weights 2 and 3, and has dimension 11. Hence if p=0 on 4 and 5, it vanishes on all exterior points and none of the 66 can be removed.

Write l=sum of the ten bits, modulo 2. For b=0 or 1 let H_b be the cubics of the form (l+b) times a quadratic, after any linear choice of nine remaining coordinates complementary to l. This is a 46-dimensional space. The kernel on shell b+4 is H_b + q·RM(1,10). Both summands vanish on the indicated shell. Their intersection has dimension one: if q times an affine form vanishes where l=b, vanishing on all weight-two points (b=0) or all weight-three points (b=1) forces that affine form to be a multiple of l+b. The sum therefore has dimension 56, equal to the kernel dimension by the rank check. In particular, a cubic vanishing on one of the two shells restricts on the other to a quadratic (q still vanishes there).

## Disjoint swaps give a lower bound on each nonzero shell

Fix a point x at which p=1. If x has weight four, pair each of its ones with a distinct zero chosen by a uniform injection; toggle each of these four disjoint swaps independently. This affine 4-cube stays on shell four. A fixed other point y of the shell differing by d swaps belongs to the cube with probability 1/binom(6,d) ≤1/6. If p is cubic, the restriction has weight at least 2; if it is quadratic, at least 4. Hence at least 6, or at least 18, other nonzeros are necessary in the full shell.

If x has weight five, use a uniform bijection from its five ones to its five zeros. The 5-cube is in shell five. The complement of x, if active, contributes one predictable nonzero; every other point has cube inclusion probability 1/binom(5,d) ≤1/5. A nonzero cubic has cube weight at least 4, hence at least 12 active points on the shell overall (at least 16 if the complement is inactive). A nonzero quadratic has cube weight at least 8, hence at least 32. These are just the elementary Reed–Muller minimum-weight bound, proved by induction on the number of cube coordinates.

If both shells change, the bounds add to 7+12=19. If only shell four changes, its restriction is quadratic and already needs 19 points. If only shell five changes it needs at least 32. All statements charge actual exterior frequencies, not changes of weight within the odd support.

## Exact rank replay


```js
const V=Array.from({length:1024},(_,i)=>i);
const w=new Uint8Array(1024);
for(let i=1;i<1024;i++)w[i]=w[i>>1]+(i&1);
const M=V.filter(x=>w[x]<=3);
const E=x=>M.reduce((s,y,j)=>(x&y)===y?s|(1n<<BigInt(j)):s,0n);
function rank(S){
 const p=Array(M.length).fill(0n); let n=0;
 for(const x of S){
  let z=E(x);
  for(let j=M.length-1;j>=0;j--)if((z>>BigInt(j))&1n){
   if(p[j])z^=p[j];else{p[j]=z;n++;break;}
  }
 }
 return n;
}
const a=rank(V.filter(x=>w[x]===4)),b=rank(V.filter(x=>w[x]===5));
const ab=rank(V.filter(x=>w[x]===4||w[x]===5));
if(a!==120||b!==120||ab!==165)throw Error("rank");
```
