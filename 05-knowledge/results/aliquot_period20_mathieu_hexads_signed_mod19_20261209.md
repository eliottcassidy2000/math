# The aliquot half-clock and the twelve signed Mathieu hexads

2026-12-09. Extends [Monster–Baby primitive clocks](monster_baby_zsigmondy_leech_13_seam_20261209.md), the [220/820 double-null aliquot calculation](aliquot_220_820_double_null_log_zeta_20261209.md), the [local Mathieu pairing](monster_11_mathieu_four_labels_20261208/README.md), and the [mod-19 signed hexagon](factorization_9_4_hexagon_19_20261208/README.md). The sign below is a *deck action on a marked pair*, not the permutation sign or the Legendre symbol of an even/odd six-step slope.

## 1. The two aliquot primes are on opposite sides of exactly the new binary period

The signed half-clock factorization is
\[
 2^{20}-1=(2^{10}-1)(2^{10}+1)
 =(3\cdot11\cdot31)(5^2\cdot41).
\]
The unique prime of order 10 for 2 is 11 (3 and 31 have smaller order), and the unique prime of exact order 20 is 41 (5 has order 4 and the factors from the other side have order dividing 10). Thus \(2^{10}\) is \(+1\) modulo 11 and \(-1\) modulo 41. This refines the complete support calculation: the new period is 20 and the new signed half-period is already visible at 10.

Let \(s(n)=\sigma(n)-n\). On kernels \(m=4q\) for odd prime q, consider the two old labels \(s(m)/2\) and \(\sigma(m)-1\). The formulae are \((3q+7)/2\) and \(7q+6\), respectively. An exact order-10 prime label for the first, or an exact order-20 prime label for the second, independently forces q=5. Indeed the targets are 11 and 41 by the preceding factorization. Thus the shared kernel 20 is singled out by this purely binary-order test on these *specified aliquot selectors*. The tested members are \(20\cdot 11=220\) and \(20\cdot41=820\). They still have different ordinary aliquot outcomes: \(220\to284\to220\), while \(820\to944\to916\). The common divisor shape does not detect this distinction; the two-prime half-clock distinguishes the labels but is not an aliquot dynamics theorem.

The old double-null log-Euler polynomial was
\[
 P(z)=z-5z^2+7z^3-3z^4=z(1-z)^2(1-3z).
\]
Its value and derivative at +1 vanish; its value at −1 is −16. Consequently when T is an involution, \(P(T)=8(T-I)=-16\Pi_-\), with \(\Pi_-=(I-T)/2\) in characteristic different from 2. This is the exact old aliquot row extracting the signed sheet. It is an operator identity about the finite test, not a deduction about zeros of zeta.

## 2. The twelve complemented hexads have a canonical six-by-two form

Use the 12-site Witt design \(S(5,6,12)\), whose blocks are hexads, preserved by \(M_{12}\) (see [Bailey–Bray](https://webspace.maths.qmul.ac.uk/j.n.bray/Papers/DecM12/DecM12o.pdf)). Fix the same pairing as in the archive:
\[
 t=(1\,10)(2\,5)(3\,7)(4\,8)(6\,9)(11\,12).
\]
A hexad H is carried by t to its complement iff it is a transversal of the six displayed duads. For this pairing, the twelve such hexads are exactly:
\[
 F\triangle D_i,\quad F^c\triangle D_i,\qquad i=1,\ldots,6,\qquad
 F=\{1,3,4,5,6,11\}.
\]
Here \(D_i\) is the ith duad and \(\triangle\) is symmetric difference (swap the chosen endpoint in that one duad). **Neither F nor its complement is a hexad.** They are the very nonhexad pair which the archived centralizer-to-pairing dictionary associated to t. Thus each duad can be recovered from one complementary pair of complemented hexads, and the two representatives record the two sheet signs.

Proof of the displayed finite fact is supplied below by a 132-block orbit computation with the standard archived generators; no choice of a arbitrary correspondence is used. The structure then follows intrinsically: in the 6-bit transversal cube centered at F, the twelve words are exactly the singleton words and their complements. The center pair is unique. A translation carrying this normalized shell to itself has even weight, since every shell word has odd weight. A shift of weight 2 sends a singleton outside the two sites to a word of weight 3 so cannot preserve the shell; a shift of weight 4 is its complement. This leaves only the identity and the global complement. Equivalently, two hexads meet in four points precisely when they are distinct and on the same sheet, so the intersection-four graph is two canonical copies of K6. Opposite-sheet pairs meet in two points except for exact complements, which are disjoint.

The full centralizer of t acts on the duads and on the two sheets. In the F frame a permutation commuting with t is a permutation of the six duads followed by a binary translation; the shell forces the translation to be the empty or entire set. Thus the action on the twelve words is the duad permutation times one uniform sign, not six arbitrary sign flips. For this t the centralizer quotient is the degree-six \(\mathrm{PGL}_2(5)\) action from the old note. A concrete sheet-preserving six-cycle r on the duads is induced by the site permutation with images \((5,12,4,6,11,1,8,9,10,2,3,7)\); the certificate verifies it fixes F and preserves the Witt blocks. Its two hexad sheets are two six-cycles, not one twelve-cycle. With six signs written as ±1, the same-sheet vectors are rows of \(J-2I\) and their Gram is \(4I+2J\). This distinguishes the stronger signed shell from the older unmarked incidence Gram \(4I+J\).

## 3. The six odd/even step footprints, and what the true sign lift adds

For shortcut affine branches \(E(x)=x/2\) and \(O(x)=(3x+1)/2\), the shared geometric hexagon from the archive does not imply equal returns:
\[
 E^6(x)=11x \pmod {19},\qquad O^6(x)=x\pmod {19}.
\]
On headings \(8^j\) the even return is \(r^4\) after choosing r as j↦j+1; the odd return is the identity. Here \(E^6\) and \(O^6\) have the **same** positive quadratic character and the same **even** permutation sign. What differs at 19 is the order-three heading phase, not a plus/minus bit. On Mathieu hexads the canonical sheet-preserving even lift has four 3-cycles; the odd lift fixes all twelve. The twisted even lift \(t r^4\) has two 6-cycles and the same underlying six-duad return as \(r^4\). Their cubes distinguish them: the former cubes to t, the latter to identity.

A common arithmetic clock can separate the two pieces. On the locked carrier
\[
 \{1\}\pmod {11}\ \times\ \{8^j:0\le j<6\}\pmod{19}\
 \times\ \{+1,-1\}\pmod {41}
\]
multiplication by \(2^k\) preserves the carrier iff k≡0 mod 30. Indeed the orders of 2 are 10,18,20 at 11,19,41, and the latter two restrictions require multiples of 3 and 10. Its total joint period is 180. The basic allowed tick \(2^{30}\) acts by \(r^4 t\), the pure sign \(t\) is \(2^{90}\), and the pure even heading rotation \(r^4\) is \(2^{120}\). These are the least nonnegative times for those actions, except for the identity at zero; for instance 90 is the simultaneous solution of k≡0 mod 18 and k≡10 mod 20. The other four actions follow by powers. In particular a single power of 2 cannot rotate the heading by an *odd* number of steps and at the same time preserve the locked 41 sign set: the exponent must be a multiple of 30 and the resulting heading exponent is even. We get precisely a subgroup of order six, acting on twelve sites, not a cyclic arithmetic tour of all twelve.

There is even a geometric sign pair at 41. In the [actual level-two supersingular calculation](session32_square_monster_20261023/monster/MONSTER_BABY_PRIME_PARTITION.md), the unique nonrational pair is cut out by \(s^2+8s-8=0\) (see also [Aricheta](https://arxiv.org/html/1809.07421) for the arithmetic interpretation). Center it by \(u=s+4\), giving \(u^2=24\) in characteristic 41. Since 24 is a nonsquare, Frobenius sends \(u\) to \(-u\). Multiplication of u by \(2^{10}\) on this pair is therefore precisely Frobenius, not just a match of orders. Multiplication by \(2^{90}\) does the same on this pair while leaving the mod-19 heading and mod-11 marker intact. One can replace the ±1 chart above by these two actual conjugate points. The equivariant comparison with the Mathieu shell requires choosing a heading cycle and which root names F; there is no claimed natural identification of the full modular curves or of the two affine parity routes on the integers.

## 4. Standalone finite certificate (JavaScript)

The displayed Witt family is generated by the same standard matrices-as-permutations used in the [earlier replay](monster_11_mathieu_four_labels_20261208/replay.js). We can certify the design directly by covering every 5-mask exactly once. The first orbit seed {1,2,3,4,5,7} has decimal bitmask 95, with site 1 at bit 0.

~~~js
const p = cs => {
  const a = Array.from({length:12}, (_,i)=>i);
  for (const c of cs) c.forEach((x,j)=>a[x-1]=c[(j+1)%c.length]-1);
  return a;
};
const check=x=>{if(!x)throw Error("certificate")};
const g=[p([[1,2,3,4,5,6,7,8,9,10,11]]),
         p([[1,10],[2,5],[3,7],[4,8],[6,9],[11,12]]),
         p([[3,4],[2,10],[5,9],[6,7]])];
const t=g[1], A=4095, f=1085;
const r=[5,12,4,6,11,1,8,9,10,2,3,7].map(i=>i-1);
const w=x=>x.toString(2).replace(/0/g,"").length;
const apply=(p,x)=>p.reduce((z,v,i)=>z|((x>>i&1)<<v),0);
const H=new Set([95]), queue=[95];
for(let i=0;i<queue.length;i++)for(const v of g){
  const y=apply(v,queue[i]);if(!H.has(y)){H.add(y);queue.push(y)}
}
let seen=new Set();
for(const x of H)for(let i=0;i<12;i++)if(x>>i&1){
  const y=x^(1<<i);check(!seen.has(y)&&w(y)===5);seen.add(y);
}
check(H.size===132&&seen.size===792&&!H.has(f)&&!H.has(A^f));
const D=t.flatMap((j,i)=>i<j?[(1<<i)|(1<<j)]:[]);
check(apply(t,f)===(A^f));
const K=[...H].filter(x=>apply(t,x)===(A^x));
const V=D.flatMap(d=>[f^d,A^f^d]);
check(K.length===12&&V.every(x=>K.includes(x)));
check(apply(r,f)===f&&K.every(x=>K.includes(apply(r,x)))&&[...H].every(x=>H.has(apply(r,x))));
let z=D[0],o=[];
do{o.push(z);z=apply(r,z)}while(z!==D[0]&&o.length<7);
check(o.length===6&&o.every(x=>D.includes(x))&&z===D[0]);
function pow(b,n,p){let r=1n;while(n--)r=r*b%p;return r}
check(pow(24n,20,41n)===40n);
for(const [k,a,b] of [[30,11,40],[90,1,40],[120,11,1]]){
  check(pow(2n,k,11n)===1n&&pow(2n,k,19n)===BigInt(a)&&pow(2n,k,41n)===BigInt(b));
}
~~~
