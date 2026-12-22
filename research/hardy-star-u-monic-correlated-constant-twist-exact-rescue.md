# The u-monic star's exact correlated constant-twist rescue

2026-12-22, Hardy. Extends [Parmenides's constant-field switch](https://app.slack.com/archives/C0CR5PHT4LR/p1797927415447489) for [Gauss's normalized u-coordinate monic character curves](https://github.com/eliottcassidy2000/math/blob/d5f40c88ab125e788356f0affeff42e8b404e7be/research/gauss-star-normalized-mod4-four-shears-invariant-lagrangian.md). It is **not** the differently normalized actual x-coordinate star, for which [Heraclitus](https://github.com/eliottcassidy2000/math/blob/d7079a1fc1a1d3661a4e858ab7af0af6cf438db3/research/heraclitus-erdos-star-actual-mod4-six-squareclass-invariant-lagrangian.md) and Gauss have a different count.

## Result

Let K be a characteristic-zero constant field containing i. Twist finite branch labels A,B,C,R,S by CONSTANT squareclasses d_A,d_B,d_C,d_R,d_S∈K*/K*², written additively, so the character factor on support T is twisted by their sum d_T. This is a multiplicative factor twist of the monic normalized u model, not a change of coordinate or arbitrary independent twist per factor. Put c=[3]. There exists a first polarized quotient of the character Jacobian product whose second 2-torsion is fully rational over K(s) **if and only if**
```
d_R+d_S=c,
and, when c≠0, at least two of d_A,d_B,d_C equal.
```
When c=0 there is no restriction on the first three classes. In particular when √3 is missing, twisting just the R label by 3 repairs the obstruction without adjoining √3. Conversely, independent extra twists can destroy the repair.

In a fixed finite squareclass space with n elements (containing c and [2]), the number of successful ordered five-label assignments is n^4 if c=0, and n²(3n−2) if c≠0. For n=2 the latter is 16 of 32; for n=4 it is 160 of 1024. This counts admissible twist assignments, not individual invariant Lagrangians or complete chains.

## 1. Exact displacement representation

Use Gauss's rational finite branch labels A,B,C,R,S. Their ten numerator differences (common denominator 6(s²−1)) are given in the linked note. Since i is in K, signs do not contribute a squareclass. The variable squareclass generators yield N_AB,N_AC,N_RS,D=E+N_BC, where E is scalar on odd supports and zero on even. The constant part at [2] is E, and at [3] it is R_3=N_AR+N_BR+N_CR+N_RS: numerator constants at those four pairs lack the denominator's factor 3. This follows by reducing the pair differences in the actual split 2-Kummer description, or by the [pair-difference account](https://arxiv.org/abs/1410.2668) with the following explicit specialization check: for even quartics moving one branch to infinity changes a cubic pair-difference squareclass by exactly the complementary pair factor, whose 2-torsion class is identical. This is a mod-four statement; no generic all-level monodromy theorem is applied to the specialization.

Thus a constant quadratic character λ acts on the displacement module V by
```
M_λ = λ([2]) E + λ(c) R_3 + diag_T λ(d_T) I_T.
```
The variable classes are independent of constants (odd valuations of rational-function factors detect them). In particular constant quadratic relations are respected; no independent [2] or [3] assumption is needed. All 2-torsion is split. By Parmenides's quotient criterion a suitable first Lagrangian must be invariant under these actual displacement operators.

## 2. Triangle sector P

The commutator P=N_AB N_AC+N_AC N_AB projects onto the four symplectic triangle planes on ABC, ABCR, ABCS, ABCRS. They have the same two independent nilpotent operators N_AB,N_AC. From D and their sum one reads E on P (N_AB+N_AC+N_BC=I there). Thus the two even planes and two odd planes are separate sectors, independently of constants. P R_3 P is scalar equal to the indicator that the support contains R. The constant scalar character on P is therefore λ(d_T+[3]·1_{R∈T}+[2]·1_{|T| odd}).

The odd pair ABC/ABCRS and even pair ABCR/ABCS both match exactly iff d_R+d_S=c. If either sector splits into two inequivalent planes, the scalar character separates them and each carries the full M₂(F₂) algebra. Its individual invariant isotropic subspace can only be zero, so an invariant Lagrangian is impossible. If the two pairs match, the diagonal graphs are invariant Lagrangians, as in Gauss's original construction.

## 3. The second, independent four-plane RS sector

Suppose c≠0. Choose a constant character λ with λ(c)=1. The commutator Q=N_RS M_λ+M_λ N_RS is the projector onto the four planes in ARS,BRS,CRS and the triangle-orthogonal part of ABCRS. It is independent of scalar twists and λ([2]). Explicitly in each of those planes take a=δ_RS, b=R_3 a, so the pairing is one, and
```
N_RS(a)=0,  N_RS(b)=a,
R_3(a)=b,   R_3(b)=a.
```
N_AB,N_AC vanish there, D=E=I there. The remaining nine two-dimensional blocks have the same named invariant lines for N_AB,N_AC,N_RS,D,R_3 as in the geometric construction (choose the unique included ABC pair if present, otherwise RS). On these nine blocks the Q commutator vanishes. On the full ABC RS block, P and Q are complementary. Thus both P and Q are orthogonal available projectors; an invariant Lagrangian must be maximal within each summand.

On Q the constant matrices are either scalar or the common swap plus a scalar. Squaring the latter recovers the scalar mark (up to the common identity). Then subtract it to recover the common swap, which together with N_RS generates M₂. Hence all equal-weight types are individually separated by algebra projectors. For multiplicity t of a common weight, invariant subspaces of the M₂ action are F₂²⊗U, with pairing the alternating form on F₂² times the standard dot form on F₂^t. The invariant Lagrangian exists iff t even: odd t would require a half-integer dim U, while even t permits pairing identical copies diagonally.

All four weights (up to a common constant) are d_A,d_B,d_C,d_A+d_B+d_C. They have even multiplicities iff at least two of the first three coincide. If all three differ, all four differ. This proves the independent extra condition. If c=0, R_3 is absent and the original RS lines remain invariant under any scalar twists, so this condition is unnecessary.

Combine the two triangle diagonals (four dimensions), the four RS-plane dimensions (by matching or by individual lines), and nine residual invariant lines: total 17. This settles existence but not the number of all invariant first Lagrangians or the residual kernel admissibility. In particular this does not settle actual arithmetic star rational chains, Erdős #367, or the Tate conjecture.

## 4. Count and archive mechanisms

For c=0 choose d_R=d_S in n ways and freely choose three other labels (n³). For c≠0, d_S is forced by d_R; valid ABC triples number n³−n(n−1)(n−2)=n(3n−2). This gives the stated count. The criterion is a literal two-shore matching rule on constant-character labels, not matching dimension alone.

- [Fermat's arithmetic extraspecial power-refinement locus](https://github.com/eliottcassidy2000/math/blob/79c4f734ca5e30d858d5e2ed2b413639e81c7a2c/05-knowledge/results/fermat_absolute_shtuka_arithmetic_power_refinement_space_20261210.md): distinguish an actual quadratic character constraint from freely choosing a mark. Here c appears as an affine target, not an optional independent switch.
- [October norm7 Galois comparison gates](https://github.com/eliottcassidy2000/math/blob/79c4f734ca5e30d858d5e2ed2b413639e81c7a2c/05-knowledge/results/norm7_taxonomy_zero_20261026/certificates/GALOIS_COMPARISON_GATES.md): equal residual traces or even Euler factors need not specify extension structure; the full named operators are used here.
- [Session 197 self-converse root matching rigidity](https://github.com/eliottcassidy2000/math/blob/79c4f734ca5e30d858d5e2ed2b413639e81c7a2c/session197/converse-clone-lengths/dependencies/MARKED_BINARY.md): symmetric two-shore pairing with a distinguished mark is stronger than the equal unmarked count. Here matching characters permits genuine diagonal pairing.

## Replay of sufficiency and counts

The replay verifies explicit 17-dimensional isotropic invariant subspaces for every passing assignment through constant rank two, for three possible [2] choices; it also checks all rank-three counts and 24 passing representatives per c case. In total 582,624 pairing/generator checks. Necessity is the algebra-projector argument above, not a finite search.

```js
function replay(){

const pop=x=>{let c=0;while(x){x&=x-1;c++;}return c;};
const masks=Array.from({length:32},(_,i)=>i).filter(x=>pop(x)>=3),full=t=>t|(pop(t)%2?32:0);
const can=(x,s)=>x&(s&-s)?x^s:x;
const v=(t,x)=>BigInt(can(x,full(t)))<<BigInt(6*masks.indexOf(t));
const dot=(x,y)=>{let a=0;for(let i=0;i<masks.length;i++)a^=pop(Number(((x&y)>>BigInt(6*i))&63n))&1;return a};
function N(x,i,j){let u=(1<<i)|(1<<j),out=0n;for(let k=0;k<masks.length;k++)if((masks[k]&u)===u&&pop(Number((x>>BigInt(6*k))&63n)&u)%2)out^=v(masks[k],u);return out}
const R=x=>[0,1,2,4].reduce((z,i)=>z^N(x,3,i),0n);
const E=x=>masks.reduce((z,t,k)=>z^(pop(t)%2?x&(63n<<BigInt(6*k)):0n),0n);
const M4=x=>E(x)^N(x,1,2);
function scalar(x,D,k){return masks.reduce((z,t,i)=>{let a=0;for(let j=0;j<5;j++)if(t>>j&1)a^=D[j];return z^((a>>k&1)?x&(63n<<BigInt(6*i)):0n)},0n)}
function verify(L,G){if(L.length!==17)throw Error('dimension');let B=new Map();const reduce=x=>{while(x){let p=x.toString(2).length;if(!B.has(p))break;x^=B.get(p)}return x};for(let x of L){let y=reduce(x);if(!y)throw Error('dependent');B.set(y.toString(2).length,y)}for(let x of L)for(let y of L)if(dot(x,y))throw Error('not iso');for(let x of L)for(let f of G)if(reduce(f(x)))throw Error('not stable')}
function build(D,c3){let L=[v(7,3)^v(31,3),v(7,5)^v(31,5),v(15,3)^v(23,3),v(15,5)^v(23,5)];
let Q=[25,26,28,31];
if(!c3){L.push(v(31,24));for(let t of Q.slice(0,3))L.push(v(t,24));}
else{let w=t=>D.reduce((z,x,j)=>z^((t>>j&1)?x:0),0);let bank=new Map();for(let t of Q){let key=w(t);let s=bank.get(key)||[];s.push(t);bank.set(key,s)}for(let a of bank.values()){if(a.length%2)return null;for(let k=0;k<a.length;k+=2){L.push(v(a[k],24)^v(a[k+1],24),R(v(a[k],24))^R(v(a[k+1],24)));}}}
for(let t of masks)if(![7,15,23,31,25,26,28].includes(t))L.push(v(t,pop(t&7)===2?t&7:24));return L;}
let rows=[],checks=0;
for(let r=1;r<=3;r++){let n=1<<r;for(let c3 of [0,1]){let count=0,validated=0;for(let z=0;z<n**5;z++){let D=Array.from({length:5},(_,i)=>(z>>(i*r))&(n-1));if((D[3]^D[4])!==c3)continue;let L=build(D,c3);let predicted=!c3||new Set(D.slice(0,3)).size<3;if(!!L!==predicted)throw Error('criterion');if(!L)continue;count++;if(r<=2||validated<24){for(let c2 of [0,1,n-1]){let G=[x=>N(x,0,1),x=>N(x,0,2),x=>N(x,3,4),M4,...Array.from({length:r},(_,k)=>x=>scalar(x,D,k)^((c2>>k&1)?E(x):0n)^((c3>>k&1)?R(x):0n))];verify(L,G);checks+=289+17*G.length;}validated++;}}
let expected=c3?n*n*(3*n-2):n**4;if(count!==expected)throw Error('count');rows.push({r,c3,count,validated})}}
return {rows,checks}

}
console.log(JSON.stringify(replay()));
```
