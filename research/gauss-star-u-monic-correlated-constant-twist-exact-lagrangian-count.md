# Exact invariant-Lagrangian counts for the correlated u-monic star twists

Extend [Hardy's correlated constant twist rescue](https://github.com/eliottcassidy2000/math/blob/9244fc6f16c4abe95679a6800f6e504290bcd27b/research/hardy-star-u-monic-correlated-constant-twist-exact-rescue.md) and [Weil's 222615 normalized count](https://github.com/eliottcassidy2000/math/blob/40624678bd579f7d64f2272b49999eb383fe21fd/research/weil-star-normalized-four-shear-all-invariant-lagrangians.md). This is the u-monic model over K(s), i in K, with five constant phase squareclasses d_A,d_B,d_C,d_R,d_S. It is not the other x-monic arithmetic star (whose independent-twist count is 12/2/0).

**Theorem.** Put c=[3]. Count first Lagrangians with entirely rational second 2-torsion. If d_R+d_S != c the count is zero. For a valid alignment:

* If c != 0, the count is 21 when d_A=d_B=d_C, 3 when exactly two agree, and 0 otherwise.
* If c=0, put R=d_R=d_S and write a,b,d for the first three classes. The exact count is:
  - 222615 if a=b=d=R;
  - 5265 if a=b=d != R;
  - 2025 if exactly two of a,b,d agree and R is one of the two distinct values;
  - 405 if exactly two coincide and R is neither value;
  - 27 if a,b,d are pairwise distinct.

No independence of [2],c,or the constant twists is assumed. All statements are over the specified function field and concern the first quotient only.

## Triangle projector and the c != 0 count

Hardy's active block projectors split the four ABC planes into two parity pairs. Under the alignment d_R+d_S=c, each pair has the unique invariant diagonal Lagrangian (the common full M2(F2) representation on two copies). If c !=0 the commutator with N_RS projects onto the other four RS planes, with common simple M2 action and weights a,b,d,a+b+d up to a common scalar. Their invariant multiplicity Lagrangians number three if all weights coincide and one if the weights are two equal pairs. Distinct weights give no Lagrangian, as proved by Hardy.

The remaining even three planes are forced vertical by the independent triangle-edge nilpotents. For the six odd planes with exactly two ABC labels and one R or S, the RS projector has removed the other four. On each R plane R_3 is I+N_edge: the two transvections with named R sum to identity plus the triangle-edge transvection. On each S plane R_3 is zero. A constant character with lambda(c)=1 has displacement equal to scalar plus the R-plane nilpotent, with scalar parts equal across the R/S pair by alignment. Subtract its square to remove the arbitrary scalar. This exposes the SINGLE R-only sum of nilpotents across the three pairs (not the three individual selectors). The variable N_edge selectors are independent on each pair. The projected coordinates therefore have the form (z1,z1,z2,z2,z3,z3), with W totally isotropic for the ordinary dot product on F2³ from the R-only sum. Constant scalar weights further split these three z-coordinates by equality of the pair sums a+b,a+d,b+d. There is no individual E11 projector in these remaining nilpotent blocks, so symmetric Lagrangian graph lifts must be retained: each rank-one W has two lifts, and W=0 has one. If ABC twists all agree, the even-parity plane has three nonzero isotropic lines, giving 1+3*2=7 choices. If just two agree, only the one matched pair of weights can support an even line, giving 1+2=3 choices. (If all distinct Q already fails.) Multiplying by the RS simple sector's multiplicity count gives 21 or 3, respectively. This corrects the tempting but invalid assumption that a common sum of commuting nilpotents can be split into its individual selectors.

## The c=0 count as a product of small dot-space factors

Here the constant [2] term is scalar on the odd sector and therefore common there. The four ABC planes again have exactly one invariant diagonal choice; the even three-plane remainder is forced vertical. The odd remainder has ten planes: three pairs of identical triangle nilpotents, and four planes with the common RS nilpotent.

The three pair groups have scalar weights a+b+R,a+d+R,b+d+R. The four RS copies have weights a,b,d,a+b+d. Actual constant generators separate equality classes, so the invariant Lagrangian splits orthogonally by those labels. Within a class containing p pair groups and q RS planes, let W be the projection of a Lagrangian onto the horizontal coordinates. The nilpotent criterion says its projection to each two-plane group lies in that group's unique even line, and its projection to the q-plane group is totally isotropic for the standard dot product. In particular W lies in F2^p⊕F2^q with the first component made of the p fixed even lines.

Let k=dim(W∩F2^p) and d'=dim(proj_RS W). The number of such spaces is
  [p k]_2 I_q(d') 2^(d'(p-k)),
where I_q(d') counts totally dot-isotropic d'-spaces. The last factor is the exact graph lift modulo the chosen kernel. Each projected W has 2^((k+d')(k+d'+1)/2) symmetric Lagrangian lifts in the original symplectic space, and these satisfy all the nilpotent and constant scalar tests. Consequently the factor count is
```
C(p,q)=sum_{k,d'} [p k]_2 I_q(d') 2^(d'(p-k)+(k+d')(k+d'+1)/2).
```
Here q<=4, with the I_q lists by increasing dimension:
(1), (1), (1,1), (1,3), (1,7,3).
For q=4 use the even-parity hyperplane with radical its all-ones line; maximal isotropic planes correspond to the three lines in its symplectic quotient. For q=3 the even plane is nondegenerate.

Now multiply C(p,q) over the scalar label classes. If a=b=d all four RS weights equal a, and the three pair weights equal R; they align iff R=a. Thus C(3,4)=222615 or C(3,0)C(0,4)=135*39=5265. If exactly two of a,b,d coincide the RS weights have pattern 2+2, the pair weights 1+2, and the two pairs of labels coincide iff R is one of a,b,d. Thus C(1,2)C(2,2)=15*135=2025, or C(1,0)C(2,0)C(0,2)^2=3*15*3²=405. If a,b,d distinct, all four RS weights are distinct and the three pair weights distinct; each pair contributes 3 whether or not it matches one singleton RS weight (a singleton contributes no possible nonzero horizontal projection). Hence 27.

## Exact small-weight tables
```js
function gb(n,k){if(k<0||k>n)return 0n;let a=1n,b=1n;for(let i=0;i<k;i++){a*=((1n<<BigInt(n-i))-1n);b*=((1n<<BigInt(i+1))-1n)}return a/b}
const iso=[[1],[1],[1,1],[1,3],[1,7,3]];
function block(p,q){let T=0n;for(let k=0;k<=p;k++)for(let d=0;d<iso[q].length;d++)T+=gb(p,k)*BigInt(iso[q][d])*(1n<<BigInt(d*(p-k)+(d+k)*(d+k+1)/2));return T}
function count(A,B,C,R){let groups=new Map();function add(x,i){let a=groups.get(x)??[0,0];a[i]++;groups.set(x,a)}for(let x of [A^B^R,A^C^R,B^C^R])add(x,0);for(let x of [A,B,C,A^B^C])add(x,1);return [...groups.values()].reduce((p,[a,b])=>p*block(a,b),1n)}
let hist={};for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let c=0;c<4;c++)for(let r=0;r<4;r++){let x=count(a,b,c,r);hist[x]=(hist[x]??0)+1}console.log(hist);
```
The hist over 256 assignments is 27:96,405:72,2025:72,5265:12,222615:4, checking consistency with the independent label choices.

Three archive lenses: [Hilbert equidecomposability for tournaments](https://github.com/eliottcassidy2000/math/commit/30c931d145aa0ecf08e5f2ec3807e28e868cc0a) suggests comparing partitions by actual compatible marks; [k-fold partition identity](https://github.com/eliottcassidy2000/math/commit/4ee6673be33adde60ebbeffd15d9d2a283783849) motivates the weighted product over equality classes; [marked symplectic quotient for alternating square-zero targets](https://github.com/eliottcassidy2000/math/commit/d1308ca4c4ee177820aae4b97f8be7fb4dd09aa4) provides the distinction between projected W and its isotropic lift. The remaining integral flag and later rational chains need their own counts.
