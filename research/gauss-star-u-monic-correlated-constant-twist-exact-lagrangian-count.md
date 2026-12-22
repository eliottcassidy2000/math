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

Independent explicit line/plane replay for 132 lifted Lagrangians across representative nonzero-[3] twist assignments and [2] choices (run as JS function body):
```js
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
let c=0;for(let D of [[0,0,0,1,0],[0,0,1,1,0],[0,1,0,1,0],[1,0,0,1,0],[0,2,2,1,0]])for(let c2 of [0,1,2,3]){let G=[x=>N(x,0,1),x=>N(x,0,2),x=>N(x,3,4),M4,...[0,1].map(k=>x=>scalar(x,D,k)^((c2>>k&1)?E(x):0n)^(k===0?R(x):0n))];let weight=t=>D.reduce((z,x,j)=>z^((t>>j&1)?x:0),0);
let Q=[25,26,28,31],groups=[7,15,23,31],odd=[11,19,13,21,14,22],even=[27,29,30];let count=0;
for(let pairings of [[[0,1],[2,3]],[[0,2],[1,3]],[[0,3],[1,2]]]){if(pairings.some(([a,b])=>weight(Q[a])!==weight(Q[b])))continue;
let fixed=[v(7,3)^v(31,3),v(7,5)^v(31,5),v(15,3)^v(23,3),v(15,5)^v(23,5),...even.map(t=>v(t,t&7))];
for(let [a,b] of pairings){let x=v(Q[a],24),y=v(Q[b],24);fixed.push(x^y,R(x)^R(y))}
for(let q of [0,3,5,6]){if(q){let i=[0,1,2].filter(j=>q>>j&1);if(weight(odd[2*i[0]])!==weight(odd[2*i[1]]))continue}
let coords=odd.reduce((x,t,i)=>x|((q>>(i>>1)&1)<<i),0);
if(!coords){verify([...fixed,...odd.map(t=>v(t,t&7))],G);count++;continue;}
let pivot=31-Math.clz32(coords&-coords),E0=odd.map(t=>v(t,t&7)),W=0n;for(let i=0;i<6;i++)if(coords>>i&1){let t=odd[i],pair=t&7,one=pair&-pair,opp=t^pair;W^=v(t,one|opp)}
let vert=[];for(let i=0;i<6;i++)if(i!==pivot)vert.push(E0[i]^((coords>>i&1)?E0[pivot]:0n));for(let a of [0,1]){verify([...fixed,...vert,W^(a?E0[pivot]:0n)],G);count++}
}}
let expect=new Set(D.slice(0,3)).size===1?21:3;if(count!==expect)throw Error([D,c2,count,expect]);c+=count;}return c;
```
