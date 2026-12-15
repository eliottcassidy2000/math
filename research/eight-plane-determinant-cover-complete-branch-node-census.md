# Complete branch-node census of the eight-plane determinant cover

The two degree-twelve fixed-plane norm curves D_X,D_Y in the [exact determinant double plane](https://github.com/eliottcassidy2000/math/blob/6daddff61346f8e00473445a61d7b1c134bf7ce2/research/eight-plane-determinant-cover-arithmetic-twist-trivial.md) have respectively **45 and 45 ordinary nodes**, and intersect transversely at **144** distinct smooth points. There are no other branch singularities. Hence the double plane has exactly **234** geometric A₁ points. Its minimal resolution has
```
p_g=55, q=0, χ(O)=56, K²=162, e=510, b₂=508, signature=(111,397).
```
The named coordinate prism and exceptional curves give an explicit rational intersection sublattice of rank 238. This is a result about the determinant cover of the parameter plane, not the required Hodge correspondence.

## Exact projective certificate at 127

Upstairs in the common source P² take eight sextics: the four sign-conjugates of F(X,0), followed by the four of F(0,Y). All denominators of the exact sextic input are units at 127. The following finite rank checks succeed for all subsets in the labeled bank:
- for all 56 triples, homogeneous degree 16 monomial multiples of its three equations span all 153 monomials in three variables;
- for all 28 pairs, degree 19 monomial multiples of its two equations and the three 2×2 gradient minors span all 210 monomials.

Thus no triple has a projective point, and every pair meets transversely in P², over an algebraic closure. The tests are full-rank ideal-component statements, not counts only over F₁₂₇, and they lift to characteristic zero. The individual fixed-plane sextics are smooth (for instance their good reduction to the Fermat form at 5). Their three coordinate vertices are omitted (pure coefficients are nonzero). For a same-family sign change g, the common points on its fixed coordinate line are exactly six, counted without multiplicity by transverse intersection or the [binary axis tests](https://app.slack.com/archives/C0CR5PHT4LR/p1797362201531009). No intersection of that pair lies on another coordinate line: the other line's stabilizer would introduce a third sextic, forbidden by the projective certificate. The same argument rules out cross-family intersections on any coordinate line.

## Pass through the single square map

On the open torus the squaring map is étale with relative sign group C₂². Each image is normalized by its own source sextic. For each nonidentity g, F and gF meet at 36 points by Bézout; after removing the six fixed-axis points, the remaining 30 form 15 two-point pairs. Their images are ordinary nodes because the two source branches have distinct tangents and the map is étale. No image can have three branches by the triple certificate, so the three nonidentity group elements contribute disjoint lists, giving 45 nodes per image. There is no ramification-induced singularity on the coordinate lines: at the six axis points the two source sign-conjugate gradients are transverse. In local coordinates (u,s) with u the missing coordinate, this means both partial derivatives are nonzero, so the image of the source curve under (u,s)↦(u²,s) is immersed and smooth, tangent to the target axis to order two. A second orbit lift of a point on that axis would again create a triple. There are no vertex points on the branch.

For the cross-family count, take F(X,0) against each one of the four Y conjugates. All four lists of 36 projective points are disjoint (triples forbidden), lie in the torus, and give distinct images: a second X source point in a fiber would create a second X conjugate in a cross-family intersection. Their images are transverse by étaleness, so there are 144. This accounts for all points where two reduced components of the branch divisor meet and all self-intersections.

## Resolution invariants

A double cover branched at a smooth branch point is smooth; at each ordinary transverse double of the branch, the equation is w²=uv up to local units and gives one A₁. Its resolution is crepant with one exceptional (−2)-curve and has rational singularity cohomology. The double plane has pushforward O⊕O(−12), and its canonical class is the pullback of O(9). This gives q=0, h⁰(K)=h⁰(P²,O(9))=55, and K²=2·9²=162; Noether's formula gives e=12·56−162=510. Thus b₂=508 and b₂⁺=1+2p_g=111. The 234 exceptional curves are disjoint from the [six coordinate sections](https://github.com/eliottcassidy2000/math/blob/d08c9ad2747df4c3678ba4fcee07cafaa8ef0ffc/research/eight-plane-determinant-cover-prism-coordinate-lattice.md), which all lie in the smooth locus of the original double plane. The established rank-four prism lattice therefore adds orthogonally to their 234 independent root classes. This yields 238 explicit algebraic directions, without claiming their direct sum saturated or claiming the full Picard rank.

## Replay

Set SRC to the [pinned source](https://github.com/hodge-computer/sextics/blob/83fbf5c9a0afe9136ce4f1ed324d085a2c899bd0/data/eight-plane-configuration/instance.rec), PRIME=127, and REPORT to an output function. The result has no bad pairs or triples.

```js

const p=PRIME,m=x=>(x%p+p)%p;const iv=Array(p).fill(0);for(let i=1;i<p;i++)for(let j=1;j<p;j++)if(m(i*j)===1)iv[i]=j;
const vars=["X0","X1","X2","Y0","Y1","Y2"];const t=[1,1,9];
function parse(src){const out=new Map;for(let w of src.split("F:")[1].split("\nA:")[0].replace(/\s/g,"").match(/[+-]?[^+-]+/g)){const [u,v]=w.split("/"),c=u.match(/^[+-]?\d+/);const e=vars.map(s=>{let i=u.indexOf(s);return i<0?0: +(u.slice(i+2).match(/^\*\*(\d+)/)?.[1]??1)});put(out,e,m(Number((c?BigInt(c[0]):(u.startsWith("-")?-1n:1n))%BigInt(PRIME))*(v?iv[Number(BigInt(v)%BigInt(PRIME))]:1)));}return out}
function key(e){return e.join(",")} function ex(k){return k.split(",").map(Number)} function put(M,e,c){const k=key(e),z=m((M.get(k)||0)+c);if(z)M.set(k,z);else M.delete(k)}
function term(i){let e=Array(6).fill(0);e[i]=2;return e}
function add(...L){let M=new Map;for(const [A,q] of L)for(const [k,c] of A)put(M,ex(k),q*c);return M}
function mul(A,B){let M=new Map;for(const [k,c] of A)for(const [l,d] of B){const a=ex(k),b=ex(l);put(M,a.map((u,i)=>u+b[i]),c*d)}return M}
function der(A,i){let M=new Map;for(const [k,c] of A){let e=ex(k),a=e[i];if(a){e[i]--;put(M,e,a*c)}}return M}
function quad(a){let Q=new Map;put(Q,term(a),1);put(Q,term(a+3),1);return Q}
function residual(F){let R=new Map,W=new Map(F),rem=new Map;
while(W.size){let [k,c]=W.entries().next().value,e=ex(k);W.delete(k);const i=e.slice(0,3).findIndex(j=>j>=2);if(i<0){put(rem,e,c);continue;}
e[i]-=2;put(R,e,c*t[i]);e[i+3]+=2;put(W,e,-c);}
if(rem.size)throw [...rem];return R}
function mons(n,d){if(n===1)return [[d]];let out=[];for(let i=0;i<=d;i++)for(const z of mons(n-1,d-i))out.push([i,...z]);return out}
function rnk(G,D,N=6){let E=mons(N,D),I=new Map(E.map((a,i)=>[key(a),i]));let bases=new Array(E.length),r=0;
for(const A of G){if(!A.size)continue;const terms=[...A].map(([k,c])=>[ex(k),c]);const d=terms[0][0].reduce((x,y)=>x+y);if(d>D)continue;for(const s of mons(N,D-d)){const w=new Uint8Array(E.length);for(const [b,c] of terms)w[I.get(key(b.map((z,j)=>z+s[j])))]=c;
for(let j=0;j<E.length;j++)if(w[j]){if(bases[j]){const u=w[j],v=bases[j];for(let k=j;k<E.length;k++)w[k]=m(w[k]-u*v[k]);}else{const u=iv[w[j]];for(let k=j;k<E.length;k++)w[k]=m(w[k]*u);bases[j]=w;r++;break;}}
if(r===E.length)return[r,E.length]}}
return[r,E.length]}

const F=parse(SRC),sides=[];
for(let j=0;j<2;j++){let Q=new Map;for(const [k,c] of F){const e=ex(k);if(e.slice(3-3*j,6-3*j).every(n=>n===0))put(Q,e.slice(3*j,3*j+3),c)}sides.push(Q);}
const G=[];for(const F of sides)for(let i of [1,-1])for(let j of [1,-1]){let A=new Map;for(const [k,c] of F){const e=ex(k);put(A,e,c*i**e[1]*j**e[2]);}G.push(A);}
const labels=[],bad=[];let triples=0,pairs=0;
for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)for(let k=j+1;k<8;k++){const z=rnk([G[i],G[j],G[k]],16,3);triples++;if(z[0]!==z[1])bad.push([i,j,k,z]);}
for(let i=0;i<8;i++)for(let j=i+1;j<8;j++){let E=[G[i],G[j]],M=[];for(let a=0;a<3;a++)for(let b=a+1;b<3;b++)M.push(add([mul(der(E[0],a),der(E[1],b)),1],[mul(der(E[0],b),der(E[1],a)),-1]));
let z=rnk([...E,...M],19,3);pairs++;if(z[0]!==z[1])bad.push([i,j,z]);}
const out={PRIME,pairs,triples,bad};REPORT(out);return out;

```

The arithmetic rank certificate intentionally uses the full eight polynomial labels. As in the [marked fixed-point alias comparison](https://github.com/eliottcassidy2000/math/blob/4ebc3fda818ebfdfdf8fbcc23b2f7eb3773a9878/research/artin_integral_all_prime_permutation_gluing_sharp_144_20261214.md), matching all pair totals alone would miss a triple orbit coincidence. The [dyadic circuit-census perspective](https://github.com/eliottcassidy2000/math/blob/32827e6489efb9535cc50f9097938c49ee80d4b6/research/gilbreath-moving-erasure-seam-first-four-column-correction.md) suggests preserving the smallest collision support, and the [separate fixed/contact discriminant](https://github.com/eliottcassidy2000/math/blob/b4eb01da35b4086f67e0135c353db3ba59fba281/research/hodge-eight-plane-paired-a2-discriminant-marked-root.md) cautions against identifying this determinant-cover singularity list with singularities in the residual fibers.
