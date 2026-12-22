# All four-stage polarized dyadic quotient chains of the genus-17 star

2026-12-22. **Exact geometric count**, not Galois descent. Extends [Hadamard's integral character kernel](https://github.com/eliottcassidy2000/math/blob/362bbf2cdd9b642aa5c42593e00070b13f815882/research/hadamard-erdos-star-genus17-full-integral-elliptic-gluing-kernel.md) and Parmenides's first-[2] factorization count. The first division through [2] is canonical but it captures only a small proportion of all marked multiplier-2 chains.

General theorem: suppose a complex principally polarized abelian g-fold has a fixed polarized isogeny of multiplier 16, whose kernel K has elementary divisor type (2)^r,(4)^(2g-2r),(8)^r, 0<=r<=g. Write h0=g-r, L(j)=prod_(i=1)^j(2^i+1), and [n k]_2 for a Gaussian binomial. The number of all four successive multiplier-2 factorizations, marked by their actual kernels in the original source and with fixed composite, is exactly

    sum_(a=0)^r F_a sum_(c=0)^(h0+a) [h0+a c]_2
           2^((h0+a-c)(h0+a-c+1)/2) L(c),
    F_a=[r a]_2 2^((r-a)h0+(r-a)(r-a+1)/2) L(h0).

Here a is the intersection dimension with the actual top-order torsion image 4K in A[2], not just an arbitrary integer parameter. c is a second marked intersection in a different quotient. Each factor is a geometric quotient, not an abstract choice of cyclic Smith labels.

## Proof

For a complex polarized torus V/Lambda, a multiplier-q quotient is obtained from a subgroup H of A[q], isotropic of cardinality q^g under e_q. Indeed pull back to V and extend Lambda by the fractions representing H: q times the original alternating form is integral on the enlarged lattice by isotropy, and its determinant is one by the lattice index. The resulting principal polarization is ample since the positive Hermitian form has merely been scaled. This also proves uniqueness of the marked quotient and permits the following iteration. All arguments can be read geometrically in characteristic zero after base extension.

For any maximal isotropic K in A[2^m], one has in the symplectic A[2]

    K[2]^perp = 2^(m-1)K.

To see this, in A[2^m] the annihilator of K intersect A[2] is K+2A[2^m], by perfect pairing and self-duality K=K^perp. For x in A[2^m] and y in A[2], compatibility of Weil pairings gives e_2(2^(m-1)x,y)=e_(2^m)(x,y). Applying 2^(m-1) to that annihilator proves the displayed formula.

**First stage:** all of A[2] is contained in K. Every Lagrangian H in A[2] is allowed. The space R=4K has dimension r. It is isotropic: write elements of K of order dividing eight as 2u in A[16]; e_2(4(2u),4(2v)) equals e_16(2u,2v) raised to the appropriate power only when needed, or directly use symplectic coordinates: e_16(2u,2v)=exp(2pi i <u,v>/4)=1 implies <u,v> even. Let a=dim(H intersect R). By self-duality of H, dim(H intersect R^perp)=g-r+a. In fact (2K)[2] has dimension 2g-r and equals R^perp: e_2(2v,4w)=1 for 2v of order2 in 2K (v of order at most4), 4w of order2 in 4K (w of order at most8) by e_16(v,w)=1 and coordinate scaling; their dimensions add to 2g. Consequently the residual K1=K/H has type

    (8)^(r-a) (4)^(g-r+a) (2)^(g-r+a).

This follows from log2|K1|=3g, log2|2K1|=g+r-a, and log2|4K1|=r-a. The residual multiplier is eight.

To count H with given a, choose its actual a-space in R in [r a]_2 ways and quotient by that space. In a symplectic 2G-space a Lagrangian disjoint from a fixed isotropic d-space R0 meets R0^perp in dimension G-d. Project it to a Lagrangian of R0^perp/R0, choose any graph into R0 (2^(d(G-d)) possibilities), and then choose a transverse Lagrangian in the remaining 2d-space (2^(d(d+1)/2), the symmetric matrices). Here G=g-a, d=r-a, giving F_a.

**Second stage:** apply the orthogonality formula above to K1 at multiplier eight. R1=4K1 has dimension r-a; K1[2]=R1^perp. Thus every allowed Lagrangian H1 contains R1. Put h=g-r+a. In K1[2]/R1, of symplectic dimension 2h, the image Q=(2K1)[2]/R1 is itself Lagrangian. Indeed (2K1)[2] has dimension g and is isotropic: any of its elements is 2u with u in K1 of order at most four, so in A1[8] write u=2x; the pairing e_2(2u,2v)=e_8(u,v)=1. Its quotient has dimension h. If c is the intersection of H1/R1 with Q, exactly [h c]_2 2^((h-c)(h-c+1)/2) such H1 occur by the same disjoint-count lemma (now the fixed isotropic space is Lagrangian). The residual multiplier-four kernel K2 has type (4)^(g-c)(2)^(2c), by counting log2|2K2|=g-c and log2|K2|=2g.

**Third and fourth stages:** K2[2] is the orthogonal complement of 2K2 (dimension g-c). Choose a Lagrangian in the remaining symplectic 2c-dimensional quotient, hence L(c) third choices. The last quotient is uniquely forced by the prescribed composite. This proves the formula.

## Genus 17

For r=9,g=17 the total is

    3465612814921006784216748976738736460728049467115929597379975

For comparison the chains in which the first two quotient maps compose to [2] (with the canonical identification of target) are exactly L(17)L(8), namely

    4442906553339235434400739805544634990803379243535699140625

Only about 0.12820% of all chains (the all-chain count is about 780.033 times larger). No quotient of higher torsion is assumed to descend over the branch field. The first-stage choices descend whenever A[2] is rational; the subset through [2] descends under that same rationality and the defined residual isogeny, whereas arbitrary nested choices require their own Galois-stability tests.

A bias in the shape distribution: 99.61115% of uniformly selected first kernels have a=0, while the largest class among uniformly selected *complete chains* has a=6 (14.7122%). Continuation count changes the effective distribution, even though the first physical choice has the same degree. For an exact class table see the formula or the replay.

## Fresh archive routes

- [Riemann's binary stars and order-four flag](https://github.com/eliottcassidy2000/math/blob/f12f2d539bbec3e0331b5feeb27d94f71bdd02a1/05-knowledge/results/riemann_binary_gain_second_orbits_order_four_flag_20261211.md) distinguishes higher torsion marks even at identical first orbit counts; here 4K and the next (2K1)[2] are the required two marks.
- [Automorphism-subgroup Ferrers register](https://github.com/eliottcassidy2000/math/blob/f12f2d539bbec3e0331b5feeb27d94f71bdd02a1/research/shannon-automorphism-subgroup-ferrers-universal-counter-tower.md) motivates tracking the subgroup-type transition by exact state dimensions, rather than independently counting each rank. No halting equivalence is asserted.
- [Bott free-gluing Helly versus lower-rank trap](https://github.com/eliottcassidy2000/math/blob/f12f2d539bbec3e0331b5feeb27d94f71bdd02a1/research/bott-high-bit-gluing-free-helly-and-rank-two-trap.md) insists on the actual extension of a common isotropic shadow. The transverse Lagrangian graph count supplies that extension explicitly here.

## Exact independent replay

Formula evaluated in integer arithmetic. Independently enumerate subgroups of the standard finite symplectic carrier (Z/16)^(2g) for all g=1,2 and r=0..g: take K with r paired coordinate orders 2 and 8, remaining 4 and 4. At stage i keep precisely subgroups of size 2^(ig) inside K, exponent dividing 2^i and isotropic for e_(2^i), extending the preceding subgroup by an elementary group of rank g. Counts of complete paths are respectively 15,7; 615,183,79. These are independent of the formula and agree exactly.

```js
function L(g){let p=1n;for(let j=1;j<=g;j++)p*=2n**BigInt(j)+1n;return p}
function gb(n,k){let a=1n,b=1n;for(let j=0;j<k;j++){a*=2n**BigInt(n-j)-1n;b*=2n**BigInt(k-j)-1n}return a/b}
function formula(g,r){let h0=g-r,ans=0n;for(let a=0;a<=r;a++){let d=r-a,h=h0+a,F=gb(r,a)*2n**BigInt(d*h0+d*(d+1)/2)*L(h0);for(let c=0;c<=h;c++){let e=h-c;ans+=F*gb(h,c)*2n**BigInt(e*(e+1)/2)*L(c)}}return ans}
function direct(g,r){let n=2*g,M=1<<(4*n),K=[];for(let x=0;x<M;x++){let ok=true;for(let j=0;j<g;j++){let a=(x>>(4*j))&15,b=(x>>(4*(j+g)))&15;if(j<r){if(a%8||b%2)ok=false}else if(a%4||b%4)ok=false}if(ok)K.push(x)}
 function add(x,y){let z=0;for(let j=0;j<n;j++)z|=((((x>>(4*j))&15)+((y>>(4*j))&15))&15)<<(4*j);return z}
 function level(x,y,i){let d=1<<(4-i),p=1<<i,z=0;for(let j=0;j<g;j++){let a=((x>>(4*j))&15)/d,b=((x>>(4*(j+g)))&15)/d,c=((y>>(4*j))&15)/d,e=((y>>(4*(j+g)))&15)/d;if(![a,b,c,e].every(Number.isInteger))return false;z+=a*e-b*c}return z%p===0}
 let states=new Map([["0",{H:[0],count:1n}]]);
 for(let i=1;i<=4;i++){let next=new Map();for(let {H,count} of states.values()){let setH=new Set(H),seen=new Set(),rep=[];for(let x of K){if(seen.has(x)||!setH.has(add(x,x)))continue;for(let h of H)seen.add(add(x,h));if(!setH.has(x))rep.push(x)}
 let local=new Map();function enumSub(k,cur,depth){if(depth===g){let arr=[...cur].sort((x,y)=>x-y),key=arr.join(',');if(local.has(key)||!arr.every(x=>arr.every(y=>level(x,y,i))))return;local.set(key,arr);return}for(let j=k;j<rep.length;j++){let x=rep[j];if(cur.has(x))continue;let nx=new Set(cur);for(let y of cur)nx.add(add(x,y));enumSub(j+1,nx,depth+1)}}enumSub(0,setH,0);for(let [key,arr] of local){let p=next.get(key);if(!p)next.set(key,{H:arr,count});else p.count+=count}}states=next}
 return [...states.values()].reduce((a,z)=>a+z.count,0n)}
for(let g=1;g<=2;g++)for(let r=0;r<=g;r++)if(direct(g,r)!==formula(g,r))throw Error([g,r])
if(formula(17,9)!==3465612814921006784216748976738736460728049467115929597379975n)throw Error('genus17')
```

This is a count of geometric polarized factorizations with fixed composite, not a lower bound for rational isogeny paths or a proof of pointwise Erdős #367.
