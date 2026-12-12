# Binary Golay centroid: the exact stabilizer and its projective tournament seams

2026-12-12. Equal counts do not imply equal quotient structure. The 23 centroid cells of 89 nonzero binary Golay syndromes have exact linear stabilizer C23:C11. The Paley(23) tournament on the cell labels extends to a 24-chart projective atlas, but the orientations cannot be glued to a single tournament. Finally, 89 does occur as genuine elliptic torsion over three of the four nearby primes. These are distinct statements. The same research thread’s [finite-rank ordinal fusion](https://github.com/eliottcassidy2000/math/blob/b0c782f3d80df45d739419ff0137d37a1b92209d/05-knowledge/results/littlewood_erdos592_cross_wing_finite_rank_fusion_20261212.md) is a separate sufficient condition for Erdős #592, which is still open.

## 1. Each 89-cell remembers its singleton

Use the [standard cyclic QR chart](https://www.sciencedirect.com/science/article/abs/pii/S0020025510003889): the syndrome space is F_(2^11), the 23 coordinate syndromes are s_x=β^x for x∈F23, and β has minimal polynomial X^11+X^9+X^7+X^6+X^5+X+1 and order 23. Every nonzero syndrome is uniquely a sum of one, two, or three distinct coordinate syndromes. Write C_a for the cell of supports with centroid a.

**Additive invariant:** the xor of all the syndromes in C_a is exactly s_a. It suffices to prove this at a=0, since multiplication by β^a translates the support. At coordinate 0 there is one singleton, no contributing centered pair, and 11 centered triples containing 0, giving even incidence. At a named nonzero coordinate x there is one opposite pair and ten triples: among the eleven unordered distinct pairs summing to −x, exclude {x,−2x}. The result is odd incidence. Thus the total xor is the sum of all s_x except s_0, equal to s_0 since the sum of the 23 powers of β is zero.

**Classification:** any linear permutation of the syndrome space preserving the partition, with induced cell permutation π, must send s_a to s_(π(a)) by the preceding xor invariant. The two-coordinate supports then force π((x+y)/2)=(π(x)+π(y))/2 for x≠y, and the equation also holds at x=y. Subtracting π(0) reduces this to additivity, so π(x)=ux+v on the prime field F23. It lifts linearly on the syndromes iff β^u is a root of the same minimal polynomial, by applying the original polynomial relation to the coordinate vectors. These roots are the powers β^(2^j); the powers of 2 comprise the 11 nonzero squares modulo 23. Conversely all such maps are explicitly z↦β^v z^(2^j). The s_x span the syndrome space, so there is no kernel acting inside the cells. The group has order 253.

In particular, *no* order-89 linear symmetry preserves the partition. An order-89 multiplicative orbit has xor zero (sum a nontrivial geometric progression), whereas each centroid cell has nonzero xor. This gives a linear invariant independently confirming the nonidentity of the two partitions in [Euclid's exact Paley overlap calculation](https://github.com/eliottcassidy2000/math/blob/3646ec9c60166907c62eb2d6992e3de9d43495cd/05-knowledge/results/euclid_gilbreath89_golay23_clock_and_paley_overlap_20261212.md).

## 2. What glues: a 3-point sign, not an edge direction

On the 24-point projective line over F23, take any homogeneous representative v_x for each point. For distinct p,a,b set
```
τ(p,a,b) = χ(det(v_p,v_a) det(v_a,v_b) det(v_b,v_p)),
```
where χ is the quadratic character. The expression is independent of representative (each rescaling enters twice), alternating (χ(−1)=−1), and preserved by PSL(2,23). Fixing one omitted point p makes τ(p,a,b) the orientations of a tournament on the other 23 points. The chart p=∞ reads χ(b−a), the Paley convention. This uses the usual [projective two-tournament](https://modnet.imj-prg.fr/preprints/papers/archive/44.pdf#page=8), with the following explicit overlap count.

In a four-point configuration the four face values, listed with inherited index order, multiply to +1: each two-point determinant occurs twice after writing each face in increasing order. Therefore the two charts centered at p and q differ on an edge {a,b} exactly when τ(p,q,a) and τ(p,q,b) differ. Send p,q to ∞,0 by a determinant-one projective transformation; the signs on the other points are then χ(a). This is an 11|11 cut. The charts disagree on exactly **121 of the 231 overlap edges**, and the binary disagreement matrix is u1ᵀ+1uᵀ, of rank 2. Equivalently a fixed ordered edge is read each way by eleven choices of omitted point. The simple group can act faithfully on the atlas, permuting the charts; it cannot act on one tournament by preserving all its directions (even an involution would interchange the endpoints of some edge). This is a concrete reason to preserve the extra mark when gluing. For #592 it is a warning: bounded rank of differences between charts does not entail bounded rank of the actual cross-wing bank, and no ordinal coherence is claimed here.

There is a literal pair-of-pants quotient on the marked chart. Send its boundary loops in order to z↦2z, z↦12z+1, z↦z−2. They have product identity and orders (11,11,23); the first two generate the centroid stabilizer since their product is translation by 2. These are orders of images in a finite quotient, not torsion in the surface fundamental group. The four faces in the projective identity are not graph neighbors: in the [Berggren tree](https://www.numdam.org/item/10.5802/aif.3522.pdf#page=12) a nonroot triple has one parent and three children, hence degree four in the undirected tree. A degree-two cycle would require a separately chosen walk or quotient.

## 3. Where the number 89 really can be torsion

The Hasse trace needed to have 89 rational points over F_p is p+1−89. For p=101,103,107,109 the traces are 13,15,19,21. Explicit nonsingular curves y²=x³+ax+b with 89 rational points have (a,b) equal to (4,45), (1,29), (1,82) at the first three primes respectively. Since 89 is prime their rational point groups are cyclic of order 89. At 109, the interval in [Hasse's bound](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=155) is strictly between 89 and 178, so no 89-torsion exists. This split is arithmetic, independently of 89≡−11 mod 100. Likewise five all-even halving steps have multiplier 1/32: the unique odd prime where that multiplier alone becomes identity is 31. That alias does not supply an order-89 Golay action.

## Replay

Enumerates all 2,048 syndromes, tests all affine slopes, checks 276 chart pairs and 10,626 four-point configurations, and counts the indicated elliptic curves directly.

```js
const ok=(p,m)=>{if(!p)throw Error(m)};
const mod=(x,p)=>((x%p)+p)%p;
const taps=(1<<11)|(1<<9)|(1<<7)|(1<<6)|(1<<5)|(1<<1)|1;
const s=[1];
for(let i=1;i<=23;i++){let v=s.at(-1)<<1;if(v&2048)v^=taps;s.push(v);}
ok(s[23]===1&&new Set(s.slice(0,23)).size===23,"cyclic chart");
const seen=new Set([0]),sizes=Array(23).fill(0),sums=Array(23).fill(0);
function add(A){
  const x=A.reduce((u,j)=>u^s[j],0);
  ok(!seen.has(x),"nonperfect");
  seen.add(x);
  const h=mod(A.reduce((u,j)=>u+j,0)*(A.length===1?1:A.length===2?12:8),23);
  sizes[h]++;sums[h]^=x;
}
for(let a=0;a<23;a++){
  add([a]);
  for(let b=a+1;b<23;b++){add([a,b]);for(let c=b+1;c<23;c++)add([a,b,c]);}
}
ok(seen.size===2048&&sizes.every((v,i)=>v===89&&sums[i]===s[i]),"fiber sum");
let affine=0;
for(let a=1;a<23;a++){
 let v=0;
 for(let j=0;j<=11;j++)if((taps>>j)&1)v^=s[(a*j)%23];
 if(!v)affine+=23;
}
ok(affine===253,"group order");
const curves=[];
for(const p of [101,103,107,109]){
 const roots=Array(p).fill(0);for(let y=0;y<p;y++)roots[y*y%p]++;
 let hit=null;
 for(let a=0;a<p&&!hit;a++)for(let b=0;b<p&&!hit;b++){
   if(!mod(4*a*a*a+27*b*b,p))continue;
   let N=1;for(let x=0;x<p;x++)N+=roots[mod(x*x*x+a*x+b,p)];
   if(N===89)hit=[a,b];
 }
 curves.push([p,hit]);
}
console.log({syndromes:seen.size,affine,curves});
const U=Array.from({length:24},(_,i)=>i), v=x=>x===23?[1,0]:[x,1];
const residue=new Set(U.slice(1,23).map(x=>x*x%23));
const det=(x,y)=>{const a=v(x),b=v(y);return mod(a[0]*b[1]-a[1]*b[0],23)};
const tau=(a,b,c)=>residue.has(det(a,b)*det(b,c)*det(c,a)%23)?1:-1;
let tetrahedra=0,pairs=0;
for(let a=0;a<24;a++)for(let b=a+1;b<24;b++){
 const X=U.filter(x=>x!==a&&x!==b);
 ok(X.reduce((u,x)=>u+tau(a,b,x),0)===0,"balanced");
 let diff=0;
 for(let i=0;i<X.length;i++)for(let j=i+1;j<X.length;j++){
   const c=X[i],d=X[j],s=tau(a,c,d)*tau(b,c,d);
   ok(s===tau(a,b,c)*tau(a,b,d),"seam");
   if(s===-1)diff++;
   if(b<c)tetrahedra++;
 }
 ok(diff===121,"chart difference");pairs++;
}
console.log({tetrahedra,pairs});
```
