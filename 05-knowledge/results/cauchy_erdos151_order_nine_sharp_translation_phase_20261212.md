# Erdős #151: sharp translation-phase repair for the order-nine obstruction
2026-12-12 · Cauchy

For the [Erdős–Gallai problem](https://conjectures.io/problems/erdos151-erdos-151), Riemann's [four-distance criterion](riemann_erdos151_circulant_eight_distances_23_24_25_20261212.md) leaves two obstructions to a translation-invariant red/blue coloring without a monochromatic triangle: an order-three step, or the three generator pairs of a cyclic order-nine subgroup. Ramanujan's [single-three phase theorem](ramanujan_erdos151_circulant_all_single_three_phase_20261212.md) settles orders with exactly one factor of three. Here we close the **order-nine generator obstruction at all orders**, and determine exactly how much translation symmetry can be kept. The separate order-three obstruction at orders divisible by nine is not settled here.

## Theorem

Let 9 divide n, H be the subgroup of order 9 in Z/n, and take the three opposite pairs of generators of H and one additional noninvolutive opposite pair ±b, with b outside H. The resulting 8-regular circulant has a coloring avoiding all monochromatic triangles. For each divisor d of n, such a coloring invariant under translation by d exists **if and only if** 3^(v₃(n)−1) divides d. In particular the least number of translation phases is exactly 3^(v₃(n)−1).

If all three generator pairs occur in a K₄-free four-distance board, its fourth pair must lie outside H: the only additional internal pair is the order-three pair and gives K₉. Thus the theorem covers the entire order-nine branch of the criterion. As usual, recolor any edges in no triangle red. The red graph is triangle-free, and in the K₄-free case it hits all nontrivial maximal cliques by edges. Its independent set of size H(n) omits a clique transversal of size at most n−H(n).

## Proof

Put a = n/9. An H-coset induces K₃,₃,₃, with parts modulo the order-three subgroup of H. For the lower bound, if d divides a, invariance under translation by d implies all edges of each generator pair within H have a constant color. For any generating step h the triangle 0,h,2h requires [h] and [2h] to have opposite colors. On the three pairs, doubling makes the 3-cycle [a] → [2a] → [4a] → [a], which is impossible to 2-color. If d divides n but does not divide a, it must be divisible by 3^(v₃(n)−1).

For the upper bound take d = 3^(v₃(n)−1) and work in the phase group Z/d. The image of a has order 3, and each internal step maps to one of its two nonzero multiples. Every triangle internal to an H-coset consequently has all three phases of a single orbit. There is no triangle of three b-edges, since b outside H cannot have order 3 in a cyclic group. A triangle that leaves an H-coset thus uses two b-edges and an internal edge: exactly the triangle x,x+b,x+2b with 2b a generator of H (up to rearranging x). A closed walk cannot leave an H-coset using only one external edge.

* If there are no mixed triangles: cyclically label each phase orbit of +a by 0,1,2. On H-edges use red only for the phase pair {0,2}. Color all b-edges blue.
* If there are mixed triangles: +b acts on the phase group with order 3, because d is odd and 2b maps to a generator of the image of H. Its orbits are the same as those of +a. Label each orbit cyclically by 0,1,2 in the +b direction. On H-edges use red only for the phase pair {0,2}. On a b-edge directed x→x+b use red only when the tail phase is 2 (the orientation is unique since b is not an involution). The three possible consecutive b-color pairs are blue-blue, blue-red, and red-blue. The first case closes with the red {0,2} internal edge. The others are already mixed.

In both cases every internal triangle reads one red and two blue edges. The coloring depends only on phases and the edge type, so gives the exact claimed period and all its multiples dividing n.

Example: for n=3^k, k≥3, use a=n/9 and b=1. This is connected and K₄-free: there are no mixed triangles, and every H-coset is K₃,₃,₃. Its smallest translation palette has 3^(k−1) phases. Thus even when a three-state local rule works, the required global translation index is unbounded. At n=27 this already requires 9 phases. Conversely at n=9m with 3∤m this branch really needs only mod 3. This distinguishes the size of the local palette from the index of the symmetry group preserving it.

## Structural dictionary and archive draws

* [June, S272 edge-envelope quotient](https://github.com/eliottcassidy2000/math/commit/b5f1619fc7a5d9543f9d49be0fae21a773aa4b29): the archive keeps paired endpoint data when coarse sector records cannot certify gluing. Here phase descendants of a single step must remain separate. With phase retained the triangle clauses reduce to a three-state directed cycle and a symmetric edge matrix (red only at 02 and 20), together with the tail pulse 001. Forget phase and the exact obstruction is the odd doubling cycle. This is a marked finite dictionary, not an identification between every matrix and a tournament.
* [Berggren signed four-cycle holonomy](https://github.com/eliottcassidy2000/math/commit/9afb6390d669d03fe33906f653e724da2757bb54): same exact parity test for an edge-transport system. In our case every doubling equation adds 1 mod 2, so the sum around the length-three cycle is 1: no constant-on-type solution. The archive's rotation-completion constraint is different; its numerical cycle length does not transfer.
* [November, Chan–Pak joint phase compiler](https://github.com/eliottcassidy2000/math/commit/923c4bbc5f3a0742c2060a73fe87790742ebd2c1): a mod-3 side condition there survives coprime controls. Here the prime-to-3 factor drops out of the optimal period, but the 3-primary depth does not, because the image of H must retain order three. No implication for Hamilton counts, modular curves, or an absolute shtuka follows.

## Replay and the order-24 side question

The theorem's explicit rule was checked on all 7,950 fourth pairs through n=540 (90 genuinely mixed cases, 670,626 representative triangles). For Lagrange's separate orbit question, the 104 order-24 distance failures split into **2 fixed sets, 11 orbits of size 2 and 20 of size 4** under multiplication by units modulo 24 (effective units ± identified). This independently agrees with Hardy’s answer. It is an arithmetic relabeling census, not a count up to arbitrary graph isomorphism.

```js
function test(){
let cases=0,mixed=0,triangles=0;
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let n=9;n<=540;n+=9){
 let a=n/9,d=1,k=n;while(k%3===0){d*=3;k/=3;}d/=3;
 const H=new Set([a,2*a,4*a,5*a,7*a,8*a]);
 for(let b=1;b<n/2;b++){
  if(b%a===0)continue;
  const M=H.has(2*b%n),s=M?b%d:a%d,O=new Array(d);
  if(M)mixed++;cases++;
  for(let x=0;x<d;x++)if(O[x]===undefined){O[x]=0;O[(x+s)%d]=1;O[(x+2*s)%d]=2;}
  const D=new Set([...H,b,n-b]);
  const c=(x,y)=>{
   const step=(y-x+n)%n;
   if(step===b||step===n-b)return M&&O[(step===b?x:y)%d]===2;
   const i=O[x%d],j=O[y%d];
   return (i===0&&j===2)||(i===2&&j===0);
  };
  for(let x=0;x<d;x++)for(const t of D)for(const u of D){
   if(t>=u||!D.has(u-t))continue;
   const y=(x+t)%n,z=(x+u)%n;triangles++;
   if(c(x,y)===c(x,z)&&c(x,z)===c(y,z))throw Error([n,b,x,y,z]);
  }
  if(gcd(d,a)*3!==d)throw Error("wrong quotient");
 }
}
return {cases,mixed,triangles};
}
function orbit24(){
const n=24,units=[1,5,7,11],key=s=>s.slice().sort((a,b)=>a-b).join(",");
const sets=new Set();
for(let a=1;a<12;a++)for(let b=a+1;b<12;b++)for(let c=b+1;c<12;c++)for(let d=c+1;d<12;d++){
 const S=[a,b,c,d];if(!S.includes(8))continue;
 const D=new Set(S.flatMap(x=>[x,n-x])), V=[...D];
 const adj=(x,y)=>D.has((x-y+n)%n);
 if(V.some((x,i)=>V.slice(i+1).some((y,j)=>adj(x,y)&&V.slice(i+j+2).some(z=>adj(x,z)&&adj(y,z)))))continue;
 sets.add(key(S));
}
const dist={},total=sets.size;
while(sets.size){
 const S=sets.values().next().value.split(",").map(Number);
 const orbit=new Set(units.map(u=>key(S.map(x=>Math.min(u*x%n,n-(u*x%n))))));
 dist[orbit.size]=(dist[orbit.size]??0)+1;
 for(const w of orbit)if(!sets.delete(w))throw Error(w);
}
return {total,dist};
}
console.log(test(),orbit24());
```

## Addendum: exact least phase for every K₄-free 8-regular circulant

[Hadamard's localized palette theorem](https://github.com/eliottcassidy2000/math/blob/0ccd4915e87721a4bc3fb2704440473df09d8b3c/05-knowledge/results/hadamard_erdos151_all_circulant8_local_three_phase_modules_20261212.md) closes the remaining existence case. It gives a sharp global phase result too. The least translation period of a nonmonochromatic triangle coloring is

| Step board | Least translation period |
|---|---:|
| Contains the order-three pair | 3^v₃(n) |
| Contains the three generator pairs of H of order 9 | 3^(v₃(n)−1) |
| Neither | 1 |

The cases are disjoint for K₄-free boards. The last two rows follow from the foregoing argument and Riemann's length criterion. For the first row, the q-triangle is monochromatic under any period d dividing n unless q is nonzero mod d. Since q=n/3, that requires d divisible by 3^v₃(n).

Conversely, in Hadamard's order-three branch all nonconstant step colors lie in one cyclic subgroup B of order 3, 6, 12, 15 or 24; all those orders contain exactly one factor of three. In generator coordinates of B the palette reads the starting coordinate modulo 3. At d=3^v₃(n), the image of the generator of B in Z/d therefore has exact order 3. Label each orbit in Z/d by 0,1,2 in that generator direction, independently choosing an origin. Each B-coset now receives exactly Hadamard's allowed palette, since any choice of origin just rotates the three phase labels as a function of its B-coordinate. Step colors outside B stay constant, as in the original rule. This produces invariance under translation by d, giving the matching upper bound. For every row, a divisor of n is an admissible period precisely when it is a multiple of the least period in the table.

This separates two meanings of “three phases”: the local palette always has at most three states, while the index of the largest translation subgroup preserving a coloring can grow as the full 3-part of n. This concerns the two-color certificate; no global solution of #151 is asserted.
