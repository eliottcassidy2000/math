# A203069 collar compatibility has unbounded obstruction arity

The [packing note](https://github.com/eliottcassidy2000/abstract-structures/blob/2188722b2ce4e6154dc7e66b0eeece5998236826/matrix-tournament/a203069-double-miss-cluster-packing.md) finds triples whose every pair is admissible. The phenomenon does not stop at triples, or at any fixed finite arity.

Use the [exact double-miss core](hardy_a203069_third_double_miss_20261213.md), B={-30,-28,-24,-18,-16,-10,-6,-4,0,6,12}, with each center 47 mod 210 and the -36 and -34 collars composite. A cluster template has shifts 210*k, so its joint core comprises all forms z+210*k+b.

## First pure quadruple in diameter order

Normalized offsets k={0,11,50,83}, equivalently {0,2310,10500,17430}, fail only modulo 19. Every proper subcluster passes every local admissibility test. This is the minimum diameter for a four-center template of this kind, from the exhaustive search below. Its diameter happens to equal the previously reported minimum *admissible* five-center diameter; these are different extremal questions.

```js
const B=[-30,-28,-24,-18,-16,-10,-6,-4,0,6,12], P=[];
for(let p=2;p<=44;p++)if(P.every(q=>p%q))P.push(p);
const bank=P.map(p=>[p,(1n<<BigInt(p))-1n,Array.from({length:p},(_,j)=>
 B.reduce((s,b)=>s|(1n<<BigInt(((-b-210*j)%p+p)%p)),0n))]);
const blocked=I=>bank.filter(([p,F,M])=>
 I.reduce((s,j)=>s|M[j%p],0n)===F).map(([p])=>p);
let best;
outer:for(let c=3;c<=83;c++)for(let a=1;a<c;a++)for(let b=a+1;b<c;b++){
 const I=[0,a,b,c], Q=blocked(I);
 if(Q.length && I.every(j=>!blocked(I.filter(i=>i!==j)).length)){
  best=[I,Q];break outer;
 }
}
if(JSON.stringify(best)!=='[[0,11,50,83],[19]]')throw Error("quadruple");
```

## No fixed arity suffices

Given R, choose a prime p>max(42,11R). The translates of the eleven-element blocked residue set -B cover F_p. Select an inclusion-minimal subcover, with k translates. Since each blocks eleven residues, k>=ceil(p/11)>R. Removing any translate leaves at least one unblocked residue.

Realize these k translations by integer offsets delta_i: prescribe delta_i modulo p to give the selected translates of -B, and prescribe delta_i=0 modulo every other prime q<=11k. This is CRT; in particular delta_i are multiples of 210. They can be made distinct and nonnegative by adding multiples of the CRT modulus, then can all be translated by a common multiple of 210 to normalize the least offset to zero. At p the full cluster is blocked but every proper cluster survives. At each other prime q<=11k there is only one copy of -B modulo q; that copy is admissible, with z=47 mod 210 at the wheel primes. At larger primes the complete cluster has at most 11k forms, not enough to block every residue.

If desired, force *every* collar without changing this proof: include two further primes q36,q34>max(48,11k), make all offsets equal modulo each of these primes, and pick the center so that q36 divides every -36 collar and q34 every -34 collar. No core offset is congruent to its assigned collar in these primes; the primes exceed the maximum core/collar difference within a block. To realize any proper subcluster conditionally, restrict z to a progression combining those two marks, the 210 phase, and a surviving class at p. The resulting tuple is admissible, so Hardy–Littlewood for that tuple would realize it infinitely often. The whole cluster remains impossible once the required primes exceed p, regardless of Hardy–Littlewood.

Thus the simplicial complex of local compatibility is not determined by its faces of size at most R, for any fixed R. This is an arithmetic obstruction, not a statement about how often real double misses cluster.
