# Single-high clean banks: exact minimum physical width at optimal count

This answers the width question in [Littlewood's full coarse latent-word frontier](https://github.com/eliottcassidy2000/math/blob/88bde18e7a77da8872fc112f4c38401ca4045eac/research/littlewood-gilbreath-coarse-all-weights-fault-frontier-and-two-component-count.md) for weight one, or by complementation weight K−1. This uses the same minimal compressed menu as [the single-high fault frontier](https://github.com/eliottcassidy2000/math/blob/e7f3897a6eb13411376f17f2b467a2c0acf761d2/research/hardy-gilbreath-coarse-single-high-slot-exact-all-fault-budget.md): K ordered ambiguous slots with boundaries 0,…,K, overall count trusted, width measured in compressed slots. An interval [i,j) reports whether the unique high slot lies among i,…,j−1. Width in an uncompressed tape with guaranteed slots between ambiguous slots is a separate problem.

At the already sharp clean count ceil(K/2), the smallest possible maximum interval length is:

- **1** for K=2,3.
- **2** for K=4,5,7.
- **3** for K=6 and for every K≥8.

The trivial K=1 register takes no reads. Among width-at-most-two banks at the optimum count, the respective multiplicities at K=2,3,4,5,6,7,8,9 are **2,8,2,8,0,3,0,0**, and all larger K have multiplicity zero.

## Why width two runs out

Fuse 0 and K as one boundary vertex, but keep the physical interval and its width for each observation. Adjacent high slots disagree only on reads touching their common boundary, so every boundary must have positive degree. Thus minimum-size even banks are matchings, and minimum-size odd banks have one three-vertex path and pairs. A bank fails exactly when a proper circular block of boundary vertices is a union of entire paid components: take the two slots at that block's ends; their report vectors differ on exactly the edges crossing the block. This is the noncrossing-block form of [Lagrange's cumulant criterion](https://github.com/eliottcassidy2000/math/blob/74a34108046079edbd1217290f0875223d0ed404/research/lagrange-gilbreath-coarse-single-high-clean-banks-noncrossing-cumulants.md).

A two-vertex component cannot use adjacent boundary vertices, since the corresponding two-site block closes. At width two it must therefore occupy the outer vertices of a cyclic three-site arc. If its middle vertex belongs to another pair, the second pair also has width two and the two pairs make one closed four-consecutive-site block. This is fatal whenever K>4 (including arcs at the physical seam). Thus for K>4 every pair middle must belong to the unique triple. There are at most three distinct such middle sites, so K≤9. At K=9 all three middle sites would be used. Two middle sites cannot be a distance of one apart (an endpoint would belong to the triple) or two apart (pairs would share an endpoint). Therefore the three triple sites would be equally spaced at distance three around the nine-cycle. They cannot be connected by length-two physical reads. This also rules out K=9. For even K>4 there is no triple at all.

A width-one read singles out just one high location, and all omitted locations are indistinguishable. It needs K−1 reads, proving the first width boundary.

## Width-three construction

For K=2c≥4 use intervals [0,2), [1,4), [3,6), …, [2c−5,2c−2), [2c−3,2c−1), with the middle list interpreted as empty when c=2. There are c intervals. Their K report vectors are precisely the empty set, each singleton interval once, and each successive interval pair once. Consequently they decode and use width at most three. For odd K≥5 use the construction on K−1 slots, then add one new location at the right and read the final previously uncovered slot as a singleton. The new location has the empty signature and the old empty signature now has the singleton bit. The upper bound still uses ceil(K/2) intervals. At width two, explicit exceptional banks are [0,2),[1,3) for K=4; [0,1),[1,3),[2,4) for K=5; and [0,2),[1,3),[3,5),[4,6) for K=7.

## Replay
```js
const want=[2,8,2,8,0,3,0,0];
function works(K,T){
 return new Set(Array.from({length:K},(_,j)=>T.map(([i,k])=>+(i<=j&&j<k)).join(''))).size===K;
}
function count(K){
 let A=[];for(let i=0;i<K;i++)for(let j=i+1;j<=Math.min(i+2,K);j++)if(i||j!==K)A.push([i,j]);
 let b=0,r=Math.ceil(K/2);
 function pick(i,T){if(T.length===r){b+=+works(K,T);return;}
 for(let j=i;j<=A.length-r+T.length;j++)pick(j+1,[...T,A[j]]);}
 pick(0,[]);return b;
}
function build(K){
 if(K===2||K===3)return Array.from({length:K-1},(_,i)=>[i,i+1]);
 if(K%2)return [...build(K-1),[K-2,K-1]];
 let T=[[0,2]];
 for(let i=1;i<K-3;i+=2)T.push([i,i+3]);
 return [...T,[K-3,K-1]];
}
for(let K=2;K<=9;K++)if(count(K)!==want[K-2])throw Error('width-two count '+K);
for(let K=2;K<=500;K++){let T=build(K);if(!works(K,T)||T.length!==Math.ceil(K/2)||T.some(([i,j])=>j-i>3))throw Error('bank '+K);}
```

## Archive transfers

- [June named endpoints and two free laws](https://github.com/eliottcassidy2000/math/blob/a454058d480fa6d7b839ce49ca59fe6f34ce726c/07-reflections/the-two-named-endpoints-are-moments-and-cumulants-of-two-free-laws.md): noncrossing cuts explain collisions, but an additional physical width constraint still has to be audited in the original address order.
- [October circulant necklace codec](https://github.com/eliottcassidy2000/math/blob/3af7a4e9f572cced0f85cd25b73284e7383777b2/05-knowledge/results/circulant_necklace_bijection_20261020/CIRCULANT_NECKLACE_BIJECTION.md): nearby addresses with the same cyclic type do not necessarily have the same legal lift. The fused ground has two physical endpoint names.
- [November paired-descent source rewrite](https://github.com/eliottcassidy2000/math/blob/1a7838051810b4d823b07dfc654159dd9b56ae9e/05-knowledge/results/h13_paired_descent_20261111/square_graceful/PROOF.md): append a single control while preserving the old distinguished target. Here a singleton read rescues the previously empty codeword before appending the new empty location.

Full recovery of the coarse latent register, not the prime-only apex budget or a leading-wall claim.
