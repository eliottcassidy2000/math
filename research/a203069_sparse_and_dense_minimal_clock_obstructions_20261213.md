# Sparse and dense minimal obstructions on the same A203069 clock

Start with the [unbounded obstruction-arity construction](https://github.com/eliottcassidy2000/math/blob/ee685034b728cf22953218c381b65c450836350f/research/a203069_cluster_unbounded_obstruction_arity_20261213.md). Its eleven-point forbidden set can be reflected, rescaled and translated into S={0,1,3,6,7,10,12,13,15,18,21} for every sufficiently large prime p. An inclusion-minimal cover of Z/p by S+K has a private residue for each k∈K: a residue in S+k and in no other translate.

**Sparse obstructions.** S surjects onto Z/8 (this uses all three extra points beyond the eight wanted residues). Place starts at multiples of 8 in [0,p−1]. On the integer line this pattern covers everything. On restriction to the prime clock, only a strip of bounded width near the cut can be missed because 0≤s≤21. Add one start x for each missed x, using 0∈S, then delete redundant translates. The result has between ceil(p/11) and p/8+O(1) starts.

**Dense minimal obstructions.** On Z/18 take starts {0,2,5,6,12}. This covers all eighteen residues. The respective private residues are 10,14,11,16,4. These are private on the integer-periodic lift too: the stated residue has just one pair (k mod 18,s∈S) representing it. Thus each individual periodic start has one private residue within distance 21. Restrict the repeating pattern to [0,p−1], patch the bounded missed strip as above, and delete redundant translates. Every start sufficiently far from the cut keeps its private residue, since neither wraparound nor the new starts can reach it. Hence there is a minimal cover of size 5p/18+O(1). The two bounds separate by at least (11/72)p−O(1), or by a factor at least 20/9 asymptotically.

A short replay of the finite ingredients:

```js
const S=[0,1,3,6,7,10,12,13,15,18,21], K=[0,2,5,6,12];
if(new Set(S.map(s=>s%8)).size!==8)throw Error('sparse tile');
const hits=Array.from({length:18},()=>[]);
for(const k of K)for(const s of S)hits[(k+s)%18].push(k);
if(hits.some(a=>!a.length))throw Error('dense cover');
if(JSON.stringify(K.map(k=>hits.findIndex(a=>a.length===1&&a[0]===k)))
 !=='[10,14,11,16,4]')throw Error('private residues');
```

Use the same CRT transport from the source note to turn either of these two covers into a cluster with exactly one obstructing prime, every proper subcluster admissible, and all composite collars certifiable at two additional primes. The offsets from CRT can be large; this says nothing about minimum span, nor does it assert that any prime cluster occurs. The point is that the size of the *smallest* obstruction at a clock and the size of an obstruction *minimal by deletion* are distinct invariants already for this fixed eleven-form pattern. A scalar report of complete coverage identifies neither.
