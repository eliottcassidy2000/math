# A common rainbow cut forces exact anchored widths 3, 7, 10

In the [rainbow menu model](https://github.com/eliottcassidy2000/math/blob/6dc812ed265ad60fbbb5990e61a952d9269085f1/research/cauchy-rainbow-menu-ternary-counts-and-quaternary-cutoff.md), call a family **anchored** if one named q-subset is rainbow in every coordinate. The least widths for q=3,4,5 are respectively **3,7,10**. In particular any nine-coordinate solution of the [unrestricted quinary bracket](https://github.com/eliottcassidy2000/math/blob/8970aa72cd1711f985f1972d7b64c72519b9eb4f/research/rainbow-menu-matching-cut-lower-bound-and-quinary-bracket.md) must have no common rainbow cut. [Kaczynski’s independent shell argument](https://github.com/eliottcassidy2000/math/blob/ccd2bc625aab5dfd58e15d14ec621653cb140804/research/quinary-rainbow-menu-exact-ten-matching-shell-argument.md) subsequently closes the unrestricted quinary case at ten.

## Exact shell count, including unbalanced coordinates

Write A for the q anchor positions and B for the other q−1. For each 0≤k≤q−1 the k-swap shell has binom(q,k)binom(q−1,k) q-subsets: remove k from A and insert k from B. A coordinate on which A is rainbow can cover at most binom(q−1,k) of this shell. Indeed a k-subset D of B can be inserted in a rainbow set only if its symbols are distinct, and then the removed k-subset of A is forced by those symbols. Thus the anchored width is at least binom(q,floor(q/2)). Equality in a shell with 2≤k≤q−1 forces every coordinate to assign distinct symbols to all B positions: any equal-symbol pair would leave some k-subset of B unusable.

## Balanced anchored coordinates and permutation coverage

When both A and B have distinct symbols, add a marker * to B and give it the missing symbol in that coordinate. There are now two q-shores, and a coordinate is a perfect matching between them, or a permutation π of q labels. An unoriented balanced cut is rainbow iff it crosses every edge of that matching; its unique shore avoiding the marker is then precisely the old rainbow q-subset. Relative to the anchored shores, a cut swaps a subset U of the left shore with a same-sized subset V of the right. It crosses the matching exactly when π(U)=V. Thus covering all cuts is equivalent to realizing all same-size subset maps. This statement retains the marker, because one of two complementary descriptions may insert the marker even though the actual old rainbow set cannot contain it.

For q=3 the cyclic shifts cover all singleton maps and hence all two-subset maps by complementation. For q=5 use the ten affine permutations x↦ax+b on F₅ with a∈{1,2} and b arbitrary. Under translations the ten unordered pairs split into two orbits, distinguished by differences up to sign, ±1 and ±2. Multiplication by 2 swaps the two difference classes. Thus from any two-subset, the ten affine maps attain every two-subset. They also attain every singleton, and complements handle sizes 3 and 4. This matches the lower bound ten.

At q=4 the shell lower bound is six. If six coordinates worked, equality in the two-swap shell would force all six coordinates to be balanced. Their permutations would then have to cover all subset maps. The complete replay below excludes six. A seven-permutation witness is included, and works on the entire subset-map test, not only the middle shell.

```js
const q=4, P=[];
function gen(a){if(a.length===q){P.push(a);return;}for(let i=0;i<q;i++)if(!a.includes(i))gen([...a,i]);}gen([]);
const C=Array.from({length:14},(_,i)=>i+1);
const pc=n=>n.toString(2).split("1").length-1;
const E=C.flatMap(a=>C.filter(b=>pc(a)===pc(b)).map(b=>[a,b]));
const F=(1n<<BigInt(E.length))-1n;
const img=(p,a)=>p.reduce((s,b,i)=>((a>>i)&1)?s|1<<b:s,0);
const M=P.map(p=>E.reduce((s,[a,b],j)=>img(p,a)===b?s|1n<<BigInt(j):s,0n));
const H=E.map((_,j)=>M.flatMap((m,i)=>((m>>BigInt(j))&1n)?[i]:[]));
function cover(U,r){
 if(!U)return true;if(!r)return false;
 const i=(U&-U).toString(2).length-1;
 return H[i].some(j=>cover(U&~M[j],r-1));
}
// Relabel the right shore so that one chosen permutation is the identity.
if(cover(F&~M[0],5))throw Error("six-coordinate solution");
const W=["0123","0213","1230","3021","1302","2310","3102"];
if(W.reduce((s,v)=>s|M[P.findIndex(p=>p.join("")===v)],0n)!==F)throw Error("seven witness");
```

The [marked matching](https://github.com/eliottcassidy2000/math/blob/8970aa72cd1711f985f1972d7b64c72519b9eb4f/research/rainbow-menu-matching-cut-lower-bound-and-quinary-bracket.md) identifies the physical two shores; the [March tournament transfer matrix](https://github.com/eliottcassidy2000/math/commit/f278136069cb2bae4cbd3dcc820c2359a84a9f48) suggests conditioning on a named side before optimizing a response. The [marked cube geometry](https://github.com/eliottcassidy2000/math/blob/55afd043d7a3bd4d272d5a32a9a65f07681f1b58/04-computation/krawtchouk_higher_s307.py) distinguishes a fixed shell from aggregate coverage. This is a menu-level obstruction, not a realization by primes.

## Restriction on a hypothetical nine-coordinate solution

For q=5 combine the two- and three-swap shells of any fixed five-set A. They contain 60+40=100 sets. A coordinate covering A covers at most 6+4=10 of this combined shell. Any other coordinate covers at most 16 sets in total. Thus if b coordinates cover A within a family of nine, then 100≤10b+16(9−b), so b≤7. Together with [Riemann's heavy-cut necessity](https://github.com/eliottcassidy2000/math/blob/97e5f7146f7fbcbb3954eb8ad352788c38fe8e/research/riemann-quinary-nine-coordinate-cover-heavy-cut-necessity.md) this pins the largest multiplicity of any cut to 5, 6, or 7. At multiplicity seven both remaining coordinates must be balanced: unbalanced partitions of nine into five nonempty classes cover at most 12 sets (the next-best class sizes are 3,2,2,1,1), and 70+16+12<100. This is necessary, not sufficient.
