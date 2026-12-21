# All optimal minimum-later Gilbreath Gray banks are dyadic combs

This extends [Hadamard's all-width Gray construction](https://github.com/eliottcassidy2000/math/blob/6100b49fff1bb96a4c081a7c370593ca7b806dd7/research/hadamard-gilbreath-gray-phase-lie-erasure.md), [Neményi's two bases at h=8](https://github.com/eliottcassidy2000/math/blob/e90d4b1e36c78769177a62552e705c06f47db194/research/nemenyi-gilbreath-depth25-twelve-read-erasure-repair.md), [Euler's h−3 one-lie depth](https://github.com/eliottcassidy2000/math/blob/c2b96dbd163d132962f9a3efed35c3e6a03d155b/research/euler-gilbreath-optimal-uniform-dyadic-parity-depth.md), and [Parmenides's two-row lie/erasure result](https://github.com/eliottcassidy2000/abstract-structures/blob/04ff3a21e174462dc86b5f3395167149547902da/concepts/marked-path-jet-comparison/gilbreath-two-row-one-lie-one-erasure-seven-eight.md).

Let h=2^k, k>=2. The state is the even-parity h-phase word. Reports may be base phase cells or single physical later Pascal cells. One wrong reported bit and one announced erasure demand distance >=4 for fixed banks. The known optimal total number of reports is h+k+1 (fixed or adaptive). We show that every fixed bank of that total length requires **at least k+1 later reports**. If the later budget is exactly k+1, every base phase must be read once. Every such optimal bank, modulo complements/order/duplicate physical locations, arises from a binary residue comb. There are exactly h/4 distinct check sets. Each necessarily reaches relative depth h−2. These statements concern the full phase fibre; actual-prime realizability is known at h=4 and 8 in this seminar's fixtures, not asserted for all h.

## Sharp later budget and forced systematicity
Write p for the number of later reports, c_i for the number of base reads of phase i, and a_i in the p-cube for the vector of later checks of that phase. Every two-phase flip requires
c_i+c_j+dist(a_i,a_j)>=4.
Let z=count(c_i=0) and s=count(c_i=1). The total of h+k+1-p base reports is at least 2(h-z-s)+s, so s>=h-k-1+p-2z. Singleton addresses form an independent set in the cube. Zero-read addresses are pairwise distance >=4, and any singleton address is distance >=3 from every zero-read address.

For p>=2, pair all cube vertices along coordinate 1. The radius-one ball of a zero address touches exactly p such edges; no singleton can occupy either endpoint of one of them. Two distinct zero balls cannot touch the same matched edge, because that would make their centers at distance <=3. Thus s+p z<=2^(p-1). Combining gives
h-k-1+p+(p-2)z<=2^(p-1).
For 2<=p<=k, impossible: h-k-1+p > 2^(p-1), as follows from h=2^k and monotonicity of 2^(p-1)-p on p>=2. For p=0,1, if a zero exists all other c_i>=4-p; if no zero, at most one singleton and total base cost >=2h-1 (if p=0, either all c_i>=2 or a singleton forces all others >=3). Each contradicts budget h+k+1-p for k>=2. Hence p>=k+1. At p=k+1, the combined bound is h+(k-1)z<=h, so z=0. Exactly h base reports then force c_i=1 for every i. This lower bound allows even arbitrary linear later probes; it does not rely on Pascal availability.

## Complete classification at the minimum
The h addresses in the (k+1)-cube are distinct and pairwise distance >=2. They are an independent half of the cube. Degree counting shows the complementary half is independent too, so connectivity forces the two parity classes. In particular each later check has support h/2, and the unique dependence among check rows modulo constant functions is their full XOR. The latter follows because the affine span of the parity class has dimension k.

By Lucas, a balanced later mask on the h-cycle has relative depth d=h−1−2^j for exactly one 0<=j<=k−1. Its shifted support is (up to complement) the square wave of bit j, shifted by a mod 2^j. Its cyclic derivative f(x) XOR f(x−1) is the cylinder x≡a mod 2^j. Thus all balanced check types are the h−1 nodes of the complete binary residue tree; the derivative is injective modulo constants. The unique full XOR relation becomes the condition that the selected cylinder indicators XOR to zero, with no proper nonempty subrelation.

The selected cylinders are laminar. If they had multiple maximal cylinders, the XOR on each maximal cylinder would be a proper subrelation. Thus there is just one maximal cylinder. Adjacent phases have different addresses, so some selected derivative is nonzero at every x, forcing the maximal cylinder to be the whole root (j=0). Each maximal proper selected cylinder B cancels the root on its own support, and any strictly nested selected descendants inside it would themselves have XOR zero, forbidden by minimality. Consequently the k proper selected cylinders are disjoint and partition the root. They are the leaves of a full binary subtree.

The phase pair x,x+h/2 must be distinguishable, so some selected square wave has period h (j=k−1). The subtree has k leaves and depth k−1. Every full binary tree with k leaves and a branch of length k−1 must be a comb: each level on that branch has exactly one opposite leaf (otherwise there would be more than k leaves). Conversely any residue comb has a selected mask at each j, so for x!=y with v2(x−y)=j their bit-j square wave differs because its period is 2^(j+1) and its half-period shift complements it. Its selected cylinders XOR to zero and the h addresses are distinct; distance-four recovery follows. The h/4 comb choices come from the two choices of continuing child at levels 1,...,k−2. No choices at the last sibling pair, which are both selected.

The unavoidable root corresponds to relative depth h−2. All these masks have representative physical positions a in [0,2^j−1], with a+d<=h−2, so a lane of length h suffices. Classification is for minimum later budget; it does not exclude other optimum banks with extra later probes.

## Exact finite check
```js

function census(k){
 let h=2**k,all=(1n<<BigInt(h))-1n,pool=[];
 for(let j=0;j<k;j++)for(let a=0;a<2**j;a++){let mask=0n;for(let i=0;i<h;i++)if(((i-a+(h<<1))>>j&1)===0)mask|=1n<<BigInt(i);pool.push({j,a,mask});}
 let hit=[];
 function search(start,B,xor){
  if(B.length===k+1){
   if(xor!==0n&&xor!==all)return;
   let seen=new Set();for(let i=0;i<h;i++){let z=0;for(let t=0;t<B.length;t++)if(B[t].mask>>BigInt(i)&1n)z|=1<<t;seen.add(z);}
   if(seen.size===h)hit.push(B.map(x=>[x.j,x.a]));return;
  }
  for(let i=start;i<=pool.length-(k+1-B.length);i++)search(i+1,[...B,pool[i]],xor^pool[i].mask)
 }
 search(0,[],0n);return {k,h,count:hit.length,hit};
}

console.log([2,3,4,5].map(census));
```
The distinct check class counts at h=4,8,16,32 are 1,2,4,8.

## Mechanism dictionary
The residue comb is a literal binary Ferrers staircase, not a visual analogy: one branch extends and its sibling becomes a completed leaf. The derivative map is an exact readout of the cut edges, like the four-coordinate [tournament seam](https://github.com/eliottcassidy2000/math/blob/50db3ff98eb2037cfcead2a5cf2f11c4d83d9932/research/shannon-chan-pak-four-state-internal-reversal-gap-through-r9.md) where parity alone loses three directions. The maximal cylinder and leaf packing are a discrete Vitali-like disjoint partition; the maximal root plus leaves is the sole circuit of the cylinder-incidence system. This also identifies the carried overlap relation independently of parenthesization (Mac Lane gluing), and the phase rotation acts on the comb banks. The theorem is strictly about parity reports, not prime magnitudes or Gilbreath's leading wall.
