# The full fourteenth-bit Mondrian residual quotient: two uniform affine flats

[Ramanujan independently identified the same eight-tile mask, its filtered cycles and minimality](https://github.com/eliottcassidy2000/math/blob/3b610fbb82b437f6f364c52d74f2e40b80babb18/research/ramanujan-mondrian-24-mod4-certification-by-lift-depth.md#eight-tile-certificate-for-the-fourteenth-bit-veto) during this pass. The new comparison here is the **whole** quotient on both report words: the two disjoint 7-dimensional flats, every class with fiber size 32, and their two defining equations. The cycle derivation below records the independent check.

For the published parity and valuation word of the fixed 24-tile contact diagram, the [remaining incorrect mod-four report](https://github.com/eliottcassidy2000/math/blob/58e0ed23550d98ae4a0331270537fa30ad297eca/research/ramanujan-mondrian-24-mod4-certification-by-lift-depth.md) differs on U={11,12,14,18}. At the next lift from mod 8192 to mod 16384 it always has odd residual on
```
S={1,2,3,4,5,20,23,24}.
```
The genuine mod-four report always has even residual on S. The residual is invisible to every next-bit contact-coordinate move. S is the **unique shortest uniform linear veto**, at eight tile equations; the only other one is its complement of size sixteen. The qualifier means a binary linear sum invariant under all next-bit moves and nonzero for every state of U; smaller nonuniform or nonlinear certificates are not excluded.

## Why the sum is invariant

Use the [maximum spanning tree lattice and its bit-lifting replay](https://github.com/eliottcassidy2000/math/blob/ed5f8db69c445177c769f20e667659db3e3468c1/research/mondrian-24-eleventh-bit-eight-tile-obstruction.md). For one axis and valuation level k, join the terminals and contract the edges of higher valuation. The parity of a normalized next-bit edge increment at a level-k edge is a potential difference on this quotient. Thus an even-degree subgraph has invariant sum. The same filtered-cycle principle [explained the eleventh-bit witness](https://github.com/eliottcassidy2000/math/blob/4c942afd9ed5833f5ced034c7524e7048f5bb862/research/mondrian-24-eight-tile-witness-filtered-cycles.md). Here S has the following components:
```
width  level 7   parallel pair 4,5
width  level 8   triangles 1,2,3 and 23,20,24 after joining the terminals
height level 0   six parallel edges 1,2,3,20,23,24
height level 1   parallel pair 4,5
```
Consequently S annihilates the normalized area next-bit map, which adds the two side-bit moves (both lower units are odd). Note that S is disjoint from U: it is an obstruction on the contact equations, not a read of the four reported positions which visibly disagree.

## The full residual quotient

At modulus 8192 the normalized products obey x_i y_i≡17325 mod 32. Record R_i=(x_i y_i−17325)/32 mod 2. Let B be the image of allowed next-bit moves. It has rank 15 in the 24-tile space. At this depth both mod-four report words have 4096 normalized states in the tree-coordinate replay. For each word, their residuals in F2^24/B form an **entire affine seven-dimensional flat**, uniformly 32 states per residual. Write J for the all-tile mask and S for the eight-tile mask. The two flats are exactly
```
correct word: (J·R,S·R)=(0,0)
rival U:      (J·R,S·R)=(0,1).
```
The replay verifies rank, the two independent equations and 128 distinct classes in each allowed flat, so all classes of each flat occur. The only uniform linear vetoes of the wrong word are S and S+J, because all uniform linear forms on that flat are spanned by its two defining characters and must take value one. The right word has exactly 32 normalized states with zero residual class. This explains which bit dies without confusing the mod-four tile projection with coordinate uniqueness. The graph part is structural; the constant residual values and flat occupation are verified by the finite replay.

## Exact replay patch

Use the code in the pinned maximum-tree replay above. Immediately after its declaration of `const units=17325;` add `const cert={good:[],bad:[],cols:[]};`. Immediately after the declaration of `const rival=v[7]===0;` insert `if(!rival)cert.cols=cols.map(z=>syn(...z));`. Inside the bit loop just before `const [r,x0]=step(s,0);`, insert:
```js
if(!rival&&k===4){
 let m=0;
 for(let i=0;i<24;i++){
  const a=x[i]*2**v[i]-(V[i][1]-V[i][0]),
        b=y[i]*2**(8-v[i])-(H[i][1]-H[i][0])/2;
  if((a&3)||(b&3)) m|=1<<i;
 }
 if(m!==0&&m!==142336)throw Error("unexpected word");
 cert[m?"bad":"good"].push(s);
}
```
Replace `return vals.map(go);` by `vals.map(go); return cert;`, remove the old final counts assertion, and after `const T=run();` use:
```js
const par=x=>{let a=0;for(;x;x&=x-1)a^=1;return a;};
const J=(1<<24)-1,S=13107231,B=new Map();
if(T.cols.some(x=>par(x&S)||par(x&J)))throw Error("not invariant");
for(let x of T.cols)while(x){
 const k=x&-x;if(B.has(k))x^=B.get(k);else{B.set(k,x);break;}
}
if(B.size!==15)throw Error("rank");
function rem(x){let a=0;while(x){
 const k=x&-x;if(B.has(k))x^=B.get(k);else{x^=k;a^=k;}
}return a;}
for(const [word,target] of [[T.good,0],[T.bad,1]]){
 const F=new Map();
 for(const x of word){
  if(par(x&J)!==0||par(x&S)!==target)throw Error("wrong invariant");
  const y=rem(x);F.set(y,(F.get(y)||0)+1);
 }
 if(word.length!==4096||F.size!==128||[...F.values()].some(n=>n!==32))
  throw Error("wrong residual flat");
}
```
These are properties of the particular fixed contact equations and their valuation word, not an assertion about all 24-piece diagrams, existence of square tilings, or ordinary geometry of the modular rivals.

## Why 32: a common five-dimensional direction from the final kernel

Each report word has 16 compatible parents one precision earlier in the tree replay. The 256 lifts of each such parent remain consecutive in the output of the kernel loop, and the mod-four word is unchanged in the loop. The resulting quotient residual is **affine in the eight kernel-choice bits**. To see this, write the integral side update as a particular update plus 16 times a sum of signed kernel-column combinations. The signs are fixed by particular solution bits. Passing from XOR to the integer sum introduces 32 times an integral column combination, which contributes zero in the next-bit quotient. Expanding the product and dividing by 32 leaves an affine term: the cross product of the two 16-multiples has a factor 256, and so is zero after division modulo 2. Each kernel direction has even product derivative because it preserves the lower area bit. Thus for each parent it suffices to check its base and eight single-generator changes, not all 256 descendants.

With the row reduction used above, the common direction has the five pivot masks `4608,2101824,2101248,1310720,8388624`. It is the same for all 32 parents across both words. Modulo that direction, the correct word's parents have four residual addresses `0,2228224,1179648,3145728`, four parents at each. The wrong word's are `11665408,9437184,10485760,8519680`, likewise four at each. Each individual parent has 2^(8−5)=8 children per syndrome in its five-dimensional flat, and four parents contribute to each flat. This gives 8×4=32 without treating the 4,096 residuals as unrelated data. The listed masks depend on the fixed basis conventions, unlike rank, the four flats, and their fiber sizes. To reproduce, split each cert list into 256-child blocks; reduce the entry at index 0 and the entries at indices 1,2,4,…,128 by B. Span the eight differences from index zero, and reduce each block's index-zero representative a second time by this common direction.
