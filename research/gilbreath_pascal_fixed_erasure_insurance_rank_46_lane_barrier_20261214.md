# The fixed extension barrier for the 35-lane witness is at least 46

The [two-per-added-lane bound](https://github.com/eliottcassidy2000/math/blob/006be071391ceb27421e0d01dfbda5f281df0b54/research/gilbreath_pascal_single_erasure_56_lanes_and_43_extension_barrier_20261214.md) gives 43 lanes for a chart that retains all 35 old addresses. For a **fixed** enlargement protecting both critical deletions, refine it to **46 lanes** by making the two possible erasure fibers pay against the same rank total.

## Rank discount for buckets that are already odd

Use the [meet-closed bucket model](https://github.com/eliottcassidy2000/math/blob/05b7b6b1b66a4b1ff7fdd3641fbe41b07d515261/research/gilbreath_pascal_information_equality_meet_closed_buckets_20261214.md). Fix a possible old bucket parity vector of weight w consistent with the unerased old reads. Let t new raw reads induce a surjective map from the old kernel to F_2^t, by row independence. In each nonzero bucket choose a representative cell and use the star of swaps pairing that cell with each other cell of its bucket. Add singleton generators for any zero-trace cells. These generate the old kernel. Let r be the rank of the signatures of just the stars in the old **odd** buckets. Select r of those generators with independent images and complete to a basis of t using other generators.

Start with the representative cell occupied in every odd bucket and no other occupied cells. Given the new observed bits, solve on the chosen basis. If m star swaps from the odd-bucket basis are used in one bucket, they turn on m distinct alternatives, and turn off its original cell exactly when m is odd. Thus their increase above the old cost is at most m. Apply these selected odd-bucket moves first; each of the other t−r moves adds at most two. This yields an exact compatible completion of weight at most
`w + r + 2(t−r) = w + 2t − r.`
The exact bound is per transcript and holds for all new observed bits. It does not claim that the r inexpensive directions are literally paid driver locations.

## Charge the two deletions together

For the 35-lane witness, the old 19-weight fiber after deleting 40 has as its even buckets the support of the inverse-zeta column at 40. The same holds for 248. Those two supports have size 16 and are disjoint: their XOR has weight 32, as shown by the old two-deletion fiber of weight three. Therefore every one of the 35 buckets is odd in at least one of the two 19-weight fibers. There is no zero-trace bucket since the full address 511 was read. Thus for **any one common set of t new reads**, the two cheap subspaces together span the whole new signature space. Their ranks satisfy r_40+r_248 >= t. At least one deletion has r>=ceil(t/2), and its floor with the fixed enlargement is at most
`19 + 2t − ceil(t/2) = 19 + floor(3t/2).`
At t=10 this is 34. Hence at least eleven additions, and **46 total lanes**, are necessary for that type of single-erasure protection. This does not prove sufficiency, does not bind a wholly redesigned layout, and does not improve the eight-addition lower bound for an adaptive repair whose indices may be chosen *after* the erased address is known. Whereas the universal lower bound is 37 and the known redesigned upper bound is 56, a fixed augmentation of this particular bank faces the separate 46 obstruction.

More generally, if every bucket generates signatures and the odd families from s low-weight erasure witnesses cover all buckets, the same argument gives a loss discount of at least ceil(t/s) for one of them. Any rank common to two odd families can sharpen the inequality further.

## Replay

The replay verifies coverage and the rank identity on actual addresses. The extra set here is the set difference between Hadamard's separate 56-lane bank and the original 35; it has size 23, and is only a rank fixture, not a certificate for either 46 or an optimal extension.

```js
const old=[40,41,42,56,57,58,104,106,120,122,168,170,184,185,186,187,248,249,250,251,252,253,254,255,296,312,313,504,505,506,507,508,509,510,511], all=[0,2,8,9,10,24,26,28,30,32,34,40,41,42,56,57,58,72,73,74,104,106,120,122,168,170,184,185,186,187,232,248,249,250,251,252,253,254,255,264,265,280,282,284,286,296,312,313,328,329,504,505,507,508,509,511];
const buckets=old.map(()=>[]);
for(let u=0;u<512;u++){
 const q=old.filter(a=>(a&u)===u);
 if(!q.length)throw Error("zero bucket");
 buckets[old.indexOf(q.reduce((a,b)=>a&b))].push(u);
}
function odd(e){
 const f=old.map(a=>+(a===e));
 for(let i=0;i<old.length;i++)for(let j=0;j<i;j++)if((old[i]&old[j])===old[j])f[i]^=f[j];
 return f.map(x=>!x);
}
const x=odd(40),y=odd(248);
if(!x.every((a,i)=>a||y[i]))throw Error("union");
const add=all.filter(u=>!old.includes(u));
function rd(u,A){return A.reduce((b,a,i)=>((a&u)===u)?b^(1n<<BigInt(i)):b,0n);}
function rank(A,a){
 const rows=new Map();
 for(let i=0;i<old.length;i++)if(a[i]){
   const [t,...L]=buckets[i];
   for(const u of L){let x=rd(u,A)^rd(t,A);while(x){const b=x&-x;if(rows.has(b))x^=rows.get(b);else{rows.set(b,x);break;}}}
 }
 return rows.size;
}
const stats={old:old.length,add:add.length,r40:rank(add,x),r248:rank(add,y),common:rank(add,x.map((a,i)=>a&&y[i])),union:rank(add,x.map((a,i)=>a||y[i]))};
if(stats.union!==add.length)throw Error("rank");
console.log(stats);

```
