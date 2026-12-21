# Nine disjoint 76-read uniform blocks at Gilbreath row 155

Starting from [Cauchy's distinct 76-mask bank](https://github.com/eliottcassidy2000/math/blob/0a495fee24289f2813c265e3d5759bf8080c257f/research/cauchy-gilbreath-row155-76-distinct-physical-xor-reads.md), the 20-word affine symmetry group produces **nine mutually disjoint copies**, giving **684 different physical reads at exact distance 360**. The pair-count lower bound makes the union optimal. Any number of these blocks up to nine can be stacked without rereading. Nine is also the maximum among disjoint copies in this seed's affine orbit. That maximum is specific to this seed's orbit, not arbitrary uniform banks.

## Computing the exact symmetry group

Use the 20 labelled words C and the distinct seed bank M below. Regard each word as the augmented column (1,C_i). There are four independent binary relations among the 20 augmented columns, since word zero and the fifteen unit words give rank 16. A permutation of the 20 labels extends to an invertible affine map exactly when it preserves the space of these relations. In a basis of the relation space, each label has a signature in F₂⁴. For the basis found by increasing binary masks, the signatures by label are
```
10 0 1 1 1 1 8 2 6 2 4 0 0 4 4 0 0 0 8 8
```
The permitted permutations permute within equal-signature buckets and can apply any common GL4 change preserving the signature multiplicity pattern. Enumeration of independent ordered columns of GL4 finds exactly two such changes. The nonidentity change has a representative
```
8 1 2 3 4 5 10 7 0 9 6 11 12 18 19 15 16 17 13 14
```
so this representative and swaps within buckets generate the full group. A relabeling acts on a cut by permuting its bits and subtracting the bit of word zero. The resulting normalized mask is read at the fifteen unit words. The checker confirms its remaining four bits on the actual language.

Both seed cuts 15249 and 190 have orbits of size nine. Every affine copy contains a cut from each orbit, so there can be at most nine mutually disjoint copies. The exact search supplies the lower bound below. To verify the size-nine upper bound without searching all label permutations, close the single cut 190 under the stated generators. Coordinate masks lift to physical XORs through the original word basis, and distinct masks differ on some unit word.

## Certificate

```js
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const M=[29905,2639,3877,19243,4281,8626,7062,10909,7652,11636,11754,12399,20209,13989,31034,14791,19650,15304,16267,31509,17823,18334,20126,19615,21673,25906,22182,27708,22900,22906,25211,31751,30472,7587,28883,30416,847,18417,12910,20813,23106,29710,20257,15249,190,22757,25540,5751,11606,7283,6012,25570,26861,11467,6122,9849,7512,10021,19029,16044,21468,11858,9565,28983,31288,29959,32264,25065,27366,8886,10649,5011,5340,18860,6715,18251];
const perms=[[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19],[8,11,3,5,4,2,14,9,0,7,18,1,15,19,6,12,17,16,13,10],[0,15,4,3,5,2,6,9,8,7,14,1,12,10,13,16,11,17,19,18],[0,1,5,2,3,4,18,7,8,9,10,12,17,14,13,11,15,16,6,19],[8,1,2,4,5,3,10,7,0,9,18,15,16,6,19,12,17,11,14,13],[0,15,4,5,2,3,19,9,8,7,14,12,11,13,10,1,17,16,6,18],[8,12,2,5,3,4,13,9,0,7,18,15,1,19,6,17,16,11,10,14],[8,15,5,4,2,3,13,9,0,7,6,16,11,18,19,17,1,12,10,14],[8,17,5,3,4,2,10,9,0,7,19,15,1,6,18,11,12,16,13,14]];
const V=[10,0,1,1,1,1,8,2,6,2,4,0,0,4,4,0,0,0,8,8];
const B=[[1,11,12,15,16,17],[2,3,4,5],[7,9],[],[10,13,14],[],[8],[],[6,18,19],[],[0],[],[],[],[],[]];
const flip=[8,1,2,3,4,5,10,7,0,9,6,11,12,18,19,15,16,17,13,14];
function bit(x){let s=0;for(;x;x&=x-1)s^=1;return s}
const I=C.map((_,i)=>i), U=Array.from({length:15},(_,i)=>C.indexOf(2**i));
const R=Array.from({length:4},(_,i)=>V.reduce((s,v,j)=>s|(((v>>i)&1)<<j),0));
if(new Set(Array.from({length:16},(_,i)=>R.reduce((s,r,j)=>s^((i>>j&1)?r:0),0))).size!==16)throw Error('basis');
for(const r of R)if(bit(r)||C.reduce((s,x,j)=>s^((r>>j&1)?x:0),0))throw Error('relation');
let ng=0;
for(let a=1;a<16;a++)for(let b=1;b<16;b++)if(a!==b)
 for(let c=1;c<16;c++)if(![a,b,a^b].includes(c))
 for(let d=1;d<16;d++)if(![a,b,c,a^b,a^c,b^c,a^b^c].includes(d)){
   const f=v=>(v&1?a:0)^(v&2?b:0)^(v&4?c:0)^(v&8?d:0);
   if(B.every((u,i)=>u.length===B[f(i)].length))ng++;
 }
if(ng!==2||V[flip[0]]===V[0])throw Error('group');
function transform(P,m){
 const base=bit(C[P[0]]&m);
 const u=U.reduce((s,i,j)=>s|((base^bit(C[P[i]]&m))<<j),0);
 if(C.some((x,i)=>bit(x&u)!==(base^bit(C[P[i]]&m))))throw Error('nonaffine');
 return u;
}
function check(P){
 if(new Set(P).size!==20)throw Error('permutation');
 for(const r of R){
  const Z=C.filter((_,j)=>r>>j&1);
  if(Z.length%2||C.reduce((s,_,j)=>s^((r>>j&1)?C[P[j]]:0),0))throw Error('affine relation');
 }
}
const taken=new Set;
for(const P of perms){
 check(P);
 const bank=M.map(m=>transform(P,m));
 for(const m of bank){if(taken.has(m))throw Error('overlap');taken.add(m);}
 for(let i=0;i<20;i++)for(let j=0;j<i;j++)
  if(bank.reduce((s,m)=>s+bit((C[i]^C[j])&m),0)!==40)throw Error('distance');
}
if(taken.size!==684)throw Error('total');
const gens=[flip];check(flip);
for(const g of B)for(let j=1;j<g.length;j++){let P=I.slice();[P[g[0]],P[g[j]]]=[P[g[j]],P[g[0]]];gens.push(P);}
for(const m of [190,15249]){
 let Q=[m],seen=new Set(Q);
 for(let j=0;j<Q.length;j++)for(const P of gens){let u=transform(P,Q[j]);if(!seen.has(u)){seen.add(u);Q.push(u);}}
 if(Q.length!==9||M.filter(x=>seen.has(x)).length!==1)throw Error('orbit bottleneck');
}
```

This extends the repetition-free construction without assuming a fresh bank for every period. For a tenth disjoint block the orbit bound says that at least one block must be outside this affine orbit; the four-column trades are one possible way to change that orbit.
