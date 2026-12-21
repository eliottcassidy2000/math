# Nine disjoint 76-read Gilbreath banks from two Walsh trades

The [76-cut row155 construction](https://github.com/eliottcassidy2000/math/blob/093e4a558ae30041fb5c7ab8b9cc1a9090c1ae0b/research/gilbreath-row155-uniform-period-40-exact-76-physical-reads.md) attains pair distance 40 on the actual twenty-word language, but repeats masks 3877 and 19243. Both repeats can be removed at the same optimal cost, also obtained independently by [Cauchy's four-column trade](https://github.com/eliottcassidy2000/math/blob/0a495fee24289f2813c265e3d5759bf8080c257f/research/cauchy-gilbreath-row155-76-distinct-physical-xor-reads.md). In fact there are **nine pairwise disjoint versions**, so 684 different physical XORs, with every pair of codewords at distance 360. There is no rereading, either within a block or between the nine blocks.

## Local tensor trade

Write a cut as a sign column, with word 0 normalized to +1. Four masks with XOR zero have pointwise product +1. Negate the first column and apply the normalized 4-by-4 Walsh matrix on the right. At every row the four entries before this multiplication have odd negative parity. Their inner product with each sign row of the Walsh matrix is therefore +2 or -2; the transformed entries are signs. Normalize the new columns at word 0. Orthogonality preserves the entire row Gram matrix, hence every pair distance, and the columns remain balanced because the old columns were balanced. *Physicality must still be checked*: a transformed sign column need not lie in the allowed linear space of cuts. Check this using the 15-bit evaluation table.

The two trades below give the outputs in Walsh-column order, with rows of the unnormalized Walsh matrix (+,+,+,+), (+,-,+,-), (+,+,-,-), (+,-,-,+). The second uses an output of the first.
```
9559 11636 25063 27076  ->  27108 11604 25031 9591
3877 11754 19243 27108  ->  27114 11748 19237 3883
```
The second trade takes exactly one copy of each repeated mask. Each new mask is distinct from the retained ones. The packed-bit physical conversion uses the original 76 (coordinate mask, physical mask) pairs as a GF(2) linear table. Gaussian elimination gives rank 14; every mask below reduces to zero using these pivots, so the same elimination on the physical side supplies a packed XOR mask. This also certifies physical realizability without using an arbitrary nonlinear read.

## Nine disjoint copies and the no-reread optimum

Apply permutations of the circuit-preserving word classes of the [original row155 orbit construction](https://github.com/eliottcassidy2000/math/blob/8d5533c1e766c16aa4c079b907314ca8111f49f9/research/gilbreath-row155-all-lies-uniform-cut-period.md). Normalize each permuted evaluation at word 0 and invert the evaluation table. Every resulting mask is physical and all 684 are distinct. This is an explicit existence certificate, not a claim of maximum possible packing over arbitrary banks.

For k=1,...,9, take the first k blocks and delete any one read. The remaining 76k-1 reads have minimum distance 40k-1 (at least one pair was separated by the deleted balanced cut). Hence they correct 20k-1 wrong reported bits. This is optimal even allowing repeats: for odd distance d, at least 90 of the 190 pairs have the same weight parity and must have distance at least d+1, while each read separates at most 100 pairs. Thus at d=40k-1 the minimum is at least ceil((190d+90)/100)=76k-1. In particular **179 wrong reports require exactly 683 reads, with no repeated mask**. The first block contains the zero-XOR triple (7626,11604,12446). As in [Weil's puncture argument](https://github.com/eliottcassidy2000/math/blob/a85cdee935525096fc4e2d30311119b5bd4cd518/research/weil-gilbreath-row155-fundamental-40-period-and-punctures.md), every pair loses zero or two distances upon deleting the triple. Delete one more mask for distance at least 40k-3. Pair count for even distances and the parity correction for odd distances give the same lower bounds: 76k-3 and 76k-4 at distances 40k-2 and 40k-3, respectively, for the same nine values of k. This is a fixed bank on the actual finite language; no infinite Gilbreath or prime-renewal assertion is made.

## Replay

Here P lists images of word indices, not inverse images. The masks in M are the post-trade coordinate masks; XOR the corresponding original packed masks by elimination as above when physical coordinates are needed.

```js
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const M=[847,2639,2993,3877,3883,4281,4790,5501,5723,6008,6553,7062,7287,7626,7652,7794,8626,9107,9591,9963,10076,10428,10909,11347,11604,11748,11864,12399,12446,12910,13989,14248,14791,15304,15527,16267,17454,17823,17868,18334,18417,19237,19243,19615,19650,20126,20209,20947,21221,21318,21673,22182,22601,22900,22906,23260,25031,25173,25211,25580,25906,26851,27114,27368,27708,28989,29905,29961,30416,30466,31034,31282,31509,31757,32262,32513];
const P=[[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19],[0,12,5,2,3,4,18,7,8,9,10,17,16,14,13,1,15,11,19,6],[8,12,2,5,3,4,13,7,0,9,19,15,1,6,18,16,11,17,10,14],[0,17,4,3,5,2,6,7,8,9,13,1,16,14,10,12,15,11,18,19],[8,12,5,3,4,2,13,9,0,7,18,15,16,6,19,11,17,1,14,10],[0,12,4,2,3,5,19,7,8,9,14,15,16,13,10,11,17,1,18,6],[0,12,2,3,4,5,19,9,8,7,10,11,1,14,13,16,15,17,6,18],[0,15,3,5,4,2,6,7,8,9,14,16,1,10,13,11,17,12,18,19],[8,11,5,2,3,4,14,9,0,7,18,1,17,19,6,15,12,16,13,10]];
function bit(x){let a=0;while(x){x&=x-1;a^=1}return a}
const cut = m => C.reduce((s,x,i)=>s+(bit(x&m)<<i),0);
const inv = new Map(Array.from({length:32768},(_,m)=>[cut(m),m]));
const all = new Set();
for(const p of P){
  const b=M.map(m=>{
    let v=C.reduce((s,x,i)=>s+(bit(x&m)<<p[i]),0);
    if(v&1)v^=(1<<20)-1;
    if(!inv.has(v))throw Error("not physical");
    return inv.get(v);
  });
  for(const m of b){
    if(all.has(m))throw Error("duplicate");
    all.add(m);
    if(C.reduce((s,x)=>s+bit(x&m),0)!==10)throw Error("unbalanced");
  }
  for(let i=0;i<20;i++)for(let j=0;j<i;j++)
    if(b.reduce((s,m)=>s+bit((C[i]^C[j])&m),0)!==40)throw Error("wrong distance");
}
if(all.size!==684)throw Error("wrong size");
```
