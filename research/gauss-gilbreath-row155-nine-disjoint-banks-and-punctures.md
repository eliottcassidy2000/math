# Row 155: nine disjoint minimum-period banks

[Kaczynski's 76-read bank](https://github.com/eliottcassidy2000/math/blob/093e4a558ae30041fb5c7ab8b9cc1a9090c1ae0b/research/gilbreath-row155-uniform-period-40-exact-76-physical-reads.md) gives a distance-40 extension. [Cauchy's traded bank](https://github.com/eliottcassidy2000/math/blob/0a495fee24289f2813c265e3d5759bf8080c257f/research/cauchy-gilbreath-row155-76-distinct-physical-xor-reads.md) makes its reads distinct. We can now stack **nine pairwise disjoint copies** of the latter. This gives 684 different effective reads at distance 360. Distinct means different output functions on the actual 20 words, not merely different packed masks.

## Construction and sharp bound within the archive symmetry group

Use the row classes A=[2,3,4,5], B=[7,9], X=[8], Y=[0], L=[10,13,14], R=[6,18,19], F=[1,11,12,15,16,17], with zero-based word labels. The signed cut action allows permutation within each class and simultaneous exchange X↔Y and L↔R. Normalize each cut at word 0. To transport one read, use its values on the fifteen unit words to reconstruct the new mask and check the twenty words. This keeps the four source XOR constraints, not just the Gram matrix.

The permutations below give nine disjoint copies. The action preserves balance and all distances; exact replay also verifies them directly. There cannot be a tenth *among translates of this bank by this group*: every copy uses one cut whose class counts, up to the simultaneous exchange and global complement, are (0,0,0,0,2,2,6). There are only 3 choices for each of the omitted L and R labels, hence 9 members of that orbit, all normalized at word 0. The source bank contains exactly one (it is enough for the upper bound that it contains at least one). This upper bound is not claimed for other bank templates or other symmetry actions.

## Puncturing the repetition-free blocks

[Weil's puncturing result](https://github.com/eliottcassidy2000/math/blob/a85cdee935525096fc4e2d30311119b5bd4cd518/research/weil-gilbreath-row155-fundamental-40-period-and-punctures.md) makes distances 37–40 exact with repetition allowed. The tests below attain the same bounds in the distinct bank. Delete masks:
- distance 37: 16267, 31509, 17823, 20126;
- distance 38: 11636, 22906, 29710;
- distance 39: 29905;
- distance 40: none.

The result is an exact no-repeat optimum for distances 37+40j, 38+40j, 39+40j, 40+40j with 0≤j≤8: lengths 72+76j, 73+76j, 75+76j, 76+76j, respectively. Concatenate one punctured copy and j intact disjoint copies. For the lower bound, each read separates at most 100 pairs out of 190; at odd target distance at least 90 pairs have equal codeword parity and require one further unit of distance. These bounds apply even to arbitrary fixed binary reads. In particular the largest certified odd case corrects 179 lies with 683 distinct reads on this finite language.

The useful merger is the same as in the tournament named-carry work: an invariant read can have many named realizations, but overlap is constrained by a much smaller marked orbit. Here that orbit gives both the usable multiplicity and a sharp obstruction within the chosen template. This remains a finite row certificate, not a claim of prime renewal.

```js
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400], B=[29905,2639,3877,19243,4281,8626,7062,10909,7652,11636,11754,12399,20209,13989,31034,14791,19650,15304,16267,31509,17823,18334,20126,19615,21673,25906,22182,27708,22900,22906,25211,31751,30472,7587,28883,30416,847,18417,12910,20813,23106,29710,20257,15249,190,22757,25540,5751,11606,7283,6012,25570,26861,11467,6122,9849,7512,10021,19029,16044,21468,11858,9565,28983,31288,29959,32264,25065,27366,8886,10649,5011,5340,18860,6715,18251];
const P=[[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19],[0,15,5,2,3,4,19,9,8,7,10,1,17,14,13,12,16,11,18,6],[8,15,2,3,4,5,13,7,0,9,19,17,12,6,18,11,16,1,10,14],[0,17,5,4,2,3,6,9,8,7,13,15,12,10,14,1,11,16,19,18],[0,17,4,2,5,3,19,9,8,7,14,16,12,13,10,1,11,15,6,18],[8,15,2,4,3,5,13,7,0,9,19,12,11,18,6,16,17,1,14,10],[8,16,5,3,4,2,10,9,0,7,18,11,1,19,6,15,17,12,13,14],[0,16,2,5,4,3,6,9,8,7,10,17,15,14,13,12,11,1,19,18],[8,11,5,4,2,3,13,7,0,9,18,17,12,6,19,15,16,1,14,10]];
const par=x=>{let z=0;while(x){x&=x-1;z^=1;}return z;};
const unit=Array.from({length:15},(_,i)=>C.indexOf(1<<i));
const diff=C.flatMap((x,i)=>C.slice(0,i).map(y=>x^y));
const used=new Set();
for(const pi of P){
 if(new Set(pi).size!==20)throw Error("permutation");
 const G=B.map(m=>{
  const z=par(C[pi[0]]&m);
  const u=unit.reduce((s,j,i)=>s|((z^par(C[pi[j]]&m))<<i),0);
  if(used.has(u))throw Error("collision"); used.add(u);
  if(C.some((x,j)=>par(x&u)!==(par(C[pi[j]]&m)^z)))throw Error("not physical");
  if(C.reduce((s,x)=>s+par(x&u),0)!==10)throw Error("not balanced");
  return u;
 });
 if(diff.some(x=>G.reduce((s,m)=>s+par(m&x),0)!==40))throw Error("distance");
}
if(used.size!==684)throw Error("cardinality");
for(const [D,d] of [[[16267,31509,17823,20126],37],[[11636,22906,29710],38],[[29905],39],[[],40]]){
 if(D.some(m=>!B.includes(m)))throw Error("missing read");
 if(diff.some(x=>40-D.reduce((s,m)=>s+par(x&m),0)<d))throw Error("puncture");
}
```
