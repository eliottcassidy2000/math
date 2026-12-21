# Row-155: the minimum uniform period needs no repeated XOR

On the [20-word indexed language and 76-read certificate](https://github.com/eliottcassidy2000/math/blob/093e4a558ae30041fb5c7ab8b9cc1a9090c1ae0b/research/gilbreath-row155-uniform-period-40-exact-76-physical-reads.md), all 76 masks can be **distinct**, still balanced 10|10 and still separating every pair exactly 40 times. The old list repeated masks 3877 and 19243. The same lower bound applies without repetition. This is for one uniform block, not a claim that blocks can be stacked indefinitely without repeats, or a proof of infinite prime renewal.

## Four-column trade

Write the query outputs on the word labels as sign columns. Select four masks a,b,c,d with a XOR b XOR c XOR d = 0. Thus every row of the four-column sign matrix has even negative parity. One may negate an even number of columns first so that the chosen equality-pattern class becomes the rows with all signs equal. Precisely: prescribe the two bits a XOR b and a XOR c, and set the sign of d by even parity. Act on those four columns by the orthogonal reflection I - J/2 (J is the four-by-four all-ones matrix). A row with two signs of either kind has sum zero and stays fixed. A row with all signs equal flips all four signs. Undo the initial column negations. This preserves the full row Gram matrix; the four columns remain balanced as they are linear combinations of initially balanced columns.

The selector of that row class is generally quadratic. Here we accept a trade only when its restriction to the 20 words is affine-linear. To check that, subtract its value on word zero, recover the candidate mask from the fifteen unit words, then test the four remaining words. XOR the resulting mask into all four old masks. If the raw selector was one on word zero, this final normalization just complements all four new columns and still preserves both balance and distances. This is a local orthogonal trade within the physical query space, not a fractional relaxation.

The archive lenses are the [balanced binary fold](https://github.com/eliottcassidy2000/math/blob/8d5533c1e766c16aa4c079b907314ca8111f49f9/05-knowledge/results/gilbreath_all_delay_binary_chunk_balanced_fold_construction_20261212.md), the [four-check K4 stencil](https://github.com/eliottcassidy2000/math/blob/8d5533c1e766c16aa4c079b907314ca8111f49f9/research/gilbreath-lucas-k4-four-optimal-parity-checks.md), and [universal cycle-switch stars](https://github.com/eliottcassidy2000/math/blob/8d5533c1e766c16aa4c079b907314ca8111f49f9/research/fermat_universal_cycle_switch_stars_hadamard_20261213.md). The useful common structure is a move that changes the named realization while keeping the tested pair invariant.

## Exact certificate

The following replay starts from the published coordinate bank, applies the listed trades, and independently checks all 190 pair distances. To obtain packed physical masks, assign the old packed masks to the old coordinate masks from the source and XOR the four selected masks' physical representatives with a physical representative of the selector (any full-rank basis of old masks suffices). Alternatively use the coordinate-to-physical lift in the source word bank. Distinct coordinate masks cannot coincide as physical reads because their evaluations differ on at least one of the unit words.

```js
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const original=[847,29905,2639,30416,2993,3877,19243,3877,19243,4281,8626,4790,10428,5501,7287,7794,6008,5723,6553,9107,7062,10909,7626,7652,9559,11347,11864,10076,9963,11636,11754,12399,20209,12910,18417,12446,13989,31034,14248,31282,15527,28989,14791,19650,15304,17868,16267,31509,17454,17823,18334,20126,19615,20947,22601,23260,21318,21221,21673,25906,22182,27708,22900,22906,25063,26851,27368,25580,25173,25211,27076,29961,30466,32262,31757,32513];
const final=[29905,2639,3877,19243,4281,8626,7062,10909,7652,11636,11754,12399,20209,13989,31034,14791,19650,15304,16267,31509,17823,18334,20126,19615,21673,25906,22182,27708,22900,22906,25211,31751,30472,7587,28883,30416,847,18417,12910,20813,23106,29710,20257,15249,190,22757,25540,5751,11606,7283,6012,25570,26861,11467,6122,9849,7512,10021,19029,16044,21468,11858,9565,28983,31288,29959,32264,25065,27366,8886,10649,5011,5340,18860,6715,18251];
const trades=[[[847,30416,12910,18417],[30448,879,18385,12878],0],[[7287,6008,30466,31757],[6002,7293,31751,30472],3],[[5501,7794,31751,30472],[29965,32258,7287,6008],2],[[11347,10076,29965,32258],[11858,9565,30476,31747],1],[[14248,15527,30476,31747],[31751,30472,15523,14252],0],[[3877,20947,25173,15523],[17237,7587,11813,28883],3],[[30448,879,18385,12878],[30416,847,18417,12910],2],[[22601,21318,11858,9565],[20813,23106,10070,11353],1],[[2993,12446,17454,32513],[29710,20257,15249,190],0],[[21221,27076,7287,10070],[22757,25540,5751,11606],3],[[26851,25580,6002,7293],[7283,6012,25570,26861],2],[[7626,9963,6008,11353],[11467,6122,9849,7512],1],[[23260,14252,17237,11813],[10021,19029,16044,21468],0],[[9559,11864,31282,28989],[11858,9565,28983,31288],3],[[25063,27368,29961,32262],[29959,32264,25065,27366],2],[[4790,10428,6553,9107],[8886,6332,10649,5011],1],[[19243,5723,17868,6332],[5340,18860,6715,18251],0]];
const par=x=>{let p=0;for(;x;x&=x-1)p^=1;return p;};
let bank=original.slice();
for(const [old,next,p] of trades){
 const [a,b,c,d]=old;
 if(a^b^c^d)throw Error("not a rectangle");
 const s=a^next[0];
 for(let i=0;i<4;i++)if((old[i]^s)!==next[i])throw Error("bad lift");
 const hit=x=>+(par(x&(a^b))===(p&1)&&par(x&(a^c))===(p>>1));
 for(const x of C)if(par(x&s)!==(hit(x)^hit(0)))throw Error("selector is not affine");
 for(const x of old){const i=bank.indexOf(x);if(i<0)throw Error("missing old mask");bank.splice(i,1);}
 bank.push(...next);
}
if(bank.join()!==final.join()||bank.length!==76||new Set(bank).size!==76)throw Error("not simple");
for(const m of bank)if(C.reduce((s,x)=>s+par(m&x),0)!==10)throw Error("unbalanced");
for(let i=0;i<C.length;i++)for(let j=0;j<i;j++)
 if(bank.reduce((s,m)=>s+par((C[i]^C[j])&m),0)!==40)throw Error("distance");
```
