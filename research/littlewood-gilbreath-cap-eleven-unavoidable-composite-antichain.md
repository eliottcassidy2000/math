# The cap-eleven frontier has an exact unavoidable-composite budget

Take the 141 marked offsets in the [cap-eleven height replay](https://github.com/eliottcassidy2000/math/blob/daaae541b6e831d9aa3c6590c923216e16749159/research/euler-gilbreath-cap-eleven-height-times-ten.js), spanning 1826. The height replay rejects starts by testing marked sites. This asks the dual question: **assuming all marks are prime, how many unmarked sites must be composite before asking for adjacency?**

For an odd start greater than 263 with every marked site prime, at most **107 other primes** can occur in the interval (248 total). This bound is sharp for admissible offset sets, and conditionally sharp for primes under Dickson's conjecture. There are exactly **125** maximal extensions of the marked offset set having 248 sites, in either orientation. Exactly four holes belong to the composite set of *every* maximal forward extension: 252, 606, 908, 1550. These four need not be composite in a **nonmaximal** extension. In particular this result permits zero extra primes and neither extends the finite height exclusion nor gives a new upper bound on the consecutive run.

## From a CRT wheel to minimal unions

For each odd prime through 47, the marks occupy all but one residue class. That fixes one start phase modulo their product and leaves 122 unmarked even offsets that could still be prime. For a larger prime, the permissible residues `r` are the residues *not occupied* by any of the 141 marks; choosing start phase `−r (mod p)` forces composite all remaining holes with offset congruent to `r`. Treat each class of holes as a set and each prime as a color: choose exactly one set of each color. This is a minimum-*union* problem, rather than the minimum number of colors needed to cover all holes in [the earlier composite-fence problem](https://github.com/eliottcassidy2000/math/blob/7fa172d8327c9bf0a810c100544b773333ba45a5/research/shannon-gilbreath-score-six-shortest-tapes-and-prime-adjacency.md) or a maximum matching. Overlap is now valuable.

Primes greater than 263 have a class avoiding all 263 still-possible prime sites, simply by cardinality. Among the remaining primes after 47 only these eleven lack an empty permissible hole class:

| Prime | 53 | 59 | 61 | 67 | 71 | 73 | 79 | 83 | 89 | 97 | 113 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Choices | 4 | 3 | 2 | 5 | 6 | 8 | 9 | 8 | 8 | 16 | 16 |

The exact minimum union has size 15. The simple enumeration below prunes only on cardinality: it reaches 276 complete choices, with 125 distinct unions, and none of size smaller than 15. Choosing empty classes at all optional primes shows each distinct union is realizable as precisely the omitted subset of an admissible 248-site set. Conversely, additional exclusions by an optional prime cannot yield a different maximal 248-site set: the mandatory primes alone already exclude at least 15. Reversal changes every offset to its reflection and conjugates the CRT phases, preserving all counts.

For the passage from admissibility to conditional actual primes, force every remaining omitted even offset composite on an auxiliary CRT progression, giving each omitted site a different prime greater than 1826. No selected form then vanishes identically, and at primes not dividing the progression modulus the affine change is invertible, so admissibility is unchanged. Dickson applied to the 248 selected forms gives the exact prime count infinitely often, **conditionally**. For the familiar composite-guard move in a related setting, see [Banks–Freiberg–Turnage-Butterbaugh](https://arxiv.org/abs/1311.7003); their unconditional subselection theorem does not assert primality of this prescribed entire set.

## Standalone exact replay

```js
const Z=[0,20,42,56,62,66,68,90,98,108,116,138,140,150,168,188,206,210,228,248,270,278,300,320,338,348,350,366,380,396,398,408,410,432,440,462,476,482,486,492,506,528,536,558,578,600,608,630,650,668,678,696,716,738,746,768,788,810,812,822,830,852,860,870,878,900,902,912,920,942,956,962,966,968,990,992,996,1008,1028,1050,1052,1068,1070,1092,1106,1122,1136,1158,1160,1182,1190,1200,1208,1230,1232,1242,1250,1272,1286,1308,1316,1326,1328,1350,1370,1388,1392,1410,1430,1442,1446,1448,1470,1472,1476,1482,1496,1518,1526,1536,1538,1560,1580,1602,1616,1622,1626,1628,1650,1652,1662,1680,1700,1718,1722,1740,1760,1778,1788,1806,1826];
const head=523335099538278551n;
const P=Array.from({length:266},(_,i)=>i).filter(i=>i>2&&Array.from({length:Math.floor(Math.sqrt(i))-1},(_,k)=>k+2).every(d=>i%d));
const B=Array.from({length:912},(_,i)=>2*(i+1)).filter(i=>!Z.includes(i)&&P.filter(p=>p<=47).every(p=>(Number(head%BigInt(p))+i)%p));
const tables=P.filter(p=>p>47).map(p=>{const f=new Set(Z.map(o=>o%p));return [p,Array.from({length:p},(_,i)=>i).filter(i=>!f.has(i)).map(i=>[i,B.reduce((m,b,j)=>b%p===i?m|1n<<BigInt(j):m,0n)])];});
const forced=tables.filter(([p,S])=>S.every(([r,m])=>m));
const size=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
let nodes=0, N=0, M=new Set(), below=0;
function replay(i,x){nodes++;let n=size(x);if(n>15)return;if(i===forced.length){N++;M.add(x);if(n<15)below++;return;}for(const [,y] of forced[i][1])replay(i+1,x|y);}
replay(0,0n);
const unions=[...M].map(m=>B.filter((_,j)=>m>>BigInt(j)&1n));
const common=unions[0].filter(b=>unions.every(u=>u.includes(b)));
if(Z.length!==141||B.length!==122||nodes!==23510||N!==276||
   M.size!==125||below!==0||
   common.join()!=="252,606,908,1550") throw Error("check");
console.log({colors:forced.map(([p,S])=>[p,S.length]),nodes,N,unions:M.size,below,common});
```
