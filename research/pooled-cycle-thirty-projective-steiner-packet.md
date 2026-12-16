# Nine pooled cuts suffice for the 30-cycle: a projective Steiner packet

**Exact.** The cycle on 30 named physical edges requires exactly nine distinct fixed **pooled** cuts to distinguish zero marked edges from two distinct marked edges with one false report. This fills the \(30\)-cycle question noted in the [perfect-length two-word obstruction](https://github.com/eliottcassidy2000/math/blob/b930e8d5adce7e092a5634f25797417356268275/research/pooled-cycle-perfect-hamming-two-word-hole.md). The \(14\)-cycle obstruction remains valid: the new packet is not two deleted words of a linear 32-book. This uses actual allowed pooled cuts, not one raw multiplication-table read per pooled query.

## The projective certificate

Work on the ten points of \(\mathbf P^1(\mathbf F_9)\). Take all fractional-linear images of the four points \(\mathbf P^1(\mathbf F_3)=\{\infty,0,1,2\}\). Every triple of distinct points lies in exactly one image. Existence follows from the unique fractional-linear map taking any ordered triple of distinct points to another; uniqueness follows because the standard subline's own fractional-linear maps are already triply transitive on its ordered triples. There are therefore \(\binom{10}{3}/\binom43=30\) distinct blocks. Any distinct pair intersects in at most two points. Every point occurs in exactly \(\binom92/\binom32=12\) blocks.

Take their binary membership words and puncture one fixed coordinate. The 30 length-nine words still differ pairwise in at least three places, and their XOR is zero because every remaining coordinate occurred 12 times. Each coordinate remains nonempty; any two coordinates are distinct functions on the blocks because just four blocks contain both, while twelve contain either specified one. In particular every coordinate realizes a distinct physical cut.

Now index the cycle edges by these words in any order. For each coordinate, define vertex bits by prefix XOR along the oriented cycle. The zero total XOR makes the last vertex glue back to the first, and the reports on the edges give exactly those words. A two-edge mark produces the XOR of two distinct words, of weight at least three, so one lie cannot confuse it with zero. Conversely any bank of \(b\) fixed cuts induces an edge signature family; every distinct pair must be at distance at least three, else the two radius-one report balls intersect. With at most eight coordinates, its disjoint radius-one balls have capacity at most \(2^8/9<30\). Hence nine is optimal.

## A prime-power packet family

The same proof works with any odd prime \(p\) and even exponent \(h\ge2\). Put \(Q=p^h\); use the projective sublines \(\mathbf P^1(\mathbf F_p)\subset\mathbf P^1(\mathbf F_Q)\) and puncture one of the \(Q+1\) points. The exact block count is
\[
L=\frac{(Q+1)Q(Q-1)}{(p+1)p(p-1)}.
\]
The unpunctured minimum distance is at least \(2(p-1)\) and the punctured distance is at least \(2p-3\), sufficient for \(p-2\) false reports. Each unpunctured point occurs \(Q(Q-1)/(p(p-1))=p^{h-1}(1+p+\cdots+p^{h-1})\) times, which is even exactly for even \(h\). Distinct points do not define identical coordinate forms, since the number of blocks containing a specified pair is only \((Q-1)/(p-1)\). Thus this gives \(Q\) distinct pooled cut coordinates on a cycle of length \(L\). Only the nine-coordinate instance is claimed to attain the minimum in this family.

The archived [Paley PGL₂ census](https://github.com/eliottcassidy2000/math/commit/5df2594f127d4bda64fbdca4b0dfaab6d98a9d80) uses ordered triple normalization; the [signed odd frieze returns](https://github.com/eliottcassidy2000/math/commit/c04cde2db2cacb2f7fdb1f173619cb8bce8e4a00) keep closure separate from local transitions; the [dyadic odd-cycle veto](https://github.com/eliottcassidy2000/math/commit/e1ed9f011eb2028550d11baea34e38e68918ec69) warns not to turn a valid pooled comparison into an unprovided unit-distance or arithmetic edge. Here the projective triple property gives distance, and even replication gives the distinct global closure test.

## Concrete physical signatures

The following code builds the images over \(\mathbf F_3[i]\), \(i^2=-1\), and checks the 30 punctured signatures. Any ordering of the resulting words gives a cut bank by the prefix rule.

```js

const add=(x,y)=>(x%3+y%3)%3+3*((Math.floor(x/3)+Math.floor(y/3))%3);
const neg=x=>(3-x%3)%3+3*((3-Math.floor(x/3))%3);
function mul(x,y){const a=x%3,b=Math.floor(x/3),c=y%3,d=Math.floor(y/3);return (a*c+2*b*d)%3+3*((a*d+b*c)%3);}
const div=(x,y)=>{if(!y)throw Error('division');for(let j=0;j<9;j++)if(mul(j,y)===x)return j;};
const masks=new Set();
for(let a=0;a<9;a++)for(let b=0;b<9;b++)for(let c=0;c<9;c++)for(let d=0;d<9;d++){
 if(add(mul(a,d),neg(mul(b,c)))===0)continue;
 const v=[9,0,1,2].map(z=>z===9?(c?div(a,c):9):(add(mul(c,z),d)?div(add(mul(a,z),b),add(mul(c,z),d)):9));
 masks.add(v.reduce((s,x)=>s|1<<x,0));
}
const pop=x=>{let t=0;for(;x;x&=x-1)t++;return t;};
const A=[...masks].sort((a,b)=>a-b);if(A.length!==30)throw Error('circle count');
const C=A.map(x=>x&511);if(new Set(C).size!==30||C.reduce((s,x)=>s^x,0)||C.some((x,i)=>C.slice(i+1).some(y=>pop(x^y)<3)))throw Error('not a closed packet');

const cols=Array.from({length:9},(_,i)=>C.map(x=>x>>i&1).join(''));
if(new Set(cols).size!==9||cols.includes('0'.repeat(30)))throw Error('cut collision');

```

## Sharp maximum cut support

At the optimal width nine, the minimum possible largest cut size is exactly **12**. Every signature coordinate is even by cycle closure. If all nine cuts had support below 12, each would meet at most ten cycle edges, so total incidence would be at most 90. But in a distance-three family on nine bits there is at most one word of weight zero, at most one of weight one, at most four of weight two (their supports must be disjoint), and at most twelve of weight three (each such triple consumes three distinct unordered pairs, and no pair can be reused). Taking all these upper bounds simultaneously would already force the total weight of thirty words to be at least 0+1+2·4+3·12+4·12=93. The projective construction meets 12 in every coordinate. This is a sharp peak support, not a claim that the total incidence 108 is minimal.
