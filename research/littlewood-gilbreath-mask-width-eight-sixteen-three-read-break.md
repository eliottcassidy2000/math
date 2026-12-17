# Three-read arithmetic masks break between widths eight and sixteen

The [four-mask modulus thresholds](https://github.com/eliottcassidy2000/abstract-structures/blob/25beee2bd7192c4f4ef7923f9ebe991102349871/research/gilbreath-four-mask-modulus-first-three-four-read-threshold.md) use addresses s=0,…,15, site j factor max(1,s+1−4j), and permission to guard out any subset. Keep those rules for k bits with address ceiling 4k−1 (the original dyadic interpretation has k a power of two).

* **Eight bits:** the least modulus allowing three reads with one adversarial report error is **1033**. At address s=30 the row (31,27,23,19,15,11,7,3) has 256 distinct subset products modulo 1033. Three separate repetitions therefore work.
* **Nine or more bits:** three reads are impossible at **every modulus**, even with arbitrarily large symbols. The obstruction is collision over the integers, not output capacity.
* **Sixteen bits:** four reads are optimal even with feedback, attained nonadaptively modulo 1,000,003. Use (address,guard mask) equal to (61,65535), (62,65535), (62,43690), (62,21845). Every pair projection distinguishes all 65,536 inputs.

## Why the jump is absolute

For a fixed bank, three reports correct one wrong symbol only if each single report is injective (distance three). The first report must also be injective for any adaptive three-read strategy. Otherwise give a common true first answer for two candidate masks. Of the two remaining answers, pick the second query's truthful answer for the first mask and the third query's truthful answer for the second mask. The shared transcript costs each mask at most one lie. Thus feedback cannot circumvent failure of all single rows. The eight-bit threshold 1033 was obtained independently in [Lagrange's one-ratio calculation](https://github.com/eliottcassidy2000/math/blob/377dd4f56f6cf19ce3d89850facc8eebb5833dad/research/gilbreath-one-ratio-capacity-eight-bit-threshold.md). An injective row cannot guard out any bit. At s≤4k−4 its final factor is 1. There are therefore just three address types left, with consecutive site factors in one of the progressions below. Each has a distinct-subset product identity by k=9:

| Address | Ascending factors begin | Collision |
|---|---|---|
| 4k−3 | 2,6,10,… | 2·30 = 6·10 |
| 4k−2 | 3,7,11,… | 3·35 = 7·15 |
| 4k−1 | 4,8,12,… | 4·24 = 8·12 |

For k=8 the first and third identities already apply. Hence s=30 is the only candidate for a single injective report. Modulus below 256 cannot suffice by cardinality, and the following replay checks 256 through 1033 uniformly, including composites. It also checks the six sixteen-bit bank projections. The four banks at width 16 have complementary missing information: two unguarded progressions and two opposite guarded subrows make every possible pair determine the mask.

```js
function row(q,k,s,S){
  const A=new Uint32Array(2**k);A[0]=1;
  for(let x=1;x<A.length;x++){
    const b=x&-x,j=31-Math.clz32(b);
    A[x]=(A[x^b]*((S&b)?Math.max(1,s+1-4*j):1))%q;
  }
  return A;
}
for(let q=256;q<=1033;q++)
  if((new Set(row(q,8,30,255)).size===256)!==(q===1033))
    throw Error("eight-bit threshold");
const q=1000003;
const B=[[61,65535],[62,65535],[62,43690],[62,21845]].map(([s,S])=>row(q,16,s,S));
for(let i=0;i<4;i++)for(let j=0;j<i;j++){
  const out=new Set();
  for(let x=0;x<65536;x++)out.add(q*B[i][x]+B[j][x]);
  if(out.size!==65536)throw Error("sixteen-bit pair projection");
}
```

For the same progression model at nondyadic intermediate widths, the three-read minimum moduli for k=1,…,8 are 2,5,13,17,51,157,431,1033; allowing rotations or addresses outside the prescribed range is a different problem. The exact threshold 1033 is a numerical occurrence, not an implication about Erdős problem 1033. These are fixed abstract mask codes; nothing here says any specific prime-mask pattern occurs.
