# A 61-site plane-box blocker on four eight-label axes

The unrestricted four-axis bounds improve from \(46\)–\(64\) to **\(46\)–\(61\)**. The lower bound is [the iterated integer Walsh obstruction](slack_seminar_plane_box_blocking_higher_axis_floor_20261210.md). This is only an upper-bound improvement; the minimum is not claimed.

Take seven whole \(\mathbb F_8\)-lines through zero, using polynomial labels modulo \(X^3+X+1\), with directions
\[
(1,2,1,1),(1,7,5,2),(1,5,6,3),(1,3,3,6),
(1,1,4,7),(1,4,7,4),(1,6,2,5).
\]
They give 50 sites. Their common scaling symmetry reduces the 38,416 tests to 5,488 normalized plane-box tests; only 28 of those are missed. Without the scaling quotient this is 196 actual boxes. Treat *just those* missed boxes as a set-cover problem on individually available sites; the following 11 sites hit all of them:
\[
24,192,968,1136,1848,1936,2488,2560,3240,3744,3944,
\]
using index \(512x_1+64x_2+8x_3+x_4\). The resulting 61-site blocker is not scalar-invariant. Every selected site has a private box, so this particular construction cannot be shrunk merely by deleting a reading.

The distinction from the Cartesian 64-site construction is that the field lines only cover the easy part. The final eleven comparisons can be chosen for the exceptional ordered normals; imposing the line symmetry on the repair itself is unnecessary.

## Exact replay

~~~js
const dirs=[[1,2,1,1],[1,7,5,2],[1,5,6,3],[1,3,3,6],
            [1,1,4,7],[1,4,7,4],[1,6,2,5]];
const extra=[24,192,968,1136,1848,1936,2488,2560,3240,3744,3944];
function mul(a,b){let s=0;while(b){if(b&1)s^=a;a<<=1;if(a&8)a^=11;b>>=1}return s;}
const pk=d=>d.reduce((a,b)=>8*a+b,0);
const base=new Set();
for(const d of dirs)for(let x=0;x<8;x++)base.add(pk(d.map(a=>mul(a,x))));
const T=[...base,...extra];
if(base.size!==50||new Set(T).size!==61)throw Error("size");
const parity=x=>((x^(x>>1)^(x>>2))&1);
let missed=0, missedBase=0;
const privateBoxes=new Uint16Array(T.length);
for(let a=1;a<8;a++)for(let b=1;b<8;b++)for(let c=1;c<8;c++)for(let d=1;d<8;d++){
  const cnt=new Uint8Array(16), owner=new Uint8Array(16);let covered=0;
  for(let i=0;i<T.length;i++){
    const x=T[i];
    const j=8*parity(a&(x>>9))+4*parity(b&((x>>6)&7))
            +2*parity(c&((x>>3)&7))+parity(d&(x&7));
    cnt[j]++;owner[j]=i;if(i<50)covered|=1<<j;
  }
  for(let j=0;j<16;j++){
    if(!cnt[j])missed++;
    if(!((covered>>j)&1))missedBase++;
    if(cnt[j]===1)privateBoxes[owner[j]]++;
  }
}
if(missed||missedBase!==196||Math.min(...privateBoxes)!==8)throw Error("box check");
console.log(T.length,missedBase,missed);
~~~
