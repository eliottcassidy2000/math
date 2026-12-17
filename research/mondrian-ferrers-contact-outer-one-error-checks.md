# One versus four outer check bits for the Mondrian contact atlas

Keep *all seventeen physical contacts* in [Hardy's Ferrers atlas](https://github.com/eliottcassidy2000/math/blob/27240133a6600790e8d06e10fd77875122d0194b/research/mondrian-24-ferrers-contact-atlas-and-binary-read-budgets.md). Permit additional fixed binary reports, each a parity of contacts evaluated independently before any report corruption. The minimum number of additional reports for one wrong answer anywhere (equivalently, two flagged erasures) is **one** on the 60 generic charts and **four** on the full 369 charts with ties. These are not further individual pair-contact queries, and this does not minimize over dropping physical reports.

For the generic atlas a pair at distance two either changes one height switch or replaces the visited cell on one antidiagonal by its neighbor. In the width case this follows because the paths differ at only one time: the neighboring common cells force the alternate orders of a horizontal and vertical move. Therefore append the parity of the Ferrers area plus the two height switch signs. This bit flips for either type of distance-two pair, so the full code has distance at least three. A generic adjacent pair forces at least one extra bit.

When ties are allowed, pick any seam path with two diagonal steps and take both independent height ties. Untying either seam step in either direction adds a single visited contact: four distinct neighbors. Untying either height in either direction adds a single positive contact: another four. Thus some contact word has eight distance-one neighbors, mutually distance two. In the appended reports, the eight neighbors must all differ from one another and each be at distance at least two from the center. With three binary reports there are only four words at distance at least two from any center, so at least four reports are necessary. This does not assume the checks are linear.

An explicit four-bit linear check follows. Index the width cells by (i,j) in row-major order, omitting the two endpoints; then append the two contacts of each height switch. Attach these four-bit columns, printed as decimal, and XOR the columns of all present contacts:

    12 10 13 9 11 12 10 14 9 11 14 9 15 3 5 6 7

Every column has weight at least two. Whenever two atlas states differ in exactly two physical contacts, those contacts have distinct columns. All other pairs already differ in at least three reports. The distance-two support graph on coordinates contains an eleven-clique (zero-based labels 0,2,3,6,9,10,12,13,14,15,16), so a four-bit linear solution must use all eleven available weight-at-least-two column words. The construction uses every one.

```js
const C=[12,10,13,9,11,12,10,14,9,11,14,9,15,3,5,6,7];
const W=[];
function walk(i,j,m) {
  m |= 1<<(3*i+j);
  if(i===4&&j===2){W.push((m&~(1|1<<14))>>1);return;}
  if(i<4) walk(i+1,j,m);
  if(j<2) walk(i,j+1,m);
  if(i<4&&j<2) walk(i+1,j+1,m);
}
walk(0,0,0);
const A=W.flatMap(w=>[0,1,2].flatMap(x=>[0,1,2].map(y=>w|(x<<13)|(y<<15))));
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const check=x=>C.reduce((s,c,j)=>s^((x>>j&1)?c:0),0);
const E=new Set();
let D=Infinity;
for(let i=0;i<A.length;i++)for(let j=0;j<i;j++){
  const x=A[i]^A[j];D=Math.min(D,pop(x)+pop(check(x)));
  if(pop(x)===2)E.add(x);
}
const K=[0,2,3,6,9,10,12,13,14,15,16];
if(A.length!==369||new Set(A).size!==369||D!==3||
   A.filter(a=>pop(a^1636)===1).length!==8||
   K.some(i=>K.some(j=>i!==j&&!E.has((1<<i)|(1<<j)))))throw Error("certificate");
```
