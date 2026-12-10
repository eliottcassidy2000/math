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

## A more symmetric 61-site construction: the Frobenius rails

The seven starting lines can instead be the torus orbit
\[
(x,xt,xt^2,xt^4),\qquad x\in\mathbb F_8,\quad t\in\mathbb F_8^\times.
\]
The 50 sites miss the same number of boxes, but the missing boxes now have a concise formula. For directed normal coefficients \(A,B,C,D\ne0\), normalize the first two via \(x'=Ax,\ t'=(B/A)t\). The last two coefficients become \(C A/B^2,\ D A^3/B^4\). The only exceptional normalized pair is \((1,1)\). There the first trace bit is zero and the other three bits have odd parity. Indeed
\[
\operatorname{Tr}(xt)+\operatorname{Tr}(xt^2)+\operatorname{Tr}(xt^4)
 =\operatorname{Tr}(x)\operatorname{Tr}(t).
\]
The 49-normal replay below establishes that these are all the missing masks, explaining the count \(49\cdot4=196\).

A local repair can stay entirely on the plane \(x_1=0\). Parametrize the exceptional normals by \(a=B,\ b=C\), so \(D=b^3/a^2\). The finite condition becomes: the marked triples \((y,z,w)\) must realize each of \(001,010,100,111\) under \((\operatorname{Tr}(ay),\operatorname{Tr}(bz),\operatorname{Tr}((b^3/a^2)w))\), for all \(a,b\ne0\). Eleven sites suffice, in indices \(64y+8z+w\):
\[
4,24,117,167,215,226,315,329,366,398,448.
\]
Thus the mixed patch is not only smaller than the Cartesian product budget, but can preserve the first-axis trace of every missed reading exactly.

~~~js
function mul(a,b){let z=0;while(b){if(b&1)z^=a;a<<=1;if(a&8)a^=11;b>>=1}return z;}
const sq=a=>mul(a,a), tr=a=>a^sq(a)^sq(sq(a));
const inv=a=>{for(let i=1;i<8;i++)if(mul(a,i)===1)return i;throw Error("zero");};
const target=(1<<1)|(1<<2)|(1<<4)|(1<<7);
for(let c=1;c<8;c++)for(let d=1;d<8;d++){
  let seen=0;
  for(let x=0;x<8;x++)for(let t=1;t<8;t++){
    const a=tr(x), b=tr(mul(x,t)), e=tr(mul(mul(x,c),sq(t))), f=tr(mul(mul(x,d),sq(sq(t))));
    seen|=1<<(8*a+4*b+2*e+f);
  }
  if((65535^seen)!==(c===1&&d===1?target:0))throw Error("exception");
}
const add=[4,24,117,167,215,226,315,329,366,398,448];
for(let a=1;a<8;a++)for(let b=1;b<8;b++){
  const c=mul(mul(b,sq(b)),inv(sq(a)));
  let seen=0;
  for(const x of add)seen|=1<<(4*tr(mul(a,x>>6))+2*tr(mul(b,(x>>3)&7))+tr(mul(c,x&7)));
  if((seen&target)!==target)throw Error("patch");
}
~~~
