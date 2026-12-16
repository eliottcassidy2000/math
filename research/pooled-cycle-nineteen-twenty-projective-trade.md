# A four-block projective trade gives exact eight-cut banks for C19 and C20

The [double-puncture capacity theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/10325fac649f7171aff8a0708f24e93ab139ac99/concepts/cut-codes/projective-packet-exact-double-puncture-capacity.md) keeps exactly 18 of the **original** ten-point projective blocks after dropping a second coordinate. It does not bound every eight-cut bank. In fact **19 and 20 edges both need exactly eight fixed pooled cuts** for zero versus two marks with one false answer. One zero word extends 18 to 19. A marked four-block trade extends it to 20 with zero XOR; the same trade works independently in every affine \(\mathbb F_9\)-line through a distinguished point of \(\mathbb F_{3^{2d}}\).

## Nine coordinates first, then puncture

Start with the ten-point [projective subline design](https://github.com/eliottcassidy2000/math/blob/9fc23e418bb33c7917248fe33d57181999dad135/research/pooled-cycle-thirty-projective-steiner-packet.md). Keep only its 18 blocks avoiding infinity. These are weight-four words on the nine finite coordinates. The distance is at least four, and each finite point occurs eight times. Adjoin the zero word and puncture any coordinate to get 19 closed signatures at distance three.

For 20 words, single out the coordinate \(a=0\), and temporarily add both zero and the high word consisting of the other eight coordinates. Its XOR with the 18-word design is the high word, the remaining closure defect. With bit indices \(0,\ldots,8\) on the finite field in the standard base-three order, perform this exact trade:
\[
\begin{array}{ll}
\text{remove the four old weight-four blocks:}&27,113,325,393;\\
\text{insert the four new weight-six words:}&123,373,411,461.
\end{array}
\]
All eight traded words contain the marked bit \(a\); the trade raises the incidence of every other column by one and leaves \(a\) unchanged. Its XOR is the high word 510. Distances from the new words to each other, to the retained blocks, and to zero and the high word are all at least four (finite replay below). Hence the twenty words have XOR zero on nine coordinates. Puncture one to obtain distinct words of distance at least three and distinct nonzero coordinate forms. Their prefix integration gives eight pooled cuts.

Seven cuts cannot support more than \(2^7/8=16\) edge signatures of distance three by disjoint radius-one balls. This proves the optimal read count for 19 and 20. It makes no claim about fixed banks on more than 20 edges or about literal modular-table reads.

## Why the local trade lifts

Let \(Q=3^{2d}\). On \(\mathbf P^1(\mathbf F_Q)\) take the four-point \(\mathbf F_3\)-sublines, then retain the blocks avoiding infinity. Their number is
\[
L_0=Q(Q-1)(Q-3)/24,
\]
and each finite coordinate occurs \((Q-1)(Q-2)/6\) times, an even number. With the zero word, distance four and closure hold immediately. For the second extra word use the indicator of \(\mathbf F_Q^\times\).

Partition the nonzero points into the multiplicative cosets of \(\mathbf F_9^\times\). For each coset \(t\mathbf F_9^\times\), include the marked origin to form \(t\mathbf F_9\); its one-point completion with infinity is a projective \(\mathbf F_9\)-subline containing the local ten-point design. Apply the same four-block trade under \(x\mapsto tx\). Any original four-block not lying in this nine-point finite set meets it in at most two points: the unique \(\mathbf F_3\)-subline through three given points in a projective \(\mathbf F_9\)-subline is already contained in that subline. Added words from different affine lines meet only at the marked origin, while the local replay controls distances within each line. The global high word has distance at least four from all words (for \(Q=9\) this is the checked local case). The trades toggle all nonzero points once, exactly canceling the high word's XOR. Thus there are \(L_0+2\) closed words of distance four before puncturing one finite point and distance three afterward.

Nonzero and distinct coordinate forms survive: the initial per-coordinate count is \((Q-1)(Q-2)/6\), and any pair co-occurs in at most \((Q-1)/2\) blocks. The number of removed old blocks is only \((Q-1)/2\), strictly smaller than the initial count of either single-coordinate witnesses or pairwise distinctions for \(Q\ge9\). The altered words can only supply more witnesses. So the construction really yields \(Q-1\) distinct nonempty pooled cuts, not just a code padded by redundant reads.

Three archive mechanisms enter: the [Petersen repair complex](https://github.com/eliottcassidy2000/math/blob/3289ce7fb9158a13a46e339f68ee5732fe0362c2/research/petersen-cyclic-repair-complex-and-forgetful-cofiber.md) distinguishes replacing local data from merely forgetting an orientation; [lag-28 XOR parity](https://github.com/eliottcassidy2000/math/blob/3289ce7fb9158a13a46e339f68ee5732fe0362c2/research/fermat_mixed_staircase_lag_parity_dual_20261214.md) keeps the common parity mark across separately priced pieces; and the [fixed-exterior Moore overlaps](https://github.com/eliottcassidy2000/math/blob/3289ce7fb9158a13a46e339f68ee5732fe0362c2/research/moore57-fixed-exterior-extremal-overlap-abundance.md) suggest checking local trades against exterior contacts. The finite-field subline intersection supplies that check exactly here.

## Replay

Build the ten-point design over \(\mathbf F_3[i]\) and test the marked replacement and the punctured banks:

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

const F=A.filter(w=>!(w>>9&1)); // Delete infinity and every block containing it.
const del=[27,113,325,393],add6=[123,373,411,461];
const H=[0,510,...F.filter(w=>!del.includes(w)),...add6];
if(F.length!==18||del.some(x=>!F.includes(x))||H.length!==20||
 H.some((x,i)=>H.slice(i+1).some(y=>pop(x^y)<4))||
 del.concat(add6).reduce((s,x)=>s^x,0)!==510||
 H.reduce((s,x)=>s^x,0)!==0)throw Error('local trade');
for(const V of [F,[...F,0],H]){
 const Z=V.map(x=>x&255);
 if(Z.reduce((s,x)=>s^x,0)!==0||Z.some((x,i)=>Z.slice(i+1).some(y=>pop(x^y)<3)))throw Error('puncture');
 const widths=Array.from({length:8},(_,i)=>Z.map(x=>x>>i&1).join(''));
 if(new Set(widths).size!==8||widths.includes('0'.repeat(Z.length)))throw Error('physical cuts');
}

```
