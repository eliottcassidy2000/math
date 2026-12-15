# Eight marked edges carry the Q6 surface orientation

The [nonorientable 96-face Q6 carrier](https://github.com/eliottcassidy2000/math/blob/0f919f5af2cac824d7390b17bc88b510b9459642/research/first-nonorientable-saturated-cube-chart-and-integral-gluing.md) has a unique smallest-support binary representative of its orientation character. It marks the eight axis-0 edges having x_1=0 and x_2=1. The same rule, assigning +1 from bit 0 to bit 1 on those edges and 0 elsewhere, is itself an **integral flat lift**. The binary edge rule has degree two, and no gauge admits degree at most one.

Orient each vertex's cyclic link (for replay, start at axis 0 and follow its smaller neighbor). The mismatch on an axis-i edge is 1 exactly when the link successors of i at its ends agree: the outgoing i direction is reversed across the edge while the neighboring transverse direction is unchanged. This computes the [orientation local system](https://pi.math.cornell.edu/~hatcher/AT/AT.pdf#page=339). Its full cube coboundary is nonzero only on sixteen faces: squares with axes 01 and x_2=1, or axes 02 and x_1=0. All sixteen are omitted from the surface. The binary cochain x_2(1+x_1) on axis 0, zero on other axes, has that same full cube coboundary. The difference is a vertex coboundary by contractibility of the full cube.

Every representative has the same full-cube curvature, since this surface has every physical edge and vertex. Each edge touches at most two of the sixteen charged faces; the **only** edges touching two are the eight listed. Thus at least eight edges are required and equality forces that support. Affine edge rules would give a constant coboundary on faces of each fixed axis pair, whereas the charged faces above vary with a third coordinate. This proves the sharp degree obstruction too.

The integer phase (1−x_1)x_2 on axis 0 is flat on the surface because each selected square meets zero or two opposite marked edges with opposite boundary incidences. It is primitive: on the boundary of any omitted charged square the sum is ±1. In particular the same short rule directly supplies flat lifts at every p-adic precision, not just the characteristic-two sign. Using its sign as an orientation local coefficient system also restores the full face-total obstruction in A, in place of A/2A for untwisted coefficients A. Indeed the sign around every face-dual loop is the product of the intrinsic orientation mismatch and the coefficient monodromy, which now cancel.

## Replay

\`\`\`js
const mask=Object.fromEntries("01:5555 03:cccc 04:cccc 05:3333 12:5555 14:aaaa 15:cccc 23:bbbb 24:4444 25:aaaa 34:0f0f 35:4444 45:1111".split(" ").map(z=>{let [p,s]=z.split(":");return[p,parseInt(s,16)]}));
const sel=(x,i,j)=>{let t=0,k=0;for(let a=0;a<6;a++)if(a!==i&&a!==j)t|=((x>>a)&1)<<k++;return (mask[""+i+j]??0)>>t&1;};
const heads=Array.from({length:64},(_,x)=>{let L=Array.from({length:6},()=>[]);for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)if(sel(x,i,j)){L[i].push(j);L[j].push(i)}let y=0,z=-1,H=[];do{let u=L[y].find(a=>a!==z);H[y]=u;z=y;y=u}while(y);return H;});
const w=(x,i)=>+(heads[x][i]===heads[x^(1<<i)][i]);
let count=0;
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let x=0;x<64;x++)if(!(x&((1<<i)|(1<<j)))){
 let q=w(x,i)^w(x^(1<<j),i)^w(x,j)^w(x^(1<<i),j);
 let expected=+(i===0&&(j===1&&Boolean(x&4)||j===2&&!(x&2)));
 if(q!==expected||q&&sel(x,i,j))throw Error("orientation");
 count+=q;
}
if(count!==16)throw Error("count");
\`\`\`

The [old staircase tiling picture](https://github.com/eliottcassidy2000/math/blob/3a5a993ae67be7d3c9f200a37c21310a0f067d7e/03-artifacts/explainers/08-tiling-picture.md) motivates retaining the physical edge behind the comparison. Here the sign connecting charts is a small, exactly named return register, not the numerical tensor alone. This is a finite local coefficient test, not a construction of the released arithmetic object.
