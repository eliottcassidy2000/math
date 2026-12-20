# Sharp error tolerance of the four-corner palette tape

Littlewood's [kernel theorem](https://github.com/eliottcassidy2000/math/blob/7f2d7fb51d78acb649aa3de9b8feade0ddcf67a7/research/littlewood-project11-radial-four-corner-kernel.md) recovers an admissible palette up to one common shift on the nonbinary directions if its four-corner tape is known exactly. The minimum distance between distinct admissible tapes is **120** over F₃₂ and **1232** over F₁₂₈ when readings are indexed by individual binary translation squares. After keeping just one report per Frobenius orbit of squares, the exact distances are **24** and **176** respectively. Thus the compressed tape uniquely tolerates up to 11 and 87 arbitrary wrong reports respectively, or up to 23 and 175 erasures. With a mixture of s wrong reports and e known erasures the sharp worst-case condition is 2s+e<d.

## Exact reduction

Index the nonbinary slope orbits under squaring by increasing least representative. For each square, XOR the four unit coordinate vectors for the orbit labels visited by its four vertices, using zero at the fixed directions and origin. Call the resulting binary row r. On comparing any two admissible palettes, one scalar bit of the tape difference is the dot product of this row with a binary difference mask u. This mask has even weight because the number of free orbits of each of the four colors is odd; its all-one complement gives the same scalar tape. Fix the final bit of u to zero to enumerate distinct scalar differences, using the cited kernel theorem. If H[r] counts how often row r occurs, then the number of nonzero square readings is

    (q²/4 − Walsh(H)[u])/2.

For the whole two-bit tape use the union of the nonzero supports of its two scalar projections, which cannot be smaller than the minimum nonzero scalar support. Equality is attainable: each minimizing mask below can be chosen to change only two free orbits. Color these two slots zero initially, distribute all four colors with odd counts on the complementary slots, then toggle the first color bit on the two marked slots. Even changes preserve all four odd parities, and the two-bit tape now has exactly the extremal scalar support. Each nonpinned square orbit has length m=5 or 7 here: the only invariant square is the pinned one, since a clock of odd prime order cannot act nontrivially on its four vertices. Its difference is zero. Thus dividing by m gives precisely the compressed distance.

## Exact replay

Over F₃₂ all 15 nonzero even mask classes have weight 120, also immediate from [Hardy's uniform four-bit mask table](https://github.com/eliottcassidy2000/absolute-shtuka/commit/b9462f989cb189bf92f37be322ea30a3e3db3cea). Over F₁₂₈ the 65,535 nonzero mask classes have 30 positive weights. The first two are 1232 and 1260, each attained by six classes. The six minimizing pairs of slope orbit representatives are

    12—13—15—14—27—26—12.

They are the edges of a hexagon, alternately the two binary coordinate changes inducing s↦s+1 and s↦1/s. This shape is in the projective slope-orbit register, not an identification of these reports with a Moore graph or absolute descent.

```js
function replay(m,poly) {
  const q=1<<m, mul=(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&q)a^=poly;}return z};
  const inv=new Int16Array(q), which=new Int16Array(q).fill(-1), rep=[];
  for(let a=1;a<q;a++)for(let b=1;b<q;b++)if(mul(a,b)===1)inv[a]=b;
  for(let a=2;a<q;a++)if(which[a]<0){
    let j=rep.length;rep.push(a);
    for(let b=a;which[b]<0;b=mul(b,b))which[b]=j;
  }
  const H=new Int32Array(1<<rep.length);
  for(let x=0;x<q;x+=2)for(let y=0;y<q;y+=2){
    let r=0;for(let d=0;d<4;d++){
      const a=x^(d&1), b=y^(d>>1);
      if(a){const j=which[mul(b,inv[a])];if(j>=0)r^=1<<j;}
    }H[r]++;
  }
  for(let d=1;d<H.length;d*=2)for(let i=0;i<H.length;i+=2*d)
    for(let j=0;j<d;j++){const a=H[i+j],b=H[i+j+d];H[i+j]=a+b;H[i+j+d]=a-b;}
  const hist=new Map(), leaders=[];let best=Infinity;
  for(let u=1;u<H.length/2;u++){
    const a=rep.filter((_,i)=>(u>>i)&1);if(a.length%2)continue;
    const w=(q*q/4-H[u])/2;hist.set(w,(hist.get(w)||0)+1);
    if(w<best){leaders.length=0;best=w;}if(w===best)leaders.push(a);
  }
  return [best,leaders,hist];
}
console.log(replay(5,37)); console.log(replay(7,131));
```

The two field encodings and slope order agree with Littlewood's replay. All distances concern transmission of the relative palette class; error-free data still do not fix the common two-bit shift.