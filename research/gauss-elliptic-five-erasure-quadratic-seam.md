# Opposite quadratic-form signs exclude the densest 26-lane five-erasure profiles

The five-erasure lower bound is now 26 by [Euclid's Gram obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/2a7d5071b062648b57957badcf37360c40e7ecde/abstract-concepts/elliptic-five-erasure-25-parity-gram-obstruction.md), and Hardy's cyclic 27 gives the upper bound. **At 26 lanes, if a candidate contains a weight-nine named row but no weight-seven named row, some pair of weight-eight names must meet in exactly one lane.** In particular, profiles with nine nines, or eight nines and one eight, are impossible. This does not exclude 26.

## Quadratic seam

For any pinned weight-nine row R, restriction to its complementary 17 coordinates gives a binary residual of dimension eight, distance at least six. The [classification of Li and Shi](https://www.mdpi.com/2227-7390/13/15/2491) identifies it with the unique optimal [17,8,6] shortened extended QR code; in particular every residual word is even. Thus, for every word c of the full code, its parity equals c·R. This holds for *each* weight-nine name.

Write C0 for the eight-dimensional even subcode; it is spanned by all weight-eight names and the sums of the fixed weight-nine name with the other weight-nine names. The sums have weight 12 or 16, because by the parity constraint two nines intersect oddly, and the named erasure criterion caps their intersection at three. Each such sum is orthogonal to C. The weight-eight generators have q=0 for q(x)=wt(x)/2 (mod 2). If all pairs of those generators have even intersection, then C0 is self-orthogonal and q vanishes identically on C0.

Projection from C0 onto the outside QR code is an isomorphism, as the restriction kernel in the full code is spanned by odd R. The inside projection lands in the even-weight subspace E9 on nine positions. Vanishing of q on C0 forces the inside map to preserve the outside quadratic form. The outside QR form is nondegenerate, either by the LCD part of the classification, or by the absolute Gauss sum 16 computed below. Hence this map is an isomorphism. But its two signs are opposite: QR has 120 zeros of q, while E9 has 136. No such isomorphism exists. Since two eights intersect in at most two positions, an odd intersection must be exactly one.

This extends the 25-lane bilinear test: at 26, the ranks on both sides can agree, while their quadratic refinements cannot. It is the same named-versus-pooled distinction as in the previous [matching Gram](https://github.com/eliottcassidy2000/math/blob/9685517bf6262c27eefd404675fd40659d3c9ce4/research/gauss-elliptic-four-erasure-23-intersection-one-matching.md): the individual weight-eight pair survives as necessary information.

## Independent 25-lane replay

Every name must weigh 7 or 8 (residual length >=17 and ambient minimum >=7). If a names have weight seven, convexity gives at least 69−2a total pair intersections; the pair caps allow at most 36+binomial(9−a,2). For 1≤a≤9 the latter is strictly smaller, so all names weigh eight. The resulting total pair deficit is at most three, so a pair meets twice. Pin it, use the unique 17-site outside code, and fix its pair of inside sites. The affine QR symmetries have just one orbit of weight-six exterior words. The code below keeps both lifts and the pair deficit, using the earlier inside-signature normalization. It gives three depth-six prefixes and none deeper (depth excludes the pinned row). No assumption of self-orthogonality is needed in this replay.

```js

const D=[0];for(let j=0;j<8;j++)D.push(...D.map(y=>y^(843<<j)));
const PC=new Uint8Array(1<<17);for(let i=1;i<PC.length;i++)PC[i]=1+PC[i&(i-1)];
const OUT=(1<<17)-1,R=255<<17,w=x=>PC[x&OUT]+PC[x>>>17];
const inv=new Map(D.map((d,i)=>[d,i]));
if(inv.size!==256||Math.min(...D.slice(1).map(w))!==6)throw Error("QR");
const M=[];
for(let a=1;a<17;a++)for(let b=0;b<17;b++){
 const P=Array.from({length:17},(_,j)=>(a*j+b)%17);
 const f=x=>P.reduce((y,v,j)=>y|(((x>>j)&1)<<v),0);
 if(D.every(d=>inv.has(f(d))))M.push(f);
}
const piv=D.filter(d=>PC[d]===6&&!M.some(f=>f(d)<d));
const stats=Array(9).fill(0),sol=[],all=[];
for(let t=1;t<256;t++)for(let b=0;b<256;b++)if(PC[D[t]]+PC[b]===8)all.push({t,u:D[t]|(b<<17),b});
for(const d of piv){
 const p=d|(3<<17), t=inv.get(d);
 const seen=new Uint8Array(256);seen[0]=seen[t]=1;
 // Both lifts tested for every pair of named rows and selector unequal to them.
 function go(B,W,T,C,sl){
  const dep=B.length;stats[dep]++;
  if(dep===8){sol.push([R,...B]);return;}
  const sig=Array.from({length:8},(_,j)=>B.reduce((u,v,i)=>u|(((v>>>(17+j))&1)<<i),0));
  const lo=sig.map((u,j)=>sig.slice(0,j).reduce((v,z,i)=>v|(z===u?1<<i:0),0));
  for(let i=0;i<C.length;i++){
   const {t,u,b}=C[i];if(seen[t]||lo.some((m,j)=>(b>>j&1)&&(m&~b)))continue;
   let s=sl-(2-PC[b]);for(const v of B)s-=2-w(v&u);
   if(s<0)continue;
   let ok=true,V=[],U=[];
   for(let j=0;j<W.length;j++){
    const x=W[j],y=x^u;
    if(x&&Math.min(w(x&~u),w((x^R)&~u))<6){ok=false;break;}
    if(PC[y&OUT]===6&&(!(y>>>17)||(y>>>17)===255)){ok=false;break;}
    if(B.some(v=>Math.min(w(y&~v),w((y^R)&~v))<6)){ok=false;break;}
    V.push(y);U.push(T[j]^t);
   }
   if(!ok)continue;
   for(const j of U)seen[j]=1;
   go([...B,u],[...W,...V],[...T,...U],C.slice(i+1).filter(x=>!seen[x.t]&&w(x.u&u)<=2),s);
   for(const j of U)seen[j]=0;
  }
 }
 go([p],[0,p],[0,t],all.filter(x=>x.t!==t&&w(x.u&p)<=2),3);
}
const result={piv,autos:M.length,stats,sol};
if(String(result.stats)!=="0,1,94,1928,12170,6229,3,0,0"||result.sol.length)throw Error("25-lane search");
const e9=Array.from({length:512},(_,i)=>i).filter(i=>!(w(i)&1));
if(D.filter(x=>!(w(x)&2)).length!==120||e9.filter(x=>!(w(x)&2)).length!==136)throw Error("quadratic forms");
console.log(result);
```
