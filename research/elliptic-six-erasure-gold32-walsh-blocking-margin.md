# Gold32 blocking has a sharp margin of fourteen competitor pairs

[Shannon's dual-plane census](https://github.com/eliottcassidy2000/math/blob/6b10b051f14a3a05651262f6d370a909c8b9e863/research/shannon-elliptic-six-erasure-gold32-dual-plane-blocking.md) rules out every nine-dimensional subcode of the specified Gold carrier. The obstruction has a **sharp margin**: every admissible plane leaves at least **14 bad residual words**, attained on exactly 410 planes. Each residual word has two lifts differing by the pin, giving 28 full competing words. One may ignore any 13 named residual competitors and still reject every plane. This concerns that carrier only.

Let t=35 be the pinned weight-twelve selector, and quotient the eleven-bit selector space by span(t). The 180 bad competitors become a set B of 90 nonzero quotient points, all of outside weight six. A dual plane is given by independent forms f,g annihilating t. Write W(f)=sum_{u in B}(−1)^(f·u). Its exact bad count is

    |B∩ker(f,g)| = [90+W(f)+W(g)+W(f+g)]/4.

For the 1,023 nonzero forms, the score histogram is:

    score  −12 −10  −6  −4  −2   4   6  10  12  14  20  36
    count   70  96 165 220  60 180  40  90  20  60   2  20

The **70 minimum-score forms contain no additive triple**. Thus at least one form of every dual plane scores at least −10, giving the lower bound (90−12−12−10)/4=14. Among pairs of minimum forms exactly 410 have sum scoring −10; these are precisely the minimizing planes, counted once because each has exactly two minimum forms. An example has f=11 and g=1028. This reduces the exact margin check from a census of 174,251 planes to one Walsh spectrum and pair sums in its low tail.

```js
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const mul=(a,b)=>{let c=0;for(;b;b>>=1){if(b&1)c^=a;a<<=1;if(a&32)a^=37;}return c};
const tr=x=>{let s=x,y=x;for(let i=1;i<5;i++){y=mul(y,y);s^=y}return s};
const G=[];
for(let i=0;i<11;i++){
 let w=0;
 for(let x=0;x<32;x++){
  let y=i<5?tr(mul(1<<i,x)):i<10?tr(mul(1<<(i-5),mul(x,mul(x,x)))):1;
  w|=y<<x;
 }
 G.push(w);
}
const W=[0];for(let g of G)W.push(...W.map(x=>x^g));
const t=35,a=W[t];
const B=W.flatMap((w,i)=>i&&i!==t&&i<(i^t)&&pc(w&~a)<7?[i]:[]);
if(B.length!==90||B.some(i=>pc(W[i]&~a)!==6))throw Error("residual set");
const score=new Map(),H={};
for(let f=1;f<2048;f++)if(!(pc(f&t)&1)){
 let v=B.reduce((s,u)=>s+1-2*(pc(f&u)&1),0);
 score.set(f,v);H[v]=(H[v]||0)+1;
}
const L=[...score.keys()].filter(x=>score.get(x)===-12);
if(Math.min(...score.values())!==-12||L.length!==70)throw Error("minimum Walsh layer");
let hits=0;for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++){
 const m=score.get(L[i]^L[j]);
 if(m===-12)throw Error("additive triple");
 if(m===-10)hits++;
}
if(hits!==410||[11,1028,11^1028].reduce((s,f)=>s+score.get(f),0)!==-34)throw Error("sharp count");
console.log(H,hits);
```

The [named-projection erasure criterion](https://github.com/eliottcassidy2000/math/blob/bec2fa277ec638d6771fa8de3322e9f9ef90569c/research/elliptic-nine-cm-thirteen-erasure-lanes.md) is used in Fourier form. The [Schläfli reference matching cap](https://github.com/eliottcassidy2000/math/blob/ef1b627513fbd9228a67a4105f2ef86400e165f2/research/erdos600-order62-size31-closed-reference-shape-and-matching-cap.md) similarly needs named compatibility among extremal records; here the spectrum alone would falsely allow the triple minimum. The [cyclic named parity gap](https://github.com/eliottcassidy2000/math/blob/da3dff48b4f0fa9739ba5ee2bb4f9ce0fd61c52c/research/elliptic-level11-equal-price-sector-gauge-isometry.md) is another example where the relation among three observations decides what the separate minima miss. No unrestricted six-erasure length bound follows from this carrier calculation.
