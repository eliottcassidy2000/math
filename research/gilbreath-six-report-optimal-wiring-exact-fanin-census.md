# The seven-cell/six-report Gilbreath device has exactly 42 wirings

The [mixed-fault middle point](https://github.com/eliottcassidy2000/math/blob/a1f1e729da4287f3b9ff601239c7577e1544ced6/research/gilbreath-seven-cells-six-xors-full-mixed-fault-frontier.md) uses seven physical cells and six XOR reports to tolerate one bad cell plus one independent bad report. Count report order as irrelevant and physical cell positions as named.

**Result.** Each of the six working seven-cell selections has **one** possible kernel and exactly **seven** encoders, for **42** in total. On each sensor selection exactly one encoder minimizes total input incidences to **21**, and exactly the same encoder uniquely minimizes the widest XOR to **five cells**. All other encoders on that selection have a seven-input XOR. This measures wiring incidences and fan-in, not the gate count when intermediate XORs can be shared.

## Why there are only seven encoders per kernel

The previous result forces rank three and shows that the allowed-discard set W has size at most 30. The kernel has size 16. If the image contained a nonzero word of weight at most two, its 16-preimage coset would also have to be in W, which is too small. Thus the image is a binary linear [6,3,≥3] code. Add the overall parity coordinate, making a binary length-seven code with eight words and mutual distances at least four. Each coordinate contributes at most 16 to the sum of the 28 unordered distances, while the lower bound is 28·4=112. Hence every distance is four and every coordinate is balanced.

In functional terms, this extended code must use each nonzero functional on the three-dimensional quotient once. Indeed, if n_f is the count of coordinate functional f, every nonzero input x has exactly four evaluations equal to one, and there are seven coordinate evaluations. Walsh inversion of the sums Σ_f n_f·(−1)^(f(x)) gives n_0=0 and n_f=1 for every nonzero f. Delete any one of the seven to get the desired code of length six. Consequently for each valid kernel an unordered encoder is simply the choice of which of the seven nonzero quotient functionals to omit. If report positions are labeled there are 7·6!=5040 encoders per kernel.

## Exact incidence count

The six sensor banks in the source numbering and their minimum-incidence six-row masks, restricted to the listed cells in order:
```
0,2,4,5,8,12,13    26,36,62,65,91,101
0,1,4,8,9,12,13    26,36,62,65,91,101
0,3,4,5,11,12,13   26,36,62,65,91,101
0,3,4,6,12,13,14   20,33,53,74,94,107
0,1,4,7,12,13,14   20,33,53,74,94,107
0,2,4,10,12,13,14  20,33,53,74,94,107
```
In every case the omitted row is the all-seven XOR. Every sensor is used by four of the seven nonzero functionals (the all-seven row shows that none is invisible). Hence the total would be 28 and the minimum after omission is 28−7=21. The remaining six rows have weights 2,2,3,4,5,5 in some order. The seven encoder incidence totals on each bank are 21,23,23,24,25,26,26.

To verify kernel uniqueness, reuse D,P,pc from the [raw replay](https://github.com/eliottcassidy2000/math/blob/58bf752a739e77961ec09ee693aa460157a9bc5a/research/fermat-gilbreath-eleven-site-gap-budget-deep-read.md). The earlier seven-cell frontier tested whether any kernel exists; this replay canonicalizes all kernels by their sorted members:
```js
let count=0;
for(let s=0;s<1<<15;s++){
 if(pc(s)!==7||P.some(p=>pc(p[2]&s)<3))continue;
 const I=D.map((_,i)=>i).filter(i=>s>>i&1);
 const X=P.map(p=>I.reduce((z,i,j)=>z|(((p[2]>>i)&1)<<j),0));
 const F=new Set(X.flatMap(x=>Array.from({length:128},(_,y)=>y)
      .filter(y=>pc(y)<=2).map(y=>x^y)));
 const W=Array.from({length:128},(_,i)=>i).filter(i=>!F.has(i));
 if(W.length<16)continue;
 const K=new Map();
 function visit(lo,H){
  if(H.length===16){const Z=[...H].sort((a,b)=>a-b);K.set(Z.join(),Z);return;}
  for(let i=lo;i<W.length;i++)if(!H.includes(W[i])){
   const N=H.map(x=>x^W[i]);if(N.every(x=>!F.has(x)))visit(i+1,H.concat(N));
  }
 }
 visit(1,[0]);
 if(!K.size)continue;count++;
 if(K.size!==1)throw Error("kernel");
 const A=[...K.values()][0];
 const R=Array.from({length:127},(_,i)=>i+1).filter(i=>A.every(a=>!(pc(i&a)&1)));
 if(R.map(pc).sort((a,b)=>a-b).join()!=="2,2,3,4,5,5,7")throw Error("wiring");
}
if(count!==6)throw Error("banks");
```

Compare the [Golay overlap bank](https://github.com/eliottcassidy2000/math/blob/aff5aa9b244f40c7801589e3603ec1895d9a6ff3/research/rule90-golay-overlap-parity-sharp-fixed-adaptive-phase-banks.md), where rank and physical counts likewise differ, and the [Paley dual-cycle observer](https://github.com/eliottcassidy2000/math/blob/35004d59718cf3c9f336648fe70f492e00a5cfb1/research/paley-seven-sparse-shared-edge-winding-bank-sharp-frontier.md), where many optimal banks do not identify the same raw object. Here kernel uniqueness fixes the abstract information but leaves a genuine choice of physical wiring. The count 42 has no inferred association with Catalan 42.
