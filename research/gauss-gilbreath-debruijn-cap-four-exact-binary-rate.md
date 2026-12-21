# The cap-four binary-background rate is exactly p^(3/4)(1-p)^(1/4)

Use the memory-three source from the [two-spike cap-four separation](https://github.com/eliottcassidy2000/math/blob/13b462f73a54f2b1e0e49607c91f716f4535a109/research/gauss-gilbreath-cap-four-arbitrary-height-markov-separation.md). The preferred cycle emits w=10001011, all eight length-three contexts occur, each preferred transition costs probability p>1/2, and each other one costs 1-p. With arbitrary heights under cap four the rate is p from the explicit two-spike witness. With one boundary spike and binary background the rate is exactly p^(3/4)(1-p)^(1/4).

For a binary-background survivor, the Newton column has at most two ones, so its full gate tape is an XOR of at most two unshifted Lucas masks. Divide the tape into aligned blocks of length eight. A block must be one of the four words 0, b_a, b_b, or b_a XOR b_b, where a,b in {0,...,7} are the low three bits of the two mask labels. The higher bits may switch each low mask on or off but never change a,b. Include single-mask cases by taking a=b. For each fixed pair build the directed four-state graph of these possible blocks, charging on an edge A->B the number of nonpreferred next bits among the eight bits of B, using the last three bits of A as preceding context. This actually relaxes all higher-bit and overlap conditions: every actual block tape gives an allowed four-state walk.

The exact finite check below shows minimum cycle mean at least two nonpreferred transitions per block for all 36 banks. Every walk decomposes into cycles and a residual path of at most three edges, so the nonpreferred fraction is at least 1/4-o(1) for any surviving word. Any incomplete first/last block contributes only O(1) to the log score. Polynomially many surviving words do not change this exponent. The four-period tape 0001, a single mask b_3, has exactly one nonpreferred transition per four and survives even at cap three, so equality follows.

```js
const w='10001011';
const pred={};
for(let i=0;i<8;i++)
 pred[Array.from({length:3},(_,j)=>w[(i+j)%8]).join('')]=+w[(i+3)%8];
const mask=a=>Array.from({length:8},(_,i)=>+((i&a)===a));
function cost(x,y) {
 const z=x.slice(-3).concat(y);
 return y.reduce((s,v,i)=>s+ +(pred[z.slice(i,i+3).join('')]!==v),0);
}
let tight=0;
for(let a=0;a<8;a++)for(let b=a;b<8;b++) {
 const A=mask(a),B=mask(b),S=[Array(8).fill(0),A,B,A.map((x,i)=>x^B[i])];
 const E=S.map(x=>S.map(y=>cost(x,y)));
 let atTwo=false;
 function check(Q) {
  const c=Q.reduce((s,x,i)=>s+E[x][Q[(i+1)%Q.length]],0);
  if(c<2*Q.length) throw Error("cycle below claimed mean");
  if(c===2*Q.length) atTwo=true;
  for(let x=0;x<4;x++)if(!Q.includes(x))check([...Q,x]);
 }
 for(let x=0;x<4;x++)check([x]);
 tight+=+atTwo;
}
if(tight!==8)throw Error("bank count");
```

This is a sharp separation within the certified lane experiment. It makes no assumption about the distribution of gates on prime gap rows.
