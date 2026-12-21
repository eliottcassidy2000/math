# Exact cap-four Markov rate for the de Bruijn separation example

In [Gauss's cap-four separation](https://github.com/eliottcassidy2000/math/blob/13b462f73a54f2b1e0e49607c91f716f4535a109/research/gauss-gilbreath-cap-four-arbitrary-height-markov-separation.md), the preferred cyclic gate word is 10001011, with edge probability p>1/2 in each of the eight memory-three contexts and probability 1-p for the other edge. The arbitrary-height cap-four exponent is p. In the binary-background spike model the **exact** exponent is p^(3/4)(1-p)^(1/4), improving the previous upper bound p^(7/8)(1-p)^(1/8).

A periodic binary-background tape has at most two unshifted Newton masks. Split it into aligned blocks of size eight, repeating the period if necessary to reach that size. For each of its two indices, the low three bits fix a mask b_k on a block, and the higher bits decide whether it is on or off in that block. Thus after fixing k,l in {0,...,7}, every block is one of 0,b_k,b_l,b_k XOR b_l. We relax the actual high-bit constraints and allow arbitrary cyclic arrangements of those four blocks. Score the edge from block a to block b by the number of nonpreferred transitions starting in a; all required look-ahead fits in b. The resulting four-vertex directed graph permits loops. Each of the 36 unordered pairs k,l gives a minimum simple-cycle mean at least 2 nonpreferred transitions per block. Since any closed walk decomposes into simple cycles, every admissible tape pays at least 1/4 per site. The same estimate, up to O(1) edge effects, holds for arbitrary long finite tapes by removing a residual path of length at most three blocks. The polynomial count used in Gauss's note gives the upper exponent. A single mask b_3 repeats 0001, uses only one allowed charge, and pays exactly one transition per four sites. It realizes the lower exponent.

The complete finite check is below. Duplicate block labels (when k=l) are retained without affecting the conclusion. No random sampling or assumed cutoff in the high bits is involved.

```js
const preferred=[1,0,1,1,0,1,0,0];
const cost=(a,b)=>{
  const t=a.concat(b);
  let d=0;
  for(let i=0;i<8;i++)
    d+=Number(preferred[4*t[i]+2*t[i+1]+t[i+2]]!==t[i+3]);
  return d;
};
for(let k=0;k<8;k++) for(let l=k;l<8;l++){
  const w=Array.from({length:4},(_,s)=>Array.from({length:8},(_,i)=>
    Number(Boolean(s&1)&&(i&k)===k)^Number(Boolean(s&2)&&(i&l)===l)));
  const g=w.map(a=>w.map(b=>cost(a,b)));
  function check(start,v,d,len,seen){
    if(d+g[v][start]<2*(len+1)) throw Error([k,l,start,v]);
    for(let n=0;n<4;n++) if(!(seen>>n&1))
      check(start,n,d+g[v][n],len+1,seen|(1<<n));
  }
  for(let s=0;s<4;s++) check(s,s,0,0,1<<s);
}
if(cost([0,0,0,1,0,0,0,1],[0,0,0,1,0,0,0,1])!==2) throw Error("witness");
```

This is the exact rate in the certified spike comparison, not a claim about prime-gap statistics.
