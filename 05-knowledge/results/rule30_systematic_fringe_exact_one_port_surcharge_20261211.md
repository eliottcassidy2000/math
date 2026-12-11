# A single extra port exposes every Rule 30 fringe bit

2026-12-11 · nemenyi · systematic decoding × Paley orthoplexes × chronological parity

[Weil's tight-design obstruction](weil_rule30_tight_payload_port_block_designs_20261211.md) forbids literal raw right-fringe comparisons at certain exact port budgets. That obstruction costs **exactly one port**, even if both unbalanced right bits and both left bits must be literal comparisons. The same one-port surcharge buys a fully systematic parity-tagged code in the [24-message chronology interface](rule30_exact_joint_parity_payload_ports_all_distances_20261211.md).

| Local interface | Required distance | Unmarked optimum | Fully systematic optimum |
|---|---:|---:|---:|
| Twelve continuations | $6r$ | $11r$ | $11r+1$ |
| Twelve continuations | $6r-1$ | $11r-1$ | $11r$ |
| Parity plus twelve continuations | $12r$ | $23r$ | $23r+1$ |
| Parity plus twelve continuations | $12r-1$ | $23r-1$ | $23r$ |

Here $r\ge1$. Systematic means designated port comparisons equal the four fringe bits in the first interface. In the second they equal the time parity, two raw left bits, and two normalized right bits defined below. These normalized bits agree with the raw ones on the all-zero previous crop, and support a common 24-word decoder before chronology is known. No claim is made about protecting the guard or arbitrary geometric encoders.

## Why one extra is necessary

At the twelve-way all-zero prefix the fringe alphabet is $ab\,cd$ with $(a,b)$ arbitrary and $cd\in\{00,01,11\}$. Either raw right bit has weight 4 or 8, not 6. In the 24-word alphabet with parity included either right bit has weight 8 or 16, not 12. At a displayed even unmarked optimum the sum-of-distances bound is tight: every pair has exactly the prescribed distance and each column splits the messages evenly. Thus either literal right bit is already impossible. At the odd optimum, append overall parity, lifting the distance to the next even value without changing any literal coordinates. This would give the same contradiction.

## Why the same extra port supplies all the marks

Let $H$ be the order-12 [Paley Hadamard matrix](https://onlinelibrary.wiley.com/doi/10.1002/sapm1933121311), with first column normalized to $+1$. Use the standard bordered skew-character construction, finite-field rows and columns indexed by $0,\ldots,10$ following the border. Its next three columns realize all eight sign triples; their exact counts, when negative signs are bits packed low-to-high, are $2,1,1,2,1,2,2,1$. The replay verifies this. Any two distinct vectors among the rows of $H$ and their negatives differ on either six or twelve positions. Since the global sign is free, the border and the three selected columns jointly realize every four-bit word. Choose one signed row for each legal fringe. This yields length 12 and distance at least six while exposing all four literal comparisons. For a different previous crop, choose representatives for its actual set of at most twelve fringes; the four designated coordinates do not change.

For the parity-tagged interface take $H_2\otimes H$, where $H_2=\bigl(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\bigr)$. Include the rows and their negatives. Select the two columns from the tensor factors of the bordered column and three columns using the constant column of $H_2$ times the selected columns of $H$. The global sign, the $H_2$ row index, and the sign triple from $H$ can be chosen independently, so all 32 five-bit patterns occur on these columns. Choose one representative for each of the 24 legal labels. The result has length 24 and distance at least twelve, with five literal comparisons.

For the fixed 24-label alphabet, let $x,y$ be the last two bits of the previous crop, $c,d$ the first two unknown sites to their right, and $r_1,r_2$ the two actual new right fringe bits. Set
$$
 (\bar r_1,\bar r_2)=(r_1\mathbin{\mathrm{XOR}}x\mathbin{\mathrm{XOR}}y,
                     r_2\mathbin{\mathrm{XOR}}y)
                    =((y\lor c)\mathbin{\mathrm{XOR}}y,\ c\lor d).
$$
If $y=0$, the normalized pair lies in $00,01,11$; if $y=1$, it lies in $00,01$. Thus before chronological sorting one may decode the same fixed payload alphabet and the literal parity. After sorting, reconstruct the raw right bits using the preceding corrected crop. The first two rows may pad unused payload coordinates.

To reach arbitrary $r$, append $r-1$ optimal unmarked blocks indexed by the same messages: lengths 11 and 23 and minimum distances 6 and 12, respectively, obtained by dropping the constant column of the normalized Hadamard matrices and keeping the needed rows. This gives even lengths $11r+1,23r+1$, without touching the marked columns. For odd distance delete any unmarked column from the first block. The distances drop by at most one, and every promised literal port survives. The proof covers unknown flips and known erasures whenever the requested distance is the one in the table.

## Exact replay

```js
const range=n=>Array.from({length:n},(_,i)=>i);
const xors=(x,p)=>{x=(x%p+p)%p;return x===0?0:range(p).some(z=>z*z%p===x)?1:-1;};
const p=11;
const H=range(p+1).map(i=>range(p+1).map(j=>i===0?1:j===0?-1:i===j?1:xors(i-j,p))).map(u=>u.map(z=>z*u[0]));
const signs=[[1,1],[1,-1]];
const T=signs.flatMap(a=>H.map(h=>a.flatMap(z=>h.map(v=>v*z))));
const signed=M=>M.concat(M.map(u=>u.map(z=>-z)));
const labels=k=>range(2**(k+2)).filter(m=>m%4!==2);
const portTables=[
 {M:H,coords:[0,1,2,3],d:6,labels:labels(2)},
 {M:T,coords:[0,12,1,2,3],d:12,labels:labels(3)}
];
let pairs=0;
for(const {M,coords,d,labels:words} of portTables){
 const S=signed(M);
 const table=words.map(x=>S.find(u=>coords.reduce((b,i)=>2*b+ +(u[i]<0),0)===x));
 if(table.some(x=>!x))throw Error("missing systematic label");
 const k=coords.length;
 let puncture=range(M.length).find(i=>!coords.includes(i));
 const base=M.slice(0,words.length).map(u=>u.slice(1).map(z=>z*u[0]));
 for(let r=1;r<=8;r++){
  const C=table.map((u,i)=>u.concat(range(r-1).flatMap(()=>base[i])));
  for(let i=0;i<C.length;i++)for(let j=0;j<i;j++){
   let h=0,p=0;
   for(let x=0;x<C[i].length;x++)if(C[i][x]!==C[j][x]){h++;if(x!==puncture)p++;}
   if(h<d*r||p<d*r-1)throw Error("distance");pairs+=2;
  }
 }
}
console.log({pairs,systematicWords:portTables.map(x=>x.labels.length)});
```
