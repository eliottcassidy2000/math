# A smaller calibrated literal Petersen bank from consecutive shifted orders

The [consecutive shifted multiples](https://github.com/eliottcassidy2000/math/blob/bc7d9954334c481c8c6b32352e86b7bac9bdc353/research/collatz-petersen-three-hundred-wrap-shifted-multiple-bank.md) give clean two-scale supports cheaply, with a second cell needed there for calibration. The [arbitrary calibrated bank](https://github.com/eliottcassidy2000/math/blob/55e751490e66653a70d7aaacbfd42deb9b688bb9/research/collatz-literal-any-finite-support-bank-calibrated-baseline.md) needs only one cell per edge but gives enormous constants. Combining the shifted orders with edge-specific multipliers gives an exactly calibrated one-cell-per-edge Petersen bank at wrap caps **107,217 on plus and 122,421 on minus**. These are upper bounds on the entire crop's cap, not minimality claims. The paired-cell caps 311/312 remain much smaller at the expense of two raw reads per derived edge.

Use the smaller orders m_i=a_i M−d_i of the consecutive bank, with a_i=297+i, d_i=i on plus and a_i=298+i, d_i=11−i on minus. Let M=UV with U=1 mod 1536 and V=±1 mod 1536 respectively, both tending to infinity nearly equally. For an edge ij use P=k a_i a_j M, a multiplier k chosen separately for that edge. For fixed k and sufficiently large M:
- At the two selected scales, the quotient in the smaller table is k times the other coefficient; in the larger table it is one less, because 0≤d_i<12.
- At every other scale a_l require a_l not to divide k a_i a_j. Both quotients there stabilize at floor(k a_i a_j/a_l).
- Choose those outsider quotient parities to equal the quotient parity on the clean branch at both selected scales (higher order on plus, lower on minus). Subtract that bit and the parity of P, both known for the physical query. This gives a calibrated edge check without knowing the hidden scale or using a second cell.

The explicit witnesses below factor k=h(k/h), giving a physical cell (a_i h U,a_j(k/h)V). The limit of squared crop divided by minimum order is bounded by R²/a_0 with R=5643 or 6040, yielding the quoted caps. Every listed product is distinct, every order remains in the actual merger progression, and the verification tests all 300 branch parities instead of merely their differences. This is a single-cell calibrated improvement, not a new lower bound or a claim about Collatz descent.

```js
const graphs=[{"s":1,"R":5643,"cap":107217,"P":[0,2,4,1,7,9,5,6,3,8],"out":[[0,2,114,19,1],[0,9,2,2,1],[6,9,98,14,1],[2,4,120,12,1],[2,5,100,10,1],[3,5,144,12,1],[1,4,100,10,1],[4,6,144,12,1],[6,8,196,14,1],[1,7,105,15,1],[1,3,150,15,1],[3,9,168,14,1],[0,7,304,19,1],[7,8,198,18,1],[5,8,98,14,1]]},{"s":-1,"R":6040,"cap":122421,"P":[0,1,2,3,6,9,4,8,5,7],"out":[[0,1,2,2,0],[0,9,120,12,0],[8,9,2,2,0],[1,2,2,2,0],[1,4,204,17,0],[4,5,2,2,0],[2,3,2,2,0],[2,8,120,12,0],[7,8,2,2,0],[3,6,208,16,0],[3,5,105,15,1],[5,9,152,19,0],[0,6,192,16,0],[6,7,2,2,0],[4,7,200,20,0]]}];
const E=[];for(let i=0;i<5;i++)E.push([i,(i+1)%5],[i,i+5],[i+5,(i+2)%5+5]);
for(const G of graphs){
 const s=BigInt(G.s),a=Array.from({length:10},(_,i)=>BigInt(i+(G.s===1?297:298)));
 const U=1536000001n,V=1536000000n+(s===1n?1n:1535n),M=U*V;
 const orders=a.map(t=>t*M-(s===1n?t-297n:309n-t));
 const crop=BigInt(G.R)*V;if(crop*crop>=BigInt(G.cap+1)*orders[0])throw Error("cap");
 const products=new Set();for(let e=0;e<15;e++){
  const [i,j,k,h,b]=G.out[e], A=a[i]*BigInt(h)*U,B=a[j]*BigInt(k/h)*V,P=A*B;
  if(A>crop||B>crop||A>=orders[0]||B>=orders[0]||products.has(P))throw Error("cell");
  products.add(P);
  const truth=E[e].map(v=>G.P[v]).sort((x,y)=>x-y).join();
  if(truth!==[i,j].join())throw Error("edge");
  for(let t=0;t<10;t++){const m=orders[t],clean=m+(s===1n?12n:0n),broken=m+(s===1n?0n:12n);
   if(Number(P/clean&1n)!==b||(Number(P/broken&1n)^b)!==+(t===i||t===j))throw Error("parity");
  }
 }
 console.log(G.s,G.cap,String(crop));
}
```
