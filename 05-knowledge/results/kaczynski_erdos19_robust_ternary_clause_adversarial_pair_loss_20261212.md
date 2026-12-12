# A ternary clause that survives adversarial erasure of one eighth of the host pairs

2026-12-12. In the physical mate-loss port model, [Euler's arbitrary-erasure equality selector](https://app.slack.com/archives/C0CR5PHT4LR/p1797037479263529) has a genuinely ternary counterpart. This is a local robust relation, not a global hardness or geometry result for arbitrarily routed clause inputs.

For any integers \(a\ge1\), \(1\le e\le a\), take \(h=8a\) physical reflection pairs and three independent bit reads with signed offsets
\[
 d_1/a\in\{-6,-5\},\qquad d_2/a\in\{-2,-1\},\qquad d_3/a\in\{2,3\}.
\]
Their request multiplicities are
\[
 (4a-2e,\ 2a+2e,\ 10a-4e).
\]
The requests can be placed **after every erasure of up to \(e\) whole pairs, losing both sockets and mates**, exactly for the seven input patterns other than \((-6,-2,3)\) in the normalized offsets. The failure is not witnessed by a prescribed erasure pattern built into the input. No pair is pre-erased.

## Exact finite transfer

A retained pair index is \(i\in\{0,\ldots,h-1\}\). Its two socket labels for a signed offset \(d\) need retained mates at \(i-d\) or \(i+d\), respectively. Test Hall by subsets of the three types, taking all their copies. Since each \(d\) is a multiple of \(a\), a host splits into \(a\) independent copies of the eight-pair table. For an eight-pair subhost, let \(C_S(0)\) be the socket union for type subset \(S\) without erasure and let \(C_S(q)\) be its minimum with \(q\) whole pairs erased. The finite table below gives uniform lower bounds on \(C_S(0)\) and upper bounds on \((C_S(0)-C_S(q))/q\). The masks use input types numbered \(1,2,3\); the last good row excludes the single forbidden input.

| Type subset | Minimum \(C_S(0)\) | Maximum loss per erasure |
|---|---:|---:|
| 1 | 4 | 2 |
| 2 | 12 | 4 |
| 1,2 | 12 | 4 |
| 3 | 10 | 4 |
| 1,3 | 14 | 5 |
| 2,3 | 16 | 6 |
| 1,2,3, good inputs | 16 | 4 |
| 1,2,3, forbidden input | 16 | 5 |

The total over the subhosts is at least \(a C_0-e\,\mathrm{rate}\) even when several erasures concentrate in one residue. Compare with the demands: the two-request sums for masks \(\{1,2\},\{1,3\},\{2,3\}\) are \(6a,14a-6e,12a-2e\), respectively, and the total is \(16a-4e\). Every good input therefore meets every Hall test since \(e\le a\). At the forbidden input a single erasure in the eight-pair table loses exactly five sockets at its worst index. Erasing once in each of \(e\) different residues leaves exactly \(16a-5e\) in the full union, fewer than the total demand. All proper subsets still meet Hall. The finite table checks every erasure count, not just isolated single erasures; without that check the scaling argument would not follow.

At unit scale the offsets come from three consecutive four-unit odd-pivot blocks with numerical pivots \(-8,-4,0,4\) and a common source at 0. Read the second interior rank in each block. The two positions for the toll before this read can be distinguished by a separate one-sign guard across the first gap: with five host pairs and three requests at that positive offset, robustness to one erasure admits offset 1 but not 2. This leaves two adjacent toll positions and one read value per bit. The scaled theorem treats the three offset inputs as specified; it does not claim wires for arbitrary nonlocal occurrence patterns.

## Eight-pair finite certificate

```javascript

function capacities(h,e,ds){
 let full=[...Array(h).keys()]; let masks=[];function go(i,E){if(E.length===e){masks.push(new Set(E));return;}for(let j=i;j<=h-e+E.length;j++)go(j+1,[...E,j]);}go(0,[]);
 return Array.from({length:1<<ds.length},(_,s)=>Math.min(...masks.map(E=>{let n=0;for(let i of full)if(!E.has(i))for(let d of [-1,1])if(ds.some((x,k)=>(s>>k&1)&&i+x*d>=0&&i+x*d<h&&!E.has(i+x*d)))n++;return n;})));
}

const mins=Array(8).fill(99),rates=Array(8).fill(0);
for(let z=0;z<8;z++){
  const ds=[-6+(z&1),-2+(z>>1&1),2+(z>>2&1)];
  const C=Array.from({length:9},(_,q)=>capacities(8,q,ds));
  for(let s=1;s<8;s++){
   if(s===7&&z===4){if(C[0][s]!==16||C[1][s]!==11)throw Error("bad extremum");
     for(let q=1;q<=8;q++)if(C[0][s]-C[q][s]>5*q)throw Error("bad rate");
   }else{
     mins[s]=Math.min(mins[s],C[0][s]);
     for(let q=1;q<=8;q++)rates[s]=Math.max(rates[s],(C[0][s]-C[q][s])/q);
   }
  }
}
if(mins.slice(1).join()!=="4,12,12,10,14,16,16" ||
   rates.slice(1).join()!=="2,4,4,4,5,6,4")throw Error("table");
console.log(mins.slice(1),rates.slice(1));

```
