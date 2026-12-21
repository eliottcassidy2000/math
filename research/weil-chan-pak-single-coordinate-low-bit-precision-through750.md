# The full overlap usually needs the whole low-bit budget

The [five-type strong-probe precision table through 750 gates](https://github.com/eliottcassidy2000/abstract-structures/blob/cd6ccceac488255f39b2464616e9bd642e3b45f7/concepts/marked-path-jet-comparison/chan-pak-bare-probe-exact-precision-through-750.md) prices recovery of the entire histogram. For this same strong tournament family, **at every order 19 through 750, recovering any one of its five coordinates costs exactly as many trailing bits as recovering the whole histogram**. In particular the count of all-ones gates, the 23 coordinate, does not save a bit. This concerns trailing bits only; it does not supply the bit length or measure communication needed to compute the count.

## Coordinate-by-coordinate checks at small orders

In coordinate order (17,23,29,33,37), the minimum budgets for the actual collar count, without ignoring its two-path summand, are:

| Gates | Minimum trailing bits by coordinate |
|---|---|
| 1 | 4,2,7,4,7 |
| 2 | 9,6,9,9,9 |
| 3 | 10,9,10,10,10 |
| 4 | 11,9,11,11,11 |
| 5 | 11,11,11,11,11 |
| 6 | 11,15,11,15,15 |
| 7–11 | 14,15,14,15,15 |
| 12 | 16,16,16,16,16 |
| 13 | 19,16,19,19,19 |
| 14–18 | 19,18,19,19,19 |
| 19–22 | 19,19,19,19,19 |

The replay groups the exact sums by their low residues and marks independently which coordinates vary within each fibre. For example, the first 19-bit histogram threshold at 13 gates is driven by a collision with **unchanged 23 coordinate**, so the overlap itself needs only 16 bits there.

## One full-support witness per later plateau

The upper bounds are inherited from the pinned table above. For each range the listed signed difference has nonzero entries in all five positions, positive mass equal to the left endpoint, and a collision at one fewer bit than the full threshold:

| Gates | Bits needed | Colliding difference at one fewer bit |
|---|---:|---|
| 23–26 | 20 | (7,2,14,−5,−18) |
| 27–45 | 25 | (25,2,−12,−3,−12) |
| 46–91 | 30 | (6,40,−1,−8,−37) |
| 92–183 | 31 | (12,80,−2,−16,−74) |
| 184–212 | 32 | (24,160,−4,−32,−148) |
| 213–265 | 34 | (95,26,−124,−89,92) |
| 266–457 | 36 | (60,−42,206,−98,−126) |
| 458–511 | 40 | (106,202,−173,150,−285) |
| 512–750 | 42 | (271,−252,−248,241,−12) |

At these widths the two-path term is divisible by 2^(3m), well beyond the precisions in question. Each witness therefore gives two actual gate histograms with the same reported bits and a difference at **every** coordinate. Add common 17-gates to pad up to any larger width in the same range. The replay checks the congruences directly by multiplying the positive and negative factors separately; it need not rerun the global collision search.

## Parity is the only overlap information that has a fixed bit budget at all orders

The collar count is (-1)^b modulo four for b the number of 23-gates: the other four factors are 1 modulo four. Hence two bits recover overlap parity at every width, and one cannot (all counts are odd).

Conversely, fix any trailing precision k and any two nonnegative overlaps b,b' with the same parity. The fraction (23/37)^(b−b') lies in the subgroup 1 mod 4 of the odd residues mod 2^k. The fraction 17/37 is 5 mod 8. Its powers exhaust 1 mod 4: repeated squaring raises its difference-from-one valuation by exactly one at each step, giving order 2^(k−2) for k>=2. There is therefore an integer difference in the 17-coordinate that cancels the fraction, while the 37-coordinate balances the total number of gates. The positive and negative parts yield two histograms, then common 23-gates adjust their overlaps to b,b' and common 37-gates pad to any sufficiently large equal width. The collar's correction is then zero mod 2^k. In particular no fixed number of trailing bits can recover overlap modulo four uniformly. This is a finite-order fact about this gate-product family, not a claim about arbitrary tournament counts.

```js
function low(m){
 const A=[17n,23n,29n,33n,37n],P=[224n,272n,320n,360n,376n], powers=B=>B.map(x=>Array.from({length:m+1},(_,j)=>x**BigInt(j))), a=powers(A), f=powers(P);
 const W=[];for(let i=0;i<=m;i++)for(let j=0;j<=m-i;j++)for(let k=0;k<=m-i-j;k++)for(let l=0;l<=m-i-j-k;l++){
 const e=[i,j,k,l,m-i-j-k-l],get=b=>e.reduce((s,x,t)=>s*b[t][x],1n);
 W.push([get(a)+get(f),e]);
 }
 const ans=Array(5).fill(0);
 for(let l=0;ans.includes(0);l++){
 const M=(1n<<BigInt(l))-1n,rec=new Map();let diff=0;
 for(const [h,e] of W){const k=h&M,x=rec.get(k);if(!x){rec.set(k,e);continue;}
 for(let j=0;j<5;j++)if(e[j]!==x[j])diff|=1<<j;}
 for(let j=0;j<5;j++)if(!ans[j]&&!(diff>>j&1))ans[j]=l;
 }
 return ans;
}
const ref=[[4,2,7,4,7],[9,6,9,9,9],[10,9,10,10,10],[11,9,11,11,11],[11,11,11,11,11],[11,15,11,15,15],[14,15,14,15,15],[14,15,14,15,15],[14,15,14,15,15],[14,15,14,15,15],[14,15,14,15,15],[16,16,16,16,16],[19,16,19,19,19],[19,18,19,19,19],[19,18,19,19,19],[19,18,19,19,19],[19,18,19,19,19],[19,18,19,19,19],[19,19,19,19,19],[19,19,19,19,19],[19,19,19,19,19],[19,19,19,19,19]];
for(let m=1;m<=22;m++)if(JSON.stringify(low(m))!==JSON.stringify(ref[m-1]))throw Error("coordinate");
for(const [m,k,e] of [[23,19,[7,2,14,-5,-18]],[27,24,[25,2,-12,-3,-12]],[46,29,[6,40,-1,-8,-37]],[92,30,[12,80,-2,-16,-74]],[184,31,[24,160,-4,-32,-148]],[213,33,[95,26,-124,-89,92]],[266,35,[60,-42,206,-98,-126]],[458,39,[106,202,-173,150,-285]],[512,41,[271,-252,-248,241,-12]]]){
 const q=(1n<<BigInt(k))-1n,A=[17n,23n,29n,33n,37n];
 if(e.includes(0)||e.reduce((s,x)=>s+x,0)!==0||e.reduce((s,x)=>s+Math.max(0,x),0)!==m)throw Error("mass");
 const p=s=>e.reduce((u,x,j)=>u*A[j]**BigInt(Math.max(0,s*x))&q,1n);
 if(p(1)!==p(-1))throw Error("congruence");
}
```
