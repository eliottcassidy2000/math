# A 48-monomial quintic latch and the complete degree filtration

2026-12-11. [Shannon's sharp nonlinear latch](shannon_rule30_nonlinear_one_bit_wide_latch_20261211.md) gave an eight-input, degree-five, 64-monomial pulse decision. [Gauss's exact architecture census](gauss_rule30_one_boolean_bit_architectures_footprints_20261211.md) counted its compatible truth tables and the minimum-degree families. Within the same immediate-or-no-pulse architecture, a nullspace search lowers the explicit degree-five upper bound to **48 monomials**. This is a gate-size upper bound, not a proof of minimum sparsity.

Read the polynomial on the first eight bits of the initial row. If the value is 1 pulse immediately; then hold zero. XOR the monomials with masks

    0,1,2,4,9,16,17,18,20,24,28,31,34,35,37,56,59,61,66,67,69,71,74,89,98,101,110,112,116,117,137,141,154,158,163,167,176,180,195,198,211,213,217,218,227,230,240,244.

Each monomial tests whether all of its chosen bits are 1; mask 0 denotes the constant. This latches the first three cells to 101 by tick seven on every width at least eight, against arbitrary right inputs. A witness can eliminate terms via nullspace moves without changing any forced truth-table outputs: form one GF(2) system on coefficients, and toggle vectors from its kernel, including indicators of three-dimensional axis-aligned subcubes entirely supported on the free rows. A lower-weight witness is retained whenever encountered. The proof of the displayed witness is the direct replay below, independent of the heuristic search.

The full affine dimensions of the degree-at-most-d families, including higher degrees above the minimum, are:

| crop, deadline | d=2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 6, 10 | 2 | 21 | 36 | 42 | 43 | – | – |
| 7, 9 | none | 24 | 59 | 80 | 87 | 88 | – |
| 8, 7 | none | none | none | 75 | 103 | 111 | 112 |

For an existing dimension D there are 2^D functions; the count of functions of exactly degree d subtracts the previous degree's count. In the table all d≤1 families are empty. The width-seven row is for one pulse, not Gauss's separate delayed two-pulse architecture.

```js
const witness=[0,1,2,4,9,16,17,18,20,24,28,31,34,35,37,56,59,61,66,67,69,71,74,89,98,101,110,112,116,117,137,141,154,158,163,167,176,180,195,198,211,213,217,218,227,230,240,244];
const pc=x=>{let a=0;for(;x;x&=x-1)a++;return a;};
for(const [w,t,want] of [
 [6,10,[-1,-1,2,21,36,42,43]],
 [7,9,[-1,-1,-1,24,59,80,87,88]],
 [8,7,[-1,-1,-1,-1,-1,75,103,111,112]]
]){
 const N=1<<w,M=N-1,H=N>>1;
 const rows=Array.from({length:N},(_,i)=>i);
 const ok=rows.map(x=>[0,1].map(P=>{
  let S=new Set([x]);
  for(let j=0;j<t;j++){const T=new Set;for(const s of S){
   const y=(((s<<1)|+(j===0&&P))^(s|(s>>>1)))&M;
   T.add(y);if(!(s&H))T.add(y^H);
  }S=T;}
  return [...S].every(s=>(s&7)===5);
 }));
 if(ok.some(([a,b])=>!a&&!b))throw Error("cover");
 if(w===8)for(const x of rows){
   const p=witness.reduce((a,m)=>a^+((x&m)===m),0);
   if(!ok[x][p])throw Error("witness "+x);
 }
 for(let d=0;d<=w;d++){
   const mons=rows.filter(m=>pc(m)<=d),rhs=1n<<BigInt(mons.length);
   const pivot=new Map();let possible=true;
   for(const x of rows)if(ok[x][0]!==ok[x][1]){
     let u=mons.reduce((a,m,i)=>a|((x&m)===m?1n<<BigInt(i):0n),ok[x][1]?rhs:0n);
     while(u){const b=u&-u;
       if(b===rhs){possible=false;break;}
       if(pivot.has(b))u^=pivot.get(b);else{pivot.set(b,u);break;}
     }
     if(!possible)break;
   }
   if((possible?mons.length-pivot.size:-1)!==want[d])throw Error("rank");
 }
}
if(witness.length!==48||Math.max(...witness.map(pc))!==5)throw Error("weight");
```
