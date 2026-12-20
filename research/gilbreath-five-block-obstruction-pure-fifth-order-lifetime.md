# The two prime switches create a pure fifth-order Gilbreath defect

In [Gauss's five-block witness](https://github.com/eliottcassidy2000/math/blob/071e0363f23829705db5f2ec33b7df91cbb36c22/research/gauss-row174-double-replacement-five-block-witness.md), label the five displayed balanced blocks by bits 0,…,4. The larger two-replacement panel passes each block separately as a local path. All choices rejoin the same prime endpoints.

The exact difference depths on all 32 combined tapes are now known. The largest healing depth for a **proper** subset is 167; the five-way combination heals only at **177**. At row 174 the altered full combination differs from the actual at two columns, 3,598,628 and 3,598,630, both by +2. No other subset differs at either column or elsewhere. Hence throughout rows 167 through 176 every nonzero difference is literally a multiple of the Boolean monomial b_0 b_1 b_2 b_3 b_4. It is not an approximation by pair interactions.

The single block healing times are 64,64,95,126,89. Thus the independent maximum 126 underprices composition by 51 rows. The full fifth-order mixed difference first becomes nonzero at row 34, attaining absolute coefficient 22 at row 68, and survives to row 176. All proper subfamilies have healed by 167. The two row-174 defects are exactly the terminal fifth-order direction which lower-order block audits miss.

For clarity, the factor sets of the five blocks (for their displaced composites) are
```
{41,389,3803}
{1201,50503}
{227,267199}
{7,347,1021,24971,59407}
{7,13,4157,14591,4665751,8664961}
```
Only the last block needs both 7 and 13 removed; its nonbinary effect nevertheless needs all five selected paths. Thus the obstruction is not localized to an individually bad block.

## Exact replay

The original local witness supplies p[3598628]=60653419 as a verification coordinate. Generate 200 earlier primes and 200 trailing primes beyond its 175-gap support so that every modified input cone through row 177 is contained. For each subset compute exact integer absolute differences and compare the entire local row, not just the original witness apex. Equality once attained persists. Compute the mixed difference by inclusion-exclusion over the 32 choices:
```js
const result=(()=>{
const L=3598628,p0=60653419,W=200,N=175+2*W,blocks=[[3598667,[9,3,18]],[3598670,[7,29,1]],[3598673,[5,75]],[3598684,[7,12,6,6]],[3598698,[3,18,12,6]]];
const small=[];for(let n=2;n<7900;n++)if(small.every(p=>p*p>n||n%p))small.push(n);
const prime=n=>n>1&&small.every(p=>p*p>n||n%p);
let p=p0,P=[p];for(let j=0;j<W;j++){p-=2;while(!prime(p))p-=2;P.unshift(p);}p=p0;
while(P.length<=N){p+=2;while(!prime(p))p+=2;P.push(p);}
const raw=Uint8Array.from({length:N},(_,j)=>(P[j+1]-P[j])/2),rows=[raw.slice()];
for(let t=1;t<=W;t++){const q=rows.at(-1),r=new Uint8Array(q.length-1);for(let i=0;i<r.length;i++)r[i]=Math.abs(q[i]-q[i+1]);rows.push(r);}
let reports=[],maps=[],values=[];
for(let m=0;m<32;m++){
 let x=raw.slice();for(let b=0;b<5;b++)if(m>>b&1)x.set(blocks[b][1],blocks[b][0]-L+W);
 let heal=m?null:0,hot=[],first=[],diffCount=[],R=[];
 for(let t=1;t<=W;t++){for(let j=0;j<N-t;j++)x[j]=Math.abs(x[j]-x[j+1]);let diff=[];for(let j=0;j<N-t;j++)if(x[j]!==rows[t][j])diff.push([L-W+j,x[j],rows[t][j]]);if(heal===null&&!diff.length)heal=t;
 R[t]=diff;if(t===174)hot=diff;if(t===174&&x[W]!==rows[t][W])first.push(x[W]);diffCount[t]=diff.length;
 }
 reports.push({m,heal,hot,apex:first});maps.push(diffCount);values.push(R);
}
return {reports,maps,values};
})();
if(result.reports.at(-1).heal!==177 || Math.max(...result.reports.slice(0,-1).map(x=>x.heal))!==167 ||
 String(result.reports.at(-1).hot.flat())!=="3598628,2,0,3598630,2,0")
 throw Error("healing");
let mixed=[];
for(let t=1;t<=200;t++){
 let m=new Map();
 for(let s=0;s<32;s++){
  let sign=s.toString(2).replaceAll("0","").length%2?1:-1;
  for(const [j,a,b] of result.values[s][t])m.set(j,(m.get(j)??0)+sign*(a-b));
 }
 let v=[...m.values()].filter(x=>x!==0);if(v.length)mixed.push([t,Math.max(...v.map(Math.abs))]);
}
if(mixed[0][0]!==34||mixed.at(-1)[0]!==176||Math.max(...mixed.map(x=>x[1]))!==22)
 throw Error("mixed derivative");
```

This is a direct transfer of the Rule-30 mixed-response idea, the marked first-hit/first-return distinction from Collatz, and the absolute-shtuka coherence-versus-cost warning: five independently legal modifications can generate a late defect with no proper-subfamily witness. The result concerns the named finite five-block family and does not claim that five edits are necessary among all possible obstructing tapes.
