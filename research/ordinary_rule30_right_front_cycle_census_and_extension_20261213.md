# Ordinary Rule 30: the Fibonacci reset count becomes a linear count, and short temporal periods have only one infinite front orbit

The [Fibonacci hole-clock census](https://github.com/eliottcassidy2000/abstract-structures/commit/61b70901e11f9f39e867ad4017f59a0a7461a4b6) describes the complement-reset rule, i.e. Rule 120 in the original frame. Ordinary Rule 30 instead sends the all-ones background to all zeros on the first tick. We keep ordinary Rule 30, a white exterior on the right, and shift the observation frame right at speed one. This is the right-justified geometry studied in [Rowland, Local Nested Structure in Rule 30](https://doi.org/10.25088/ComplexSystems.16.3.239), reflected there to the standard range [-2,0]. Here we count all initial strip states, not just the orbit of the single black cell.

Writing j≥0 for distance to the left from the moving right boundary, the map is

    x'_j = x_j XOR (x_(j−1) OR x_(j−2)),   x_(−1)=x_(−2)=0.

It is triangular and reversible. In a strip with x₀=1, the first bit is fixed; adding one more bit either preserves the old period or doubles it. All periods are powers of two.

## An exact time-history graph

For a period divisor t, let a,b be two adjacent t-bit temporal histories. To append the next history v, require its cyclic first difference to equal a OR b. It exists iff a OR b has even weight, and then there are two complementary choices. Take the graph of transitions (a,b)→(b,v), reachable from (0,all-ones). A walk of length n−1 is in bijection with initial words of width n, x₀=1, and period dividing t. The forward direction reads a genuine orbit. In reverse, the entire space-time strip satisfies the ordinary update, so reading time zero and iterating it gives exactly the same histories.

The finite reachable graph gives the following exact census. The cutoff is the first width from which the number stays at the shown constant; the replay verifies equality of *state-count vectors* at successive widths, a certificate that no later width changes the count.

| Period divisor t | Reachable history-pair states | Cutoff width | Anchored words at and above cutoff | Exact t-cycles at and above cutoff |
|---:|---:|---:|---:|---:|
| 2 | 7 | 3 | 4 | 2 |
| 4 | 11 | 4 | 8 | 1 |
| 8 | 35 | 6 | 32 | 3 |
| 16 | 67 | 7 | 64 | 2 |
| 32 | 2115 | 17 | 2112 | 64 |
| 64 | 171779 | 106 | 171776 | 2651 |

The last column subtracts the count at divisor t/2 and divides by t (for t=2 an anchored fixed word is possible only at width one).

**Actual replacement for 55 | 34.** In the width-12 strip without any prescribed leading bit, the ordinary rule has **21 two-cycles and 9 four-cycles**. In general, for n≥4 these counts are 2n−3 and n−3. Indeed every nonzero word has a unique rightmost 1; if its effective width is k, its period count belongs to the anchored width-k strip. Add the all-zero word and sum the anchored counts over k=1,…,n. The numbers of fixed points of the second and fourth iterates are 4n−4 and 8n−16, and exactly two words are fixed by one update. The reset strip has a genuinely different census.

## Exact infinite extension test through divisor 64

Prune each reachable pair graph by repeatedly deleting sinks. For every t=2,4,8,16,32,64, exactly the same five states survive when expressed intrinsically: the root, the two pairs (all-ones,A)/(all-ones,B), and the two phases (A,B)/(B,A) of a cycle, where A,B are complementary alternating t-bit histories. The only live branch is the initial choice of phase. The replay checks those edges, not just the count of live states. An infinite right-front strip of temporal period dividing 64 is therefore one of the two alternating tails behind its leading 1. They are the two phases of one period-two orbit. All other bounded-period finite fronts eventually cannot be continued at that divisor; the statement does not exclude larger temporal periods or imply periodicity of the usual single-seed infinite front.

## Replay

The code stores a temporal history in reverse time order, so forward time is a cyclic left rotation of its bit word. The inclusive XOR prefix of d=a OR b in that representation gives one derivative preimage if the final prefix parity is zero. The closure search and sink peeling are exact, and a direct time-iteration check covers all anchored words through the displayed small-width prefix of each table row.

```js
function model(t){
 const B=BigInt(t), mask=(1n<<B)-1n,key=(a,b)=>(a<<B)|b;
 const E=new Map(),S=[mask],seen=new Set(S);
 for(let j=0;j<S.length;j++){
  const k=S[j],b=k&mask,d=(k>>B)|b;
  let v=d;for(let h=1;h<t;h*=2)v^=(v<<BigInt(h))&mask;
  const ends=(v>>(B-1n))?[]:[key(b,v),key(b,v^mask)];
  E.set(k,ends);for(const l of ends)if(!seen.has(l)){seen.add(l);S.push(l)}
 }
 const rev=new Map(S.map(k=>[k,[]])),degree=new Map(S.map(k=>[k,E.get(k).length])),dead=S.filter(k=>!degree.get(k));
 for(const [k,es]of E)for(const l of es)rev.get(l).push(k);
 for(let i=0;i<dead.length;i++)for(const y of rev.get(dead[i])){degree.set(y,degree.get(y)-1);if(!degree.get(y))dead.push(y)}
 let A=0n;for(let i=0;i<t;i+=2)A|=1n<<BigInt(i);
 const C=A^mask, active=S.filter(k=>degree.get(k)>0);
 const live=new Map([[mask,[key(mask,A),key(mask,C)]],[key(mask,A),[key(A,C)]],[key(mask,C),[key(C,A)]],[key(A,C),[key(C,A)]],[key(C,A),[key(A,C)]]]);
 const ck=x=>{if(!x)throw Error("certificate")};
 ck(active.length===5 && active.every(k=>live.has(k) && live.get(k).length===degree.get(k)&&live.get(k).every(l=>E.get(k).includes(l))));
 let D=new Map([[mask,1n]]),prev=0n,first=0,counts=[];
 for(let n=1;n<=150;n++){
  let count=[...D.values()].reduce((a,b)=>a+b,0n);counts.push(count);
  if(count!==prev){first=n;prev=count;}
  let F=new Map;for(const [k,c]of D)for(const l of E.get(k))F.set(l,(F.get(l)??0n)+c);
  if(F.size===D.size&&[...D].every(([k,v])=>F.get(k)===v))return {t,states:S.length,first,strictStateStable:n,count:String(count),small:counts.slice(0,12).map(String)};
  D=F;
 }
 throw Error("did not stabilize");
}

const table=[[2,7,3,"4"],[4,11,4,"8"],[8,35,6,"32"],[16,67,7,"64"],[32,2115,17,"2112"],[64,171779,106,"171776"]];
for(const [t,states,n,count]of table){
 const got=model(t);
 if(got.states!==states||got.first!==n||got.strictStateStable!==n||got.count!==count)throw Error("census");
 // Direct time iteration is independent of the spatial history graph.
 for(let w=1;w<=got.small.length;w++){
   const N=2**w;let hits=0;
   for(let x=1;x<N;x+=2){
     let y=x;for(let i=0;i<t;i++)y=(y^((y<<1)|(y<<2)))&(N-1);
     hits+=+(x===y);
   }
   if(String(hits)!==got.small[w-1])throw Error("direct permutation");
 }
}

```
