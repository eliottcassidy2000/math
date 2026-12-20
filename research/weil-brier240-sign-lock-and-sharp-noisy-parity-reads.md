# The reduced Brier wheel has three independent sign flips

Starting from the [Petersen and signed-seam atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/e6a6b9e0d02451bb010f17a98dd630a6193942b2/abstract-concepts/unsigned-cycle-sheets-and-signed-seam-certification.md), forget the signs of the CRT coefficient at all 19 guards in each of the [24 reduced period-240 Brier templates](https://github.com/eliottcassidy2000/math/blob/38fa2ed7d7ba18f46363f742c69eea85ea4b6b20/research/brier240-fixed-template-global-nineteen-guard-optimum.md). Retain the exponents and the unordered pair of signed lanes that each original prime can cover. Ask which choices of signs still cover every signed phase. A flip negates the coefficient modulo that guard and exchanges its two lanes, including odd-order guards with only one originally populated lane. The signs are independent CRT bits before the covering constraint.

**Exact answer: eight lifts for every template.** A sign choice covers both lanes at all 240 exponents iff it is constant on each of these three named groups:
- all 14 surviving old guards;
- the order-16 guard 257 and order-48 guards 97 and 673;
- the two chosen long guards, one assigned to each of exponents 78 and 198 in the original positive lane.

This is not just pairing guards that have disjoint support: the three groups touch at 36 of the 240 unsigned phases (for example 78 and 198). The half-clock removes the names of the two lanes but their overlaps still enforce a sign constraint. This describes the lifts within a fixed unsigned template, not every possible Brier progression with the same primes.

## Exact replay

For each exponent form disjoint bitmasks P,N of the old negative- and positive-lane incidences. The two clauses require a sign-vector bit zero in P or one in N, and the same with P,N exchanged. Identical clauses can be merged; a clause containing another as a literal set is redundant. The search below exhaustively propagates clauses with one unset bit and branches on a free bit otherwise. Each reduced instance has exactly 44 clauses and visits 19 nodes (counting terminals). The solutions are precisely the eight sums of the three disjoint block masks. The reduction is exact: discarding a superset of a clause cannot change its solution set. Here the masks mean complete signed phases, unlike an incidence total or single row summary.

```js
const out=(()=>{
const A=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]];
const pool=[[4278255361,80],[394783681,240],[46908728641,240]];
const mod=(x,p)=>(x%p+p)%p;
function run(rows){
 const full=(1<<rows.length)-1, raw=[];
 for(let e=0;e<240;e++){
   let p=0,n=0;rows.forEach(([_,d,r,s],i)=>{if(e%d===r)p|=1<<i;if(e%d===s)n|=1<<i;});raw.push([p,n],[n,p]);}
 const uq=[...new Map(raw.map(p=>[p.join(),p])).values()];
 const cls=uq.filter(([p,n])=>!uq.some(([q,m])=>(p!==q||n!==m)&&(p&q)===q&&(n&m)===m));
 const solutions=[];
 let calls=0;
 function go(f,v){calls++;while(true){let add=0,vals=0;for(let [p,n] of cls){if((p&f&~v)||(n&v))continue;let u=(p|n)&~f;if(!u)return;if((u&(u-1))===0){let bit=u&n;if((add&u)&&((vals&u)!==bit))return;add|=u;vals|=bit;}}if(!add)break;f|=add;v|=vals;}
 if(f===full){solutions.push(v);return;}let b=(full&~f)&-(full&~f);go(f|b,v);go(f|b,v|b);}
 go(0,0);
 const delta=Array(rows.length).fill(0);let rank=0;
 for(let x of solutions){for(let i=rows.length-1;i>=0;i--)if(x>>i&1){if(delta[i])x^=delta[i];else{delta[i]=x;rank++;break;}}}
 const blocks=[];for(let i=0;i<rows.length;i++){const prev=blocks.find(b=>solutions.every(x=>((x>>i)^(x>>b[0]))%2===0));if(prev)prev.push(i);else blocks.push([i]);}
 return {calls,clauses:cls.length,solutions,rank,blocks:blocks.map(b=>b.map(i=>rows[i][0]))};
}
const out=[];for(const r16 of [7,15])for(const flip of [0,1]){
 const p48=r16===7?[15,47]:[23,39];if(flip)p48.reverse();
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j){
  let rows=A.concat([[257,16,r16,(r16+8)%16],[97,48,p48[0],(p48[0]+24)%48],[673,48,p48[1],(p48[1]+24)%48]]);
  for(const [k,h] of [[i,78],[j,198]]){let [p,d]=pool[k],r=mod(h-d/2,d);rows.push([p,d,r,(r+d/2)%d]);}
  out.push({rows,...run(rows)});
 }
}
return out;
})();
if(out.length!==24)throw Error("templates");
const want=[0,393216,114688,507904,16383,409599,131071,524287].sort((a,b)=>a-b);
for(const {rows,solutions,rank,clauses,calls} of out){
 if(rows.length!==19||solutions.sort((a,b)=>a-b).join()!==want.join()||
 rank!==3||clauses!==44||calls!==19)throw Error("sign classifier");
 // Replay the complete two-lane instance on every reported lift.
 for(const v of solutions)
  for(let e=0;e<240;e++)for(let lane=0;lane<2;lane++)
   if(!rows.some(([_,d,r,s],i)=>e%d===(lane^(v>>i&1)?s:r)))throw Error("hole");
}
```

The same unit-clause method is an exact test for whether a proposed coarse Gilbreath reconstruction can certify a marked property: forcing one bit in a fixed affine fiber does not automatically determine another component. This note neither asserts that a prime-gap board is affine nor replaces the exact nonlinear difference replay. Other structural comparisons: the [Petersen seam](https://github.com/eliottcassidy2000/math/blob/70b583fdf7cc7e40292fd6238f0ab2ad05f41d2a/research/weil-riesel-petersen-seam-torus-and-mondrian-signs.md) distinguishes a marked switch from its unsigned graph; [whole-prime Gilbreath tests](https://github.com/eliottcassidy2000/math/blob/200390fcfbe97035d02596226f5fe78ead97cabd/research/weil-gilbreath-eight-prime-panel-online-doomed-vertex-reduction.md) require retaining the exact endpoint, not just local test capacities; [marked tower clocks](https://github.com/eliottcassidy2000/math/blob/7da5e6044a75baed854c2ba5710f1b802e0a73ce/research/weil-riesel-obstinate-marked-tower-and-frobenius-zero-lock.md) retain named subgroup actions despite unrelated ambient growth.

## Sharp read budgets

A cover branch needs all 19 individual sign reads: flipping any lone unread bit on a valid assignment makes it invalid (all three groups have size at least two). With arbitrary XOR pools, read adjacent comparisons in each group, a total of 13+2+1=16. Fewer XORs cannot suffice even with feedback: any successful leaf after at most 15 queries contains an affine fiber of size at least 16, whereas the whole yes set has size eight.

With one adversarial lie and a fixed bank of XOR pools the sharp budget is **21**. Choose representatives of the 2^16 quotient syndromes. The codewords on any two representatives have distance at least three: their difference corresponds to a non-cover vector and must be distinguishable from the valid zero vector after one error. The radius-one Hamming balls around these 2^16 words are disjoint, giving (n+1)2^16≤2^n, which fails for n≤20. For the upper bound, choose 21 distinct nonzero columns of F_2^5 including a basis, and take the kernel of that parity check. This is a binary [21,16,≥3] code. Encode the 16 comparison XOR values with it; each encoded coordinate is still a fixed XOR of original signs. Radius-one decoding distinguishes the zero syndrome from all nonzero ones. This error correction concerns the abstract sign-query model, not cryptographic protections or any proof of Gilbreath.
