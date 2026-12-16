# Eight adaptive ordinary counts are necessary and sufficient for one wrong Latin report

The marked local six-star Latin chart has six orientation bits in three pairs. An ordinary pooled count, after subtracting its known base contribution, is the sum of two named literals from distinct pairs. This is the same query bank as the [ten fixed count result](https://github.com/eliottcassidy2000/math/blob/aaefac28e740bbeebb1937a7fdd863a9a0be1da7/research/moore57-latin-ordinary-count-one-error-exact-ten.md). The count takes values 0, 1, 2. At most one answer can be arbitrarily replaced. **The sharp adaptive budget is eight counts.** This is report noise on a supplied marked chart, not an adjacency fault or a full Moore realization.

## Exact decision recurrence

Use disjoint sets C and U of assignments consistent with zero or exactly one wrong answer so far. For answer fiber H the update is (C∩H, (U∩H)∪(C\H)). Every surviving assignment is a complete decoding when C∪U has size at most one. With r ternary reads left, the elementary necessary weight bound is (2r+1)|C|+|U| ≤ 3^r: every clean candidate generates its truthful transcript and two distinct wrong-answer departures at each depth. Two different assignments cannot share any such transcript.

The search tries every residual query unless a child exceeds this weight bound or a child leaves the state unchanged. The latter cannot help a bounded-depth strategy, since a winning tree below that child would itself solve the state with fewer queries. Complementing both literals merely reverses the three answers, so only 24 query types are needed. One may fix the first type by permutations of the groups, entries within groups, and independent bit complementations. All three states after this first query fail at six remaining reads and pass at seven. The stored winning choices are independently traversed for all 64×17 input/fault cases, allowing either false symbol at each depth. Faults at unvisited depths leave the answer path unchanged.

One wrong *ordinary count* can change its parity, its carry, or both. Thus this is not a theorem about two independent Boolean reports. The twelve-read adaptive carry-only optimum and ten-read mixed binary optimum are different channels, not contradictions.

## Standalone Node.js replay

```js
function check() {
const A=(1n<<64n)-1n,Q=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)if((i>>1)!=(j>>1))for(let a=0;a<2;a++){
 const H=[0n,0n,0n];
 for(let x=0;x<64;x++)H[(x>>i&1)+((x>>j&1)^a)]|=1n<<BigInt(x);
 Q.push(H);
}
const pc=new Uint8Array(65536);
for(let n=1;n<65536;n++)pc[n]=pc[n>>1]+(n&1);
function count(x){return pc[Number(x&65535n)]+pc[Number(x>>16n&65535n)]+pc[Number(x>>32n&65535n)]+pc[Number(x>>48n)];}

const mem=Array.from({length:9},()=>new Map());
function win(C,U,r){
 if(count(C|U)<=1)return true;
 if(!r || (2*r+1)*count(C)+count(U)>3**r)return false;
 const key=(C<<64n)|U,m=mem[r],hit=m.get(key);
 if(hit!==undefined)return hit>=0;
 const qs=[];
 for(let q=0;q<Q.length;q++){
  const v=Q[q].map(H=>[C&H,(U&H)|(C&(A^H))]);
  if(v.some(([c,u])=>c===C&&u===U))continue;
  for(const w of v)w.push((2*r-1)*count(w[0])+count(w[1]));
  v.sort((a,b)=>b[2]-a[2]);
  if(v[0][2]<=3**(r-1))qs.push([v[0][2],q,v]);
 }
 qs.sort((a,b)=>a[0]-b[0]);
 for(const [w,q,v] of qs)if(v.every(([c,u])=>win(c,u,r-1))){m.set(key,q);return true;}
 m.set(key,-1);return false;
}
const low=Q[0].map(H=>win(H,A^H,6));
if(low.some(Boolean))throw Error("unexpected seven-read solution");
const lowerMemo=mem.map(x=>x.size);
if(!Q[0].every(H=>win(H,A^H,7)))throw Error("missing eight-read solution");
const index=(x)=>{for(let i=0;i<64;i++)if((x>>BigInt(i))&1n)return i;throw Error("empty leaf");};
const truth=(q,x)=>Q[q].findIndex(H=>!!(H&(1n<<BigInt(x))));
let cases=0;
for(let x=0;x<64;x++)for(let fault=-1;fault<8;fault++)for(let flip=1;flip<=(fault<0?1:2);flip++){
 let C=A,U=0n,r=8;
 while(count(C|U)>1){
   const q=r===8?0:mem[r].get((C<<64n)|U);
   if(q===undefined||q<0)throw Error("missing decision");
   const a=(truth(q,x)+(8-r===fault?flip:0))%3,H=Q[q][a];
   U=(U&H)|(C&(A^H));C&=H;r--;
 }
 if(index(C|U)!==x)throw Error("wrong decode");
 cases++;
}
return {cases,lowerMemo};
}
console.log(check());
// { cases: 1088, lowerMemo: [0,0,24,2440,528,71,3,0,0] }
```
