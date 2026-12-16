# Unknown owner pairs in the six-by-twelve Latin trade

This note takes the three explicit local charts with 12, 14 and 16 exceptional anchors of the [six-star trade classification](https://github.com/eliottcassidy2000/math/blob/28dcef38841db54d5cb2dc32c6018e9b9f81d273/research/moore57-six-star-physical-parity-alias-first-at-twelve.md). Unlike the [named-owner decoder](https://github.com/eliottcassidy2000/math/blob/d7d07d8e803054d0be5823cb5ba380b471ec0666/research/moore57-six-by-twelve-latin-carry-exact-seven-four-reads.md), the assignment of the six labeled stars to the three right-hand groups is unknown. There are **exactly 10, 10, and 13** adaptive reads in the model that allows parity and carry of a pooled count (one bit per read). Modulo simultaneous reversal the exact parity-only costs are **9, 9, and 12**. Carry-only cannot attain the mixed-bit costs: it needs at least **11, 11, and 14**. The upper bounds are finite exact decision-tree certificates, not asymptotic estimates.

## Input, counting, and lower bounds

Supply the named right five-blocks and the exceptional-anchor set. The three right groups need not be supplied separately: in the cooccurrence graph of right packets at exceptional anchors, the three groups are the independent four-sets ([proof](https://github.com/eliottcassidy2000/math/blob/0dd19180792b93944127be58ceb74fe185c608dc/research/moore57-latin-bundle-three-ordinary-reads-and-signed-cycle-law.md)). Each of the three named groups has an unknown pair of left stars; the left stars themselves and their 15 pair addresses are named. The query concerns the pooled count in **one** of the two oriented layouts, after outside contributions are subtracted. It does not concern the parity of the difference of those layouts, which vanishes.

There are 15·6=90 ways to distribute the six stars as three named pairs. Number the two stars within each pair in increasing order. A packet in that group selects star zero or one. The private-anchor constraints give one free bit in the 12 or 14 chart and two in the 16 chart per group. Thus the orientation counts are 720, 720, 5760; after the common reversal, 360, 360, 2880. This gives the respective lower bounds 10/10/13 for one-bit queries and 9/9/12 for one-bit queries on reversal classes.

At an exceptional anchor the three selected stars form a triple; querying a left pair reads its intersection size with that triple. Parity tests whether exactly one is selected; carry tests whether both are selected. At a private anchor the two selected stars are exactly the owning pair, independent of direction bits. Under uniform candidates an exceptional triple is uniform on the 20 triples by symmetry of the left names: a first carry is one with probability 1/5. At a private anchor that probability is 1/15. Hence a zero first answer leaves at least four fifths of all states, or 576/576/4608 states. These exceed the branch capacities 512/512/4096 in trees of depth 10/10/13. This proves the carry-only lower bounds without presuming the owners.

## Attainment

For each chart, use only exceptional-anchor parity probes; these are invariant under common reversal. Represent each reversal class by the member in which star 0 is selected at the first exceptional anchor. At each node choose a query minimizing the larger branch, in the fixed order below. The replay checks that the decision trees reach singleton classes by depths 9, 9, and 12. To obtain the absolute orientation, choose two of the three selected stars of the current representative at any exceptional anchor and read that carry. Their two complementary triples give opposite answers. This adds exactly one bit by the lower bounds.

The replay uses the XOR Latin square (row x, column y, symbol x XOR y). For 12 delete the displayed transversal; each private graph is K2,2 with the two shores given by the split mask. For 14 remove (0,0,0) and (1,2,3). Within each group take the split used below; the private graph is K2,2 minus the edge joining the two packet labels *retained* in all four exceptional rows. Its only bipartition choices are a split and its complement. For 16 the two private pairs are {0,1} and {2,3}. The depth claims apply to these explicit charts, not every possible puncturing or seed bank. No full Moore completion is assumed.

The architectural connection is the [marked two-half matrix atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md): reconstruct an unknown pairing and relative orientation from a quotient read, then spend one signed read to restore the forgotten orientation. This differs from the [quadratic Pascal pulse bank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-quadratic-pulse-rank.md), which prices a fixed alternating rank rather than identifying unknown owner pairs.

## Standalone JavaScript replay

```js
function model(t) {
 const anchor=[]; 
 const phi=[0,2,3,1]; 
 for(let x=0;x<4;x++)for(let y=0;y<4;y++)if(t===16 || (t===12 && y!==phi[x]) || (t===14 && !(x===0&&y===0) && !(x===1&&y===2)))anchor.push([x,y,x^y]);
 const split=(g)=>{if(t===12)return [3,12];if(t===16)return [5,6,9,10];
  const other=[1,2,3][g], keep=[1,2,3].find(x=>x!==other);
  const s=1|(1<<keep);return [s,15^s];}; 
 const guide=[];
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)guide.push((1<<i)|(1<<j));
 const states=[];
 for(const A of guide)for(const B of guide)if(!(A&B)){
  const masks=[A,B,63^A^B], pair=masks.map(m=>[0,1,2,3,4,5].filter(j=>m>>j&1));
  for(const a of split(0))for(const b of split(1))for(const c of split(2)){
   const S=[a,b,c];
   const rows=anchor.map(T=>T.reduce((z,t,g)=>z|1<<pair[g][S[g]>>t&1],0));
   states.push([...rows,...masks]);
  }
 }
 return {states,guide,anchor};
}

for(const t of [12,14,16]) {
 const {states:all,guide,anchor}=model(t);
 const states=all.filter(s=>s[0]&1);
 const q=[];
 for(let a=0;a<anchor.length;a++) for(const g of guide)
   q.push(states.map(s=>+(!!(s[a]&g) && (s[a]&g)!==g)));
 const depth=(ss)=>{
   if(ss.length===1)return 0;
   let best=ss.length,winner=null;
   for(const A of q){
     let n=0;
     for(const s of ss)n+=A[s];
     const h=Math.max(n,ss.length-n);
     if(h<best){best=h;winner=A;}
   }
   if(!winner)throw Error("unseparated");
   return 1+Math.max(depth(ss.filter(s=>!winner[s])),
                     depth(ss.filter(s=>winner[s])));
 };
 const D=depth(states.map((_,i)=>i));
 if(all.length!==(t===16?5760:720)||D!==(t===16?12:9))
   throw Error("unexpected budget");
 console.log(all.length,states.length,D);
}
```
