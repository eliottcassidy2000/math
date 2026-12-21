# Exact adaptive noisy budgets for the 64 four-vertex cores

The [strong nine-vertex sparse bank](https://github.com/eliottcassidy2000/math/blob/6ff370b0285bd5bd3bfaabbe3f354adf4620346f/research/euler-k4-strong-border-six-adaptive-reads.md) has 193 legal probes, reporting the bit (H−1)/2 mod 2. Keep Euler's five physical opening probes. Count attempted probes, including announced erasures, and never reread a physical cell.

| Announced erasures allowed | No wrong report | One silent wrong report |
|---:|---:|---:|
| 0 | 6 | 10 |
| 1 | 7 | 11 |
| 2 | 8 | 12 |
| 3 | 9 | 13 |

These are exact adaptive worst-case budgets. No extra probes or synthetic readouts are introduced.

**Lower bound.** Erase the first s answers. Without a lie the remaining tree needs at least 64 leaves. With one lie and q binary answers, each possible core needs q+1 distinct transcripts (no lie or exactly one lie position). Transcripts of different cores must be disjoint. Trees can be padded for the counting argument, so 2^q≥64(q+1); q=9 fails. Thus the bounds are 6+s and 10+s.

**Attainment.** Query all five opening probes in order, even if one or more erase. After this opening, disjoint registers Z,O retain cores requiring zero or exactly one lie. For a reported bit, mismatching zero-lie candidates enter O and mismatching spent-lie candidates leave. On an erasure both sets are preserved while the physical cell is removed. Try each induced binary cut on the live cores, identifying complements and keeping one representative per cut at a node. This is sound even without rereads: cells identical or complementary on the current live set can be exchanged in all descendants, since those live sets only shrink. The pruning bound erases any remaining allowed erasures first and counts the distinct truthful/one-lie transcripts needed by remaining candidates.

Run this after the cited Euler replay, which constructs `A` and `Q` from tournament path counts. Every opening erasure pattern and every opening transcript is tested.

```js
const data={A:[...A].map(([q,v])=>[q,v.toString()]),Q};
const solve=(data, faults=1, erasures=0,budget=10)=>{
 const A=new Map(data.A.map(([q,b])=>[q,BigInt(b)])), Q=data.Q, full=(1n<<64n)-1n, probes=[...A],wt=x=>{let k=0;for(;x;x&=x-1n)k++;return k;};const opens=[];let nodes=0;
 function go(Z,O,used,r,s){
  nodes++;const U=Z|O;if(!(U&(U-1n)))return true;
  if(r<=s|| (faults?r-s+1:1)*wt(Z)+wt(O)>2**(r-s))return false;
  const cuts=new Set(),cand=[];
  for(const [q,b] of probes){if(used.includes(q))continue;const c=b&U, c1=U^c;if(!c||!c1)continue;
   const cut=c<c1?c:c1;if(cuts.has(cut))continue;cuts.add(cut);
   const a=Z&c,d=Z&c1,p=faults?(O&c)|d:0n,w=faults?(O&c1)|a:0n;
   const m=(faults?r-s:1)*wt(a)+wt(p),n=(faults?r-s:1)*wt(d)+wt(w);
   if(Math.max(m,n)<=2**(r-s-1))cand.push({q,a,d,p,w,sort:Math.abs(m-n)});
  }
  cand.sort((a,b)=>a.sort-b.sort);
  for(const {q,a,d,p,w} of cand){let u=[...used,q];if(go(a,p,u,r-1,s)&&go(d,w,u,r-1,s)&&(!s||go(Z,O,u,r-1,s-1)))return true;}return false;
 }

 for(let em=0;em<1<<Q.length;em++){const e=wt(BigInt(em));if(e>erasures)continue;const use=Q.filter((_,j)=>!(em>>j&1));let li=[];
 for(let t=0;t<1<<use.length;t++){let Z=full,O=0n;for(let j=0;j<use.length;j++){let z=A.get(use[j]);if(!(t>>j&1))z^=full;O=faults?(O&z)|(Z&~z):0n;Z&=z;}
 if(!go(Z,O,Q,budget-Q.length,erasures-e))li.push(t);
 }opens.push([em,li]);}
 return {opens,nodes};
};
for(let s=0;s<=3;s++)for(let lies=0;lies<=1;lies++){
 const n=(lies?10:6)+s, z=solve(data,lies,s,n);
 if(z.opens.some(([_,bad])=>bad.length))throw Error([lies,s,z.opens]);
}
```

A seven-probe erasure-proof fixed bank is impossible: erasing any one leaves a six-read fixed bank, [which cannot work in this palette](https://github.com/eliottcassidy2000/math/blob/4becf5bf430f2ba14d88a871d007afa57d92ee12/research/littlewood-chan-pak-k4-fixed-seven-adaptive-six.md). Thus one erasure needs at least eight fixed probes but exactly seven adaptive ones. This is a finite classical readout model, not the approximate linear-communication model in Tate or a result on unrestricted Chan–Pak.
