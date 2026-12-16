# Sharp ordinary pooled fault budgets for the named double C8

In the [ordinary pooled-count model](https://github.com/eliottcassidy2000/math/blob/164190f3b84eda4653af6c41019ab1d5873bf44d/research/moore57-double-c8-six-integer-reads-affine-adversary.md) for two named C8 rectangles, know the matched pairs and subtract fixed exterior constants. Each variable rectangle has four named bits with odd XOR. Each nonconstant read is the integer sum of a chosen literal from each side, so up to constants it is x_i+s y_j, s in {+1,−1}. This is a report-error model, not a physical grid-edge error result.

The exact fixed-read minima for Hamming distances 1,2,3,4 are **6,7,9,10**, respectively. In particular **nine distinct ordinary counts correct one wrong report**, compared with [fourteen typed Boolean reports](https://github.com/eliottcassidy2000/math/blob/330124685f164dfd991c77306108fbe04b08b841/research/moore57-double-c8-noisy-typed-contact-exact-tariff.md). Ten correct one wrong plus one erased. These minima still hold if repeated logical queries are allowed: the lower bound permits repeats but the witnesses do not need them.

For distance three, pick three independent bit positions on each side, indexed 1,2,3. Read x_i+y_i and x_i−y_i for each, then x_i+y_(i+1) for the cyclic successor. To verify distance, examine which of the three owner-pairs change. A changing owner-pair with just one of its bits changed contributes two diagonal distinctions; a pair with both changed contributes one. Three active owner-pairs are already sufficient. With two active pairs, only the both-both case needs help, and at least one cyclic edge to the inactive pair distinguishes. With one active pair, an outgoing and an incoming cyclic edge distinguish the relevant left and right bits individually. This proof works even on unconstrained independent three-bit charts.

The replay also gives explicit distance-two and distance-four banks. A convenient distance-four bank uses both signs at each of (0,0),(1,3),(2,3),(3,1),(3,2). Every sign type corresponds to an actual named anchor pair, by complementing a chosen rectangle literal if necessary.

## Finite lower bounds (with exact replay)

The noiseless six-read lower bound is the affine decision argument in the [ordinary-read note](https://github.com/eliottcassidy2000/math/blob/164190f3b84eda4653af6c41019ab1d5873bf44d/research/moore57-double-c8-six-integer-reads-affine-adversary.md). For the three noisy lower bounds, checking one fewer report suffices by monotonicity. Partition the multiset of queries first by the unsigned 4×4 multiplicity matrix. Sort the row and column degree sequences independently; permuting the four positions preserves the odd-XOR domain. Flipping just two bits on one side gives the necessary pair-degree lower bound d. For a two-position set on each side, let P,Q be the two degree totals and k the number of queries in their shared submatrix. Uniform signs of the four bit changes are possible. At least ceil(k/2) of the internal queries can cancel for some orientation. Thus P+Q−k−ceil(k/2)≥d is another necessary condition, used only to prune.

On each surviving multiplicity matrix, the code enumerates the number of positive and negative signs at each position. It then checks each distinct difference mask arising from the 64 inputs, not just the preceding necessary inequalities. The ruling-out runs are:
- 6 reports, distance 2: 311 multiplicity matrices, 9,664 signed candidates tested.
- 8 reports, distance 3: 844 matrices, 58,112 signed candidates tested.
- 9 reports, distance 4: 396 matrices, 3,072 signed candidates tested.

These counts refer to the sorted-degree enumeration and its stated pruning, not to equivalence classes of all query banks.

The [noisy-trace atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) suggests pricing reports *after* choosing the measurement layer. [Marked radix/error repair](https://github.com/eliottcassidy2000/math/commit/b4eabcb81636b4a3ef35f1556ec076a2a61be1b1) suggests isolating the actual query masks, the [mixed quadratic-apex budget](https://github.com/eliottcassidy2000/math/commit/a7bd7223546973abdbd718ac4308ab5942e45678) gives the distance criterion for wrong and missing reports, and the [temporal phase-twist decoder](https://github.com/eliottcassidy2000/math/commit/23be2e19bade5399a0aaef37378010524bacd598) suggests explicitly checking whether common-sign reports cancel instead of counting their support alone. None is a result about a realizable Moore trade.

```js
const words=Array.from({length:16},(_,i)=>i).filter(i=>i.toString(2).replace(/0/g,'').length%2);
const Q=[];
for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let s of [1,-1])Q.push([i,j,s]);
const diffs=new Set();
for(const a of words)for(const b of words)for(const c of words)for(const d of words){
 if(a===c&&b===d)continue;
 let mask=0;
 for(let q=0;q<32;q++){const [i,j,s]=Q[q];if(((a>>i&1)-(c>>i&1))+s*((b>>j&1)-(d>>j&1)))mask|=1<<q;}
 diffs.add(mask);
}
const dd=[...diffs].sort((a,b)=>((a>>>0).toString(2).match(/1/g)?.length??0)-((b>>>0).toString(2).match(/1/g)?.length??0));
function* comp(n,k,m=0){if(k===1){if(n>=m)yield[n];return;}for(let x=m;x*k<=n;x++)for(const t of comp(n-x,k-1,x))yield[x,...t];}
function find(n,goal){
 const deg=[...comp(n,4)].filter(x=>x[0]+x[1]>=goal);
 const pairs=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)pairs.push([i,j]);
 let mats=0, signs=0,result;
 for(const R of deg)for(const C of deg){
 const M=Array(16).fill(0),rr=R.slice(),cc=C.slice();
 function finish(){
  mats++;
  for(const [i,j] of pairs)for(const [k,l] of pairs){
   const A=[M[4*i+k],M[4*i+l],M[4*j+k],M[4*j+l]],k0=A.reduce((s,x)=>s+x,0);
   let lb=Math.ceil(k0/2);
   if(R[i]+R[j]+C[k]+C[l]-k0-lb<goal)return false;
  }
  const A=[];
  for(let z=0;z<16;z++)for(let k=0;k<M[z];k++)A.push(z);
  // Identical signs within a cell are interchangeable, so enumerate the number of minuses.
  function sign(z,Y){
   if(z===16){
    signs++;
    outer:for(const mask of dd){let d=0;for(const x of Y){d+=mask>>>x&1;if(d>=goal)continue outer;}return false;}
    result=Y.slice();return true;
   }
   for(let v=0;v<=M[z];v++){
    const p=Y.length;for(let c=0;c<M[z];c++)Y.push(2*z+(c<v?1:0));
    if(sign(z+1,Y))return true;Y.length=p;
   }
   return false;
  }
  return sign(0,[]);
 }
 function visit(z){
  if(z===16)return finish();
  const i=z>>2,j=z&3,hi=Math.min(rr[i],cc[j]);
  for(let x=hi;x>=0;x--){
   if((j===3&&x!==rr[i])||(i===3&&x!==cc[j]))continue;
   rr[i]-=x;cc[j]-=x;M[z]=x;
   if(visit(z+1))return true;
   rr[i]+=x;cc[j]+=x;
  }return false;
 }
 if(visit(0))return {n,mats,signs,result:result.map(i=>Q[i])};
 }
 return {n,mats,signs};
}

for(const [d,n] of [[2,7],[3,9],[4,10]]){
 const lower=find(n-1,d), upper=find(n,d);
 if(lower.result||!upper.result)throw Error("budget "+d);
 console.log({d,lower,upper});
}
```
