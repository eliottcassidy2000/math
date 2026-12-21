# The terminal apex under one bad raw read: a priced path-fan scan

[Gauss's 2,804-gap certificate](https://github.com/eliottcassidy2000/math/blob/2290a2739cba15c2bc6a9f92d69f282c343e7b1c/research/gauss-gilbreath-2804-actual-terminal-quota-replay.md) needs 32 named half-gap parities for the normalized apex and zero for the original prime-2 wall. Here the raw read options are a gap parity or an endpoint residue mod 4. No physical read may be repeated. The normalized apex at **every nonempty certified width is impossible to read reliably with one wrong report if we stop reading at that width**. With one further endpoint and its intervening gap eligible for reading, the width-2,804 apex has an exact **176-read** fixed budget at equal prices. This lookahead supplies a read; it is not an additional cooled column.

## Odd cuts with three edges

Use the [announced-erasure path fan](https://github.com/eliottcassidy2000/math/blob/11cd3c549e7da6531a9dd5b7065c33b206e765dc/research/hardy-gilbreath-weighted-fixed-erasure-path-fan.md): write unknown cumulative parities at vertices 1,…,n with ground 0, endpoint read a_i=0–i, gap read b_i=(i−1)–i. The two physical reads at index 1 are parallel and distinct. The desired XOR of chosen gaps is equivalently the XOR of the terminal endpoint set T obtained by toggling both ends of each chosen gap, except ground.

A fixed bank corrects one wrong answer iff every cut away from ground passing an odd number of terminals contains at least **three** selected edges. Necessity follows by comparing the inputs differing on the cut; a pair of answer words at distance ≤2 has intersecting one-error balls. Conversely, if two compatible inputs differed on the target, the triangle inequality would put their disagreement cut at distance ≤2. In particular each terminal must have degree at least three. The last appended gap is always marked by Lucas's rule (the index of this gap equals the apex depth), so the last endpoint is terminal. Its only two physical reads without lookahead prove impossibility.

## Exact component description

Discard ground initially and take the components of the selected gap edges. These are intervals. In each interval containing a terminal:

1. Retain the spoke at each terminal. Its degree condition requires both neighboring gap edges unless it is at index 1, in which case it requires both parallel spokes and the right gap.
2. Select one extra spoke strictly before the first terminal and one strictly after the last. If the first terminal is at index 1, its parallel second spoke replaces the extra left spoke. Indeed, the interval prefix through the first terminal and the suffix from the last terminal each have odd target parity and at most one boundary gap; each must have two spokes.

These conditions suffice. A connected selected gap segment containing an odd number of terminals has at least three spokes if it contains at least three terminals. If it contains exactly one, then either it is internal, with two boundary gaps and one spoke, or it hits a component end, where the extra spoke supplies the missing edge. If it fills the component it gets both extra spokes. An arbitrary cut decomposes into such segments; if its terminal parity is odd, at least one has odd parity, and the crossing edges of the segments are disjoint.

Thus at nonnegative prices an optimum retains disjoint closed intervals of path edges, paid spokes at each terminal, and the two end spokes, with the special double-spoke start at index 1. All other edges can be pruned. If C is the closed cost before i, O is the open cost and E=O+b_i, update simultaneously:
- At a nonterminal, C'=min(C,E+a_i), O'=min(E,C+a_i).
- At a terminal, C'=∞, O'=E+a_i.

Start C=0, O=∞. At index 1 set E=∞; if it is a terminal use O'=C+a_1+b_1; if it is not, use min(a_1,b_1) as the opening spoke price. End in C. The scan works with unequal prices or unavailable reads (infinite costs). The corresponding single-erasure scan differs: it may close an interval *on* a terminal, because degree two suffices there.

## Exact counts and scope

At equal prices, with one extra physical endpoint and gap allowed, widths 2780, 2794, 2795, 2803, 2804 cost 44, 56, 64, 128, 176 reads respectively. At 2804 there are sixteen clusters of four consecutive terminal endpoints; an optimal bank covers each cluster with the two neighboring nonterminals, then uses five gap edges and six spokes. At Cauchy's later [2,806-gap certificate](https://github.com/eliottcassidy2000/math/blob/f5f3ae0a9ea67afeba6e922e6e21fdf3ce4680da/research/cauchy-gilbreath-2806-terminal-gaps-two-cap-overlap.md), the corresponding lookahead budget is 196, compared with 160 at 2,805. The replay checks the priced scan exhaustively against all physical banks and cuts in 1,016 small cases.

There are three separate archive ideas here. The [endpoint-only apex atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-264-gap-charge-lanes-and-endpoint-only-apex.md) identifies the last gap as a cancellable endpoint register only after the binary wall transfer. The [one-probe Lucas brittleness](https://github.com/eliottcassidy2000/math/blob/fd4b426b6396ed569dc872ffb030bb692bcc71ff/research/erdos-gilbreath-lucas-single-probe-fault-brittleness.md) gives another low-distance obstruction, but here the pair of indistinguishable inputs is defined by a path endpoint cut, not by two tables. The [marked Pell quota register](https://github.com/eliottcassidy2000/math/blob/69575f0c9093f5558806e26beadb4445cb6c59e3/research/weil-erdos367-pell-wing-logarithmic-quota-cutoff.md) retains individual labels and is a different sparse witness calibration, with no asserted reduction.

```js

function fix3(T,A,B){
 let C=0,O=Infinity;
 for(let i=1;i<=T.length;i++){
  const E=i>1?O+B[i-1]:Infinity;
  if(T[i-1]){
   O=i===1?C+A[0]+B[0]:E+A[i-1];C=Infinity;
  }else{
   let D=Math.min(C,E+A[i-1]);O=Math.min(E,C+(i===1?Math.min(A[0],B[0]):A[i-1]));C=D;
  }
 }
 return C;
}
function replay(max){
 let count=0;
 for(let n=1;n<=max;n++){
  const L=1<<n;
  for(let t=0;t<4;t++){
   const A=Array.from({length:n},(_,i)=>t?(7*i*i+5*i*t+3*t)%13:1),B=Array.from({length:n},(_,i)=>t?(3*i*i+9*i*t+7*t)%11:1);
   const E=[];for(let i=0;i<n;i++)E.push(1<<i,i===0?1:3<<(i-1));
   const cnt=x=>{let k=0;while(x){k++;x&=x-1;}return k;};
   const masks=Array.from({length:L},(_,U)=>E.reduce((a,e,i)=>a|((cnt(U&e)&1)<<i),0)),ans=Array(L).fill(Infinity);
   for(let bank=0;bank<(1<<(2*n));bank++){
    const price=E.reduce((a,e,i)=>a+((bank>>i&1)?(i&1?B[i>>1]:A[i>>1]):0),0);
    const bad=[];for(let U=1;U<L;U++)if(cnt(masks[U]&bank)<3)bad.push(U);
    for(let target=0;target<L;target++)if(price<ans[target]&&bad.every(U=>!(cnt(U&target)&1)))ans[target]=price;
   }
   for(let a=0;a<L;a++,count++)if(ans[a]!==fix3(Array.from({length:n},(_,i)=>a>>i&1),A,B))throw Error([n,t,a,ans[a]]);
  }
 }
 return count;
}
function apex(w,n){
 const N=4692519,d=N+w-1;
 const t=Array(n).fill(0),g=[];
 for(let j=1;j<=w;j++)if(((N+j-1)&d)===N+j-1){t[j-1]^=1;if(j>1)t[j-2]^=1;g.push(j);}
 return [g,fix3(t,Array(n).fill(1),Array(n).fill(1))];
}
if(replay(7)!==1016)throw Error("priced fan");
for(const [w,want] of [[2780,44],[2794,56],[2795,64],[2803,128],[2804,176],[2805,160],[2806,196]])
 if(apex(w,w+1)[1]!==want||apex(w,w)[1]!==Infinity)throw Error("apex "+w);
```
