# Exact span-three renewal series and a 1.616621 upper bound for cut-history reads

**Status:** PROVED reduction and finite-exact component calculation. For uniform marked complement lines, a deterministic exact reader of the complete ordered history has expected cost at most **1.616621 n + O(1)**. This is an upper bound on the optimal reader, not a claim of optimality. The exact optimal **span-three** rate itself has a positive convergent series with a closed tail bound.

This extends [Littlewood's lookup through width eight](https://github.com/eliottcassidy2000/math/blob/446bde1954f9733e43bf6718e02d52098b647809/research/littlewood_metagraph_history_span_three_batch_policy_20261213.md), uses [the exact separation by span](https://github.com/eliottcassidy2000/math/blob/3a99c1d8d536a23efae8b930c2bdf9252aefe1/research/littlewood_tournament_cut_history_query_optimum_span_factorization_20261213.md), and composes with [Shannon's span-four and span-five fixed passes](https://github.com/eliottcassidy2000/math/blob/1c345c4974f1482cba00031603fbc117786cdb70/research/tournament_cut_history_span_four_optimal_fixed_order_20261213.md#span-five-and-the-independent-adaptive-span-three-improvement).

## Local input and exact series

After the span-two word is known, the agreement bits at bulk cuts are independent fair bits. A 1 says that the cut still needs the opposite bit among its three crossing span-three chords. Two unsettled cuts can share a requested chord iff their separation is at most two. Thus a maximal component, viewed from its leftmost cut, is a word w starting and ending in 1, with no 00; its next two and previous two cuts are zero. Starting from a fixed requested value at the first 1, a zero flips the requested value at the next 1. Global exchange of the two bit values does not change cost. An interior component of width d and specified word has probability 2^(−d−4) at each potential start.

Let C(w) be the optimal expected decision-tree cost of its vector of signed OR tests. Each component uses disjoint chord variables. The expected optimal total is the sum of the component optima: solve each independently for the upper bound, and condition on all bits outside one component for the lower bound. Since components start with probability 2^(−d−4) per allowed word and boundary components have bounded expected width, the optimal span-three rate is exactly

    c₃ = sum_{d≥1} 2^(−d−4) sum_{w of width d} C(w).

There are F_d such words, where F₁=F₂=1, and C(w)≤d+2. Summing the Fibonacci tail at z=1/2 bounds the part after width D by

    2^(−D−4) [(2D+14)F_(D+1) + (D+8)F_D].

For example the partial optimal rate through width 12 is 0.3905581757426262. This is not the total span-three rate or the full reader rate. The tail has order D(φ/2)^D; this is an explicit geometric error for this span, rather than an extrapolation from observed costs.

## Exact widths through twelve and the combined upper bound

The optimized recursion keeps only unsettled residual clauses. A queried success removes a clause; a last failure settles and removes an empty clause. If the resulting variable-clause graph disconnects, optimal residual costs add, again by conditioning. Compress the surviving variable positions and identify global exchange of bit values before memoizing. The unrevealed bits stay independent fair bits given the query transcript, so one plus the minimum of the candidate queries’ branch averages is exact. Compression is only a memoization step: distinct remaining chord variables are never merged.

For the comparator, the fixed three-pass order is determined by a residue phase and the original chord positions. A query is needed iff some crossing test remains unsettled; use inclusion–exclusion across its at most three tests. A prior passing bit in a test would settle it even if inspected through some other test; any earlier chord crossing an unsettled test could not have been skipped. Therefore the union of failure cubes is the exact query event. Average costs across the three equally frequent starting residues.

Widths 9, 10, 11 and 12 have 34, 55, 89 and 144 words. Their optimal costs summed over words are 216.87890625, 385.578125, 678.4521484375 and 1185.74755859375. Across widths 1 through 12 the new saving over the fixed three-pass span-three baseline is exactly **7749641/134217728** per spine vertex, versus the previous width-eight saving 23283/524288. On larger components keep the old three-pass rule. Resolve all tests exactly, so the subsequent span-four and span-five passes start in the same state for each board, regardless of which span-three queries were used. Their costs therefore compose without independence assumptions. The prior entirely fixed composite rate is at most 1.674359815; subtracting the exact new saving gives a coefficient below 1.616621.

## Replay

All arithmetic in the decision-tree calculation and comparisons is dyadic until averaging the three phases. The code keeps that phase average unnormalized until display. The width-eight saving is an inherited independent control. A Node.js run uses about a hundred thousand memoized connected residual states at width twelve, including earlier widths, and may take a minute.

```js
const memo=new Map();
let states=0;
function best(input) {
 let occ=0;for (const [a,b] of input) occ|=a|b;
 if(!occ)return 0;
 let remain=occ, group=occ&-occ;
 for(;;){let u=group;for(const [a,b] of input)if((a|b)&group)u|=a|b;if(u===group)break;group=u;}
 if(group!==occ){return best(input.filter(([a,b])=>(a|b)&group))+best(input.filter(([a,b])=>!((a|b)&group)));}
 const parts=[];for(let p=occ;p;p&=p-1)parts.push(p&-p);
 function pack(x){let v=0;for(let j=0;j<parts.length;j++)if(x&parts[j])v|=1<<j;return v}
 const a=input.map(([p,q])=>[pack(p),pack(q)]).sort((x,y)=>(x[0]|x[1])-(y[0]|y[1])||x[0]-y[0]);
 let key=a.map(e=>e.join(":")).join(",");
 let flipped=a.map(([p,q])=>[q,p]).sort((x,y)=>(x[0]|x[1])-(y[0]|y[1])||x[0]-y[0]);
 let key2=flipped.map(e=>e.join(":")).join(",");if(key2<key)key=key2;
 if(memo.has(key))return memo.get(key);
 states++;
 let ans=Infinity;
 for(let k=0;k<parts.length;k++){
   const bit=1<<k, low=[],high=[];
   for(const [p,q] of a){
    if(!(q&bit)&&((p|q)&~bit))low.push([p&~bit,q]);
    if(!(p&bit)&&((p|q)&~bit))high.push([p,q&~bit]);
   }
   ans=Math.min(ans,1+(best(low)+best(high))/2);
 }
 memo.set(key,ans);return ans;
}
function fixed(input, n, phase) {
  let result=0;
  const before=(i,j)=>((i+phase)%3-(j+phase)%3||i-j)<0;
  for(let j=0;j<n;j++){
   const bit=1<<j, banks=[];
   for(const [p,q] of input) if((p|q)&bit){
    let s=0;for(let k=0;k<n;k++)if(before(k,j))s|=1<<k;
    banks.push([q&s,p&s]);
   }
   for(let z=1;z<(1<<banks.length);z++){
    let a=0,b=0,k=0;
    for(let i=0;i<banks.length;i++)if(z>>i&1){a|=banks[i][0];b|=banks[i][1];k++}
    if(a&b)continue;
    let card=0;for(let x=a|b;x;x&=x-1)card++;
    result+=(k%2?1:-1)*2**-card;
   }
  }
  return result;
}
function row(d){
 let z=[0,0,0,0,0];
 function rec(i,last,flip,input){
  if(i===d){z[0]++;z[1]+=best(input);for(let phase=0;phase<3;phase++)z[2+phase]+=fixed(input,d+2,phase);return}
  if(i>0&&i<d-1&&last)rec(i+1,false,1-flip,input);
  const p=7<<i;rec(i+1,true,flip,[...input,flip?[0,p]:[p,0]]);
 }
 rec(0,true,0,[]);return z;
}
let A=0,B=0;
for(let d=1;d<=12;d++){
 const z=row(d); A+=z[1]*2**(-d-4); B+=((z[2]+z[3]+z[4])-3*z[1])*2**(-d-4);
 console.log({d,shapes:z[0],optimum:z[1],phase:z.slice(2),saved:B/3});
 if(d===8 && B!==3*23283/524288) throw Error("width-eight control");
}
console.log({optimumPartial:A,save:B/3,states});
```
