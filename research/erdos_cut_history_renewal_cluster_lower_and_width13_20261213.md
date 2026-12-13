# A tighter cut-history query bracket by packing small clusters

For exact ordered two-end cut histories on uniform marked physical lines, with raw chord bits as queries and unrestricted adaptivity, write c for the limiting optimal mean queries per vertex. The following bounds hold:
```
                     1.58091155267 < c < 1.614308004.
```
The lower bound sharpens [Ramanujan's singleton renewal packing](https://github.com/eliottcassidy2000/math/blob/23b12d5353da6468ed548d5d063314e4070b4b29/05-knowledge/results/ramanujan_tournament_cut_history_renewal_packing_20261213.md) by packing disjoint clusters of one, two, or three tests. The upper bound extends [Hadamard's width-twelve calculation](https://github.com/eliottcassidy2000/math/blob/98a76a7a0dcd4d6aa3090ca71303eb1241dd92a6/research/tournament_cut_history_span_three_renewal_width_twelve_20261213.md) to width 13. Neither bound assumes the optimal reader is a fixed schedule. The final endpoints also use the independent refinements integrated below.

## A renewal cluster instead of one test per anchor

At span three the active cuts form iid fair bits, with 1 meaning that the two span-two chords at that cut agree. A maximal component is a word beginning and ending in 1, with no 00 internally, flanked by 00 on either side. A specified width-d word occurs with density 2^(-d-4). A cut at i requests one specified bit among the three span-three variables i,i+1,i+2. Neighboring active cuts ask for the same bit if adjacent and opposite bits if separated by one zero.

Choose anchors greedily: after an anchor i, choose the next active cut j≥i+3. If their distance is D, retain the request at i plus any active requests at i+1 when D≥4 and i+2 when D≥5. These possible added requests do not share variables with the next anchor or any later cluster. The previous cluster ends before i. At the final anchor of a component no next anchor needs to be considered: any added request belongs to that component and is disjoint from the subsequent component's variables.

The isolated exact costs for local patterns 1, 11, 101 and 111 are respectively 7/4, 2, 5/2 and 5/2, verified by the small signed OR recursion below. Conditional on every other variable, a global exact tree must still solve the retained requests in each cluster. All clusters have disjoint variable sets, so these are additive lower charges against *any* adaptive tree. As in the [exact span factorization](https://github.com/eliottcassidy2000/math/blob/3a99c1d8d536a23efae8b8d930c2bdf9252aefe1/research/littlewood_tournament_cut_history_query_optimum_span_factorization_20261213.md), all other spans can be fixed for free in this argument.

Successive greedy anchors have distance 2+Geom(1/2), of mean 4. The independent bits at i+1,i+2 were skipped by the anchor rule, so they remain fair independently of D. The three cases D=3, D=4 and D≥5 have probabilities 1/2, 1/4 and 1/4. Their expected charges are 7/4, the average of 7/4 and 2, and the average of the four local costs, respectively. Dividing expected charge per anchor by mean spacing gives the exact bulk lower charge **121/256** at span three (versus 7/16 for singleton renewal). This division needs only the elementary renewal-reward law: the spacing and the skipped bits for successive intervals are iid; empirical means of rewards and spacings converge, and costs per position are bounded. Finite spine edge terms vanish in the normalized mean.

## Upgrade short components without double counting

The exact span-three optimum through width 13 contributes 0.40629518777132034 per position. On just these components the new renewal packing had charged 0.3901805877685546875. Replace, rather than add, the old charge by the exact cost there. This gives
```
c₃ ≥ 0.40629518777132034 + 121/256 − 0.3901805877685546875
   = 0.48877085000276566… .
```
The digits on the first and last lines are displays of dyadic numbers. The variables charged on long components are disjoint from the exact short-component variables. Add the established independent lower contributions 1 from span two and at least 0.083581432700, 0.006576668126, and 0.000224996695 at spans four, five, and six, rounded down from Ramanujan's exact isolated-component calculation. This gives the stated lower bound.

## Upper policy and comparator

On width at most 13, use an optimal exact tree for the entire component. Otherwise use the fixed three-pass span-three schedule. The sum of exact optimal costs over the 233 width-13 words is 2062.681640625. On the short words, the savings over the fixed three-pass comparator sum to 0.06004773825407028 per position. To obtain these savings, for any chord in the comparator take the union of events that a containing request is unresolved just before the query. Earlier bits for that request have to be failures. Inclusion–exclusion over at most three requests is exact; a skipped earlier chord of an unresolved request already implies that request was resolved, which is excluded. The three starting phases have equal bulk frequency.

Hadamard's fixed reference including [Shannon's span-four and span-five passes](https://github.com/eliottcassidy2000/math/blob/1c345c4974f1482cba00031603fbc117786cdb70/research/tournament_cut_history_span_four_optimal_fixed_order_20261213.md) was at most 1.674359815. Subtract the span-three savings. Any exact span-three policy leaves the same histories for subsequent spans, so this addition of improvements does not require probabilistic independence from them. No newer span-six improvement is needed for the displayed bracket.

## Replay

The exact tree recurrence stores nonempty residual variable masks and the bit that satisfies each request. A successful query drops the request; the last failure settles a request negatively. Separate residual variable components add. Everything is dyadic until the average over the three fixed phases. The width-13 replay may take a minute.

```js
function scan(D) {
 const memo=new Map();
 function f(A) {
   if(!A.length)return 0;
   const all=A.reduce((m,x)=>m|(x>>1),0), lsb=all&-all;
   if(lsb!==1){const j=31-Math.clz32(lsb);A=A.map(x=>((x>>1>>j)<<1)|(x&1));return f(A);}
   const key=A.join();if(memo.has(key))return memo.get(key);
   let seen=A[0]>>1,next;
   do {next=seen;for(const x of A)if(seen&(x>>1))next|=x>>1;if(next===seen)break;seen=next;}while(true);
   let cost=Infinity;
   if(seen!==all)cost=f(A.filter(x=>seen&(x>>1)))+f(A.filter(x=>!(seen&(x>>1))));
   else for(let m=all;m;m&=m-1){
     const bit=(m&-m)<<1,L=[],R=[];
     for(const a of A)if(!(a&bit)){L.push(a);R.push(a);}else if(a&1){if((a^bit)>1)L.push(a^bit);}else if((a^bit)>1)R.push(a^bit);
     cost=Math.min(cost,1+(f(L)+f(R))/2);
   }
   memo.set(key,cost);
   return cost;
 }
 function phaseCost(w,p) {
 const req=[];let b=0;
 for(let i=0;i<w.length;i++){if(w[i]==="0")b^=1;else req.push([i,b]);}
 const rank=x=>((x+p)%3)*(w.length+2)+x;
 let total=0;
 for(let j=0;j<w.length+2;j++){
  const local=req.filter(([i])=>i<=j&&j<=i+2);
  for(let sub=1;sub<(1<<local.length);sub++){
    let z=0,o=0,t=0;
    for(let h=0;h<local.length;h++)if(sub>>h&1){
      t++;let [i,v]=local[h];for(let a=i;a<i+3;a++)if(rank(a)<rank(j)){if(v===0)o|=1<<a;else z|=1<<a;}
    }
    if(z&o)continue;
    let count=0;for(let a=z|o;a;a&=a-1)count++;
    total+=(t&1?1:-1)*2**(-count);
  }
 }
 return total;
}
const smallA=[f([14]),f([14,28]),f([14,57]),f([14,28,56])];
const renewal=(smallA[0]/2+(smallA[0]+smallA[1])/8+smallA.reduce((a,b)=>a+b,0)/16)/4;
let charged=0;
const rows=[];let exact=0,pack=0,covered=0,three=0;
 for(let d=1;d<=D;d++){
  let group=0;let count=0,cost=0,np=0,comp=0;
  for(let x=0;x<2**d;x++){
   const w=x.toString(2).padStart(d,'0');
   if(w[0]!=='1'||w[d-1]!=='1'||w.includes('00'))continue;
   let sign=0, last=-3,A=[];
   for(let i=0;i<d;i++)if(w[i]==='0')sign^=1;else{A.push((14<<i)|sign);if(i-last>=3){last=i;np++;}}
   count++;cost+=f(A);
   const anchor=[];for(let i=0;i<d;i++)if(w[i]==='1'&&(!anchor.length||i-anchor.at(-1)>=3))anchor.push(i);
   for(let l=0;l<anchor.length;l++){const i=anchor[l],j=anchor[l+1]??Infinity;group+=smallA[(j-i>=4&&w[i+1]==='1'?1:0)+(j-i>=5&&w[i+2]==='1'?2:0)];}comp+=phaseCost(w,0)+phaseCost(w,1)+phaseCost(w,2);
  }
  const p=2**(-d-4);exact+=p*cost;charged+=p*group; three+=p*comp;pack+=p*np;covered+=p*(d+2)*count;
  rows.push({d,cost,count,np,exact,pack,covered,three,upper:73/128-(three/3-exact),memo:memo.size,smallA,renewal,charged,better:exact+renewal-charged,lower:exact+(1/4-pack)*7/4});
 }
 return rows;
}
const rows=scan(13), w=rows.at(-1);
if(rows[7].three/3-rows[7].exact!==23283/524288)throw Error("width-eight control");
if(w.cost!==2062.681640625||w.smallA.join()!=="1.75,2,2.5,2.5"||w.renewal!==121/256)throw Error("exact control");
const lo=1+w.better+0.083581432700+0.006576668126+0.000224996695;
const hi=1.674359815-(73/128-w.upper);
if(!(lo>1.57915394752&&hi<1.614312077))throw Error([lo,hi]);
console.log({w,lo,hi});
```

## Integrating the independent improved packing and span-six certificates

[Cauchy's maximum-weight packing](https://github.com/eliottcassidy2000/math/blob/96fea3cac1a907c19a51c67afe6920bd7142af9f/research/cut_history_weighted_triple_packing_lower_bound.md) allows arbitrary disjoint clusters of up to three requests and certifies total packing density greater than 0.47798822649. Its exact charge on words through width 13 is 0.3937549591064453; the calculation extends its width-twelve summation without changing the certified infinite packing rate. Replace that short charge with the width-13 optimum above, and add the unchanged spans for **1.58091155267**. The width-13 gain relative to the same packing certificate is about 0.00107904.

Replace the left-to-right span-six term by [Heraclitus's exact fixed-order optimum](https://github.com/eliottcassidy2000/math/blob/ba1dea2eea9e9788ead4d6fe739d2b2656ffb08e/research/heraclitus_span_six_exact_optimum_compressed_priority_states_20261213.md) on the upper side. This lowers the upper bound to **1.614308004**. All exact policies leave identical cut states at completed spans, so this substitution composes with the width-13 rule.

Replay this after the previous block in the same scope. The choices and short-packing recurrence are adapted from Cauchy's witness; the span-six comparator is the inclusion–exclusion scan in the span-three batch note.

```js
function choices(Q,g) {const w=[];
 if(!g)return w;
 const awake=k=>k===0?g:Q[4-k];
 w.push([0,7]);
 for(const d of [1,2])if(awake(d))w.push([d,d===1?8:10]);
 for(const a of [1,2])for(const b of [1,2])if(awake(b)&&awake(a+b))w.push([a+b,a+b===2?10:a+b===3?14:15]);
 return w;
}
function short(dmax){let r=0;
for(let d=1;d<=dmax;d++){let total=0;
 for(let b=0;b<1<<d;b++){if(!(b&1)||!(b>>(d-1)&1)||b.toString(2).includes("00"))continue;
 const F=[],at=i=>i<0?0:F[i];
 for(let t=0;t<d;t++){let x=at(t-1);const q=Array.from({length:4},(_,i)=>t-4+i>=0?(b>>(t-4+i))&1:0);
 for(const [s,w]of choices(q,(b>>t)&1))x=Math.max(x,at(t-s-3)+w);F.push(x);}
 total+=F.at(-1);
 }
 r+=total*2**(-d-6);
}return r;}

function scanRate(s){
 const banks=Array.from({length:s},()=>[]);
 let id=0;
 for(let a=-s+1;a<s;a++)for(let d=2;d<=s;d++){
   if(d===s&&a>=0)continue;
   for(let k=0;k<s;k++)if(a<=k&&k<a+d)banks[k].push(id);
   id++;
 }
 if(s===2)return 1;
 let sum=0;
 for(let m=1;m<(1<<s);m++){
   let seen=new Set(),sets=[], count=0;
   for(let k=0;k<s;k++)if(m>>k&1){
     let S=new Set(banks[k]);count++;
     let after=[];
     for(let t of sets){
       if([...t].some(x=>S.has(x)))for(let x of t)S.add(x);else after.push(t);
     }
     after.push(S);sets=after;
     for(let x of S)seen.add(x);
   }
   sum+=(count%2?1:-1)*2**(sets.length-seen.size);
 }
 return sum;
}

const upgradedLower=1+0.47798822649+w.exact-short(13)+0.083581432700+0.006576668126+0.000224996695;
const upgradedUpper=hi-scanRate(6)+10065113011/(5*2**43);
if(short(13)!==0.3937549591064453 || !(upgradedLower>1.58091155267 && upgradedUpper<1.614308004))throw Error([upgradedLower,upgradedUpper]);
console.log({upgradedLower,upgradedUpper});
```
