# Weighted span-three packing raises the full cut-history query floor past 1.5798

For a uniform marked physical complement line, any exact cut-history reader costs at least **1.5798325 n − O(1)** queries in expectation. The current [upper construction](https://github.com/eliottcassidy2000/math/blob/98a76a7a0dcd4d6aa3090ca71303eb1241dd92a6/research/tournament_cut_history_span_three_renewal_width_twelve_20261213.md) uses 1.616621 n+O(1). This is a bound for raw chord queries and the full cutoff history, not the separate mod-four board-decoding problem.

The improvement is to replace the single-OR packing in [Ramanujan's renewal lower bound](https://github.com/eliottcassidy2000/math/blob/23b12d5353da6468ed548d5d063314e4070b4b29/05-knowledge/results/ramanujan_tournament_cut_history_renewal_packing_20261213.md) by a weighted packing of single cuts, pairs, and triples. Use [Lagrange's width-twelve exact component costs](https://github.com/eliottcassidy2000/math/blob/98a76a7a0dcd4d6aa3090ca71303eb1241dd92a6/research/tournament_cut_history_span_three_renewal_width_twelve_20261213.md) for the short components, not their packing values. Keep Ramanujan's separate lower charges for spans four through six.

## Weighted packing on the long components

After span two, the awake indicators are iid fair bits (adjacent equality bits on an independent fair string). At span three an awake cut at t asks whether its three chord bits at starts t−2,t−1,t include its prescribed sign. A bank of selected cuts with gaps 1 or 2 is an interval of starts. Its exact local costs are:

```
selected awake cuts        gaps         cost in quarter-queries
one                         —                     7
two                         1                     8
two                         2                    10
three                       1,1                  10
three                       1,2 or 2,1           14
three                       2,2                  15
```

Across gap one the requested signs necessarily agree. Across gap two either sign relation is possible; those choices do not change the costs in this table. Each entry is the small Bellman tree on at most seven fair bits; the local replay below checks all allowed sign choices.

For any disjoint selection of bank intervals, the group costs add as a lower bound. Conditioning on all other variables, including unwanted spans and unwanted banks, cannot help decide a group's OR-vector on its own independent fair bits. The selected groups need not be entire components, and any ignored requests can only increase the full decision cost. Thus the maximum-weight interval packing supplies a valid lower bound on every long component, including under adaptive interleaving.

Let F_t be optimal packing weight through a cut at t, in quarter-queries. If a group of width s+1 ends at t, its bank starts at t−s−2. The recurrence maximizes F_(t−1) and F_(t−s−3)+group_weight over available groups. It uses only the last six increments and last four awake bits. The replay reaches 531 states and accumulates exact dyadic weights. Two consecutive sleeping cuts separate all allowable groups. Consequently, for the next increment, the true infinite-past rate and the same computation after a blank 192-cut prefix differ by at most (15/4)(3/4)^96: compare using shared bits and split into 96 independent two-cut blocks. If any block is 00, all later increments are independent of the earlier boundary. The finite rate is 0.4779882264995397…, so the infinite rate exceeds 0.47798822649.

## Combine without double-counting

The weighted packing charge on components of width at most twelve is exactly 0.37909698486328125 per vertex, calculated below. Replace this part with the exact width-twelve optimum 0.3905581757426262 from Lagrange (the component word weight is 2^(−d−4) at width d). This puts the span-three lower coefficient above 0.48944941736. Span two costs one query per vertex to leading order. Add the separately certified coefficients 0.08358143270015717, 0.0065766681266325126, and 0.00022499669583439343 for spans four to six, dropping all later positive contributions. The resulting lower coefficient exceeds 1.5798325. All rounding is downward beyond a generous margin.

## Replay

```js
const replay=()=>{

function choices(Q,g) {const w=[];
 if(!g)return w;
 const awake=k=>k===0?g:Q[4-k];
 w.push([0,7]);
 for(const d of [1,2])if(awake(d))w.push([d,d===1?8:10]);
 for(const a of [1,2])for(const b of [1,2])if(awake(b)&&awake(a+b))w.push([a+b,a+b===2?10:a+b===3?14:15]);
 return w;
}
function machines(){const init=Array(10).fill(0),S=[init],index=new Map([[init.join(),0]]),T=[];
for(let i=0;i<S.length;i++){const a=S[i].slice(0,6),b=S[i].slice(6);T[i]=[];
 for(let g=0;g<2;g++){let v=0;for(const [s,w] of choices(b,g))v=Math.max(v,w-a.slice(4-s).reduce((x,y)=>x+y,0));
 const k=[...a.slice(1),v,...b.slice(1),g],key=k.join();
 if(!index.has(key)){index.set(key,S.length);S.push(k);}
 T[i].push([index.get(key),v]);}}
 return T;
}
function rate(L){const T=machines();let p=Array(T.length).fill(0n);p[0]=1n;
for(let j=0;j<L;j++){const q=Array(T.length).fill(0n);for(let i=0;i<p.length;i++)if(p[i])for(const [k] of T[i])q[k]+=p[i];p=q;}
let v=0n;for(let i=0;i<p.length;i++)for(const [,w]of T[i])v+=p[i]*BigInt(w);
return [T.length,v,1n<<BigInt(L+3)];}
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

return [...rate(192),short(12)];
};
const [states,num,den,small]=replay();
if(states!==531 || small!==0.37909698486328125 ||
   num*1000000000000n <= 477988226499n*den)
  throw Error("packing certificate failed");
console.log({states,num:num.toString(),den:den.toString(),small});

// Independently price each local sign configuration via the Bellman recursion.
const checkLocal=()=>{

function component(gaps, overrides=0) {
  const t=[0], col=[1];
  for(let i=0;i<gaps.length;i++){const g=gaps[i];t.push(t.at(-1)+g);col.push(col.at(-1)^((g-1)^((overrides>>i)&1)));}
  const N=t.at(-1)+3, K=1<<N, full=K-1;
  const bank=t.map(i=>7<<i);
  const power=Array.from({length:N},(_,j)=>3**j);
  const memo=new Float64Array(3**N);memo.fill(-1);
  function rec(mask,bits,code) {
    if(memo[code]>=0)return memo[code];
    let pending=0;
    for(let i=0;i<bank.length;i++){
      const B=bank[i], sat=col[i]?bits:(mask^bits);
      if(!(sat&B))pending|=B&~mask;
    }
    if(!pending)return memo[code]=0;
    let best=N;
    while(pending){
      const a=pending&-pending,j=31-Math.clz32(a);
      pending^=a;
      best=Math.min(best,1+(rec(mask|a,bits,code+power[j])+rec(mask|a,bits|a,code+2*power[j]))/2);
    }
    return memo[code]=best;
  }
  function out(bits){let r=0;for(let i=0;i<bank.length;i++)if(bank[i]&(col[i]?bits:full^bits))r|=1<<i;return r;}
  let piv=0;
  const vals=Array.from({length:K},(_,b)=>out(b));
  for(let b=0;b<K;b++)for(let j=0;j<N;j++)if(vals[b]!==vals[b^(1<<j)])piv++;
  return [rec(0,0,0),piv/K];
}
for(const [g,p] of [[[],7],[[1],8],[[2],10],[[1,1],10],[[1,2],14],[[2,1],14],[[2,2],15]]){
 for(let v=0;v<1<<g.length;v++){
   if(g.some((x,i)=>x===1&&(v>>i&1)))continue;
   if(component(g,v)[0]*4!==p)throw Error("local price failed");
 }
}
};
checkLocal();
```

The packing certificate is a localized *lower* bound; an online order that chooses the densest groups does not by itself output the full history.

Archive lenses: [November word-law Markov audit](https://github.com/eliottcassidy2000/math/blob/8828b5f9288278ef2dcb9022092aba884a14d8bc/05-knowledge/results/word_law_markov_20261109/README.md) suggests retaining the small boundary state rather than fitting an asymptotic from samples; [October Collatz Gram slack](https://github.com/eliottcassidy2000/math/blob/8828b5f9288278ef2dcb9022092aba884a14d8bc/05-knowledge/results/collatz_gram_slack_20261015b.md) supplies a concrete warning that greedy names miss complementary rewards; [November structural-birth interval codes](https://github.com/eliottcassidy2000/math/blob/8828b5f9288278ef2dcb9022092aba884a14d8bc/05-knowledge/results/session284_structural_births_20261112/wildcard/PROOF.md) suggest using literal interval disjointness, not just counting compatible pieces.
