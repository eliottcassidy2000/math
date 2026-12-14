# Exact finite two-prime guard bills are prime-bank partition problems

**PROVED for the pure packet certificate model.** Start with the [strict-width atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/bd1914d957525f04031bb4da694d2965d1eb1eb5) and [finite Turán bounds](https://github.com/eliottcassidy2000/math/commit/c418f7c0ed505ec89dafb364b9f6776544fe42ea). In the two-prime case the exact finite answer no longer needs the max-weight error term; moreover the form of *every* optimum is forced.

Let P be a finite packet, weights w_p=1/p, and s=Σw_p≤1. For k≥3, cover every k-subset by purchased nonempty supports of width at most two, buying D for ∏_{p∈D}w_p. This is the pure guard bill for the private-prime construction. A singleton p, if purchased, can be replaced by all pairs containing p for strictly less: ∑_{q≠p}w_pw_q≤w_p(s−w_p)<w_p. Thus every optimum buys only pairs. The unbought pairs form a K_k-free graph and must maximize weighted edge sum Σ_{uv∈E}w_u w_v.

**Finite extremizer, for arbitrary strictly positive vertex weights.** Write D(v) for the sum of the weights of the neighbors of v. In a maximum-weight K_k-free graph any two nonadjacent vertices u,v must have D(u)=D(v): if their weighted degrees differed, replace the lower-degree vertex's neighborhood by the higher one's. This preserves K_k-freeness because a clique using the clone does not include its nonadjacent model and can substitute the model. The weight gain equals the clone's positive weight times the weighted degree difference.

Now suppose u and v are nonadjacent, and v and w are nonadjacent, but uw is an edge. Their weighted degrees all agree. Replace u's neighborhood by v's. The graph is still optimal, so its new nonadjacent pair u,w must have equal weighted degree. But u keeps the old degree of v, while w loses exactly w_u. Contradiction. Hence equality or nonadjacency is an equivalence relation, and every maximum is complete multipartite. There are exactly min(|P|,k−1) nonempty parts: if fewer, splitting a nonsingleton part adds strictly positive edge mass without creating a clique of size k.

**Exact bill.** Let t=min(|P|,k−1) and S_i be the total reciprocal mass in bank i. The purchased pairs are precisely those within each bank. Thus
```
C = ( min_{P=P₁ ⊔ … ⊔ P_t} Σ_i S_i² − Σ_p w_p² ) / 2.
```
This determines the full finite correction, even for uneven weights. For k=3 it is s²/4−Σ w_p²/2+Δ²/4, where Δ is the least absolute imbalance of two banks. The two-bank optimum is unique up to swapping banks for distinct primes. Indeed equal subset sums give a relation Σ ε_p/p=0 with ε_p∈{0,±1}; multiply by the product of the primes and reduce modulo each p to force ε_p=0. Equal absolute imbalances therefore identify only a subset and its complement.

**Greedy hostile packet.** For primes 5,7,11,13,17, go in decreasing weight order and always put the next prime in the lighter bank. Greedy gives {5,13}|{7,11,17}, with imbalance 1333/85085. The exact optimum is {5,11}|{7,13,17}, at 1047/85085. The bill difference is (1333²−1047²)/(4·85085²). Equal-sized prime packets in the asymptotic sense can obscure this discrete correction. The exact partition formula is for width two; it does not assert a multipartite extremizer for higher uniformity or settle [Erdős #25](https://www.erdosproblems.com/25).

**Exact replay (Node.js):** 274 graph-weight-clique-size cases (each checks all graphs and all bank assignments, including whether every maximizing graph is multipartite). The prime packet uses integer weights scaled by the common denominator 85085.
```js
let cases=0;
function check(w,k){
 const n=w.length,E=[];
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)E.push([u,v]);
 let ex=-1, bad=false, et=0;
 for(let mask=0;mask<2**E.length;mask++){
  let A=Array(n).fill(0),score=0;
  for(let j=0;j<E.length;j++)if((mask>>j)&1){const[u,v]=E[j];A[u]|=1<<v;A[v]|=1<<u;score+=w[u]*w[v];}
  let clique=false;
  for(let Q=1;Q<2**n&&!clique;Q++){
   if(Q.toString(2).replace(/0/g,"").length!==k)continue;
   clique=A.every((row,u)=>!(Q>>u&1)||(row&Q)===(Q^(1<<u)));
  }
  if(clique || score<ex)continue;
  let same=true;
  for(const [u,v] of E)if(!(A[u]>>v&1)&&A[u]!==A[v])same=false;
  if(score>ex){ex=score;bad=false;et=0;}
  bad ||= !same;et++;
 }
 let opt=0;
 for(let idx=0;idx<(k-1)**n;idx++){
  const d=Array.from({length:n},(_,i)=>Math.floor(idx/(k-1)**i)%(k-1));
  opt=Math.max(opt,E.reduce((s,[u,v])=>s+(d[u]!==d[v]?w[u]*w[v]:0),0));
 }
 if(ex!==opt||bad)throw Error(JSON.stringify({w,k,ex,opt,bad,et}));
 cases++;
}
for(let n=2;n<=5;n++)for(let mask=0;mask<2**n;mask++){
 const w=Array.from({length:n},(_,i)=>1+(mask>>i&1));
 for(let k=2;k<=n+1;k++)check(w,k);
}
for(const w of [[9,6,5,3,2,1],[12,9,8,7,4,1],[3465,2310,1386,990,630,  1]])for(let k=2;k<=7;k++)check(w,k);
console.log(cases);
const w=[17017,12155,7735,6545,5005];
const imbalances=Array.from({length:32},(_,b)=>Math.abs(w.reduce((s,x,j)=>s+((b>>j&1)?x:-x),0)));
if(Math.min(...imbalances)!==1047 || imbalances[5]!==1047 || imbalances[9]!==1333 ||
   imbalances.filter(x=>x===1047).length!==2)throw Error("prime packet");
```
