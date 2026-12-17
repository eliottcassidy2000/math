# The 29-address Gilbreath carrier has a second full return lane

The [all-prime-admissible 29-address carrier](https://github.com/eliottcassidy2000/math/blob/2e71809a8586123e95f8ced6dc8fd8fc19138304/research/gilbreath-all-prime-admissible-56-step-return.md) does more than add one 56-step word. Its **complete first-return language** from (0,0) to (0,0) has one primitive at each positive length divisible by four, and a second at **every** such length from 56 onward. At length 56 the new route crosses the large excursion to address 154; one may repeat a four-step loop there any number of times before crossing back.

Let t count four signs. The generating function for all returns on this carrier, counting the empty tape, is

    (1−t)/(1−2t−t^14).

In particular the exponential growth per sign is **1.189225246068…**, from the smallest positive root of 2t+t^14=1. This is exact for the named carrier and start/end state, not a maximal-entropy statement about all admissible sets.

## The compressed return graph

The update on position pairs is (a,b)→(b,2b−a+σ) with σ∈{−1,+1}. Delete every state not both reachable from (0,0) and able to return. There are 62 surviving states and 66 arrows. Suppress degree-(1,1) states other than (0,0). The lengths on the remaining directed graph are:

| state | successors with lengths |
|---|---|
| (0,0) | (0,1):1 |
| (0,1) | (1,0):2 ; (1,3):1 |
| (1,0) | (0,0):1 |
| (1,3) | (3,4):1 ; (153,154):25 |
| (3,4) | (4,3):2 |
| (4,3) | (3,1):1 ; (3,4):2 |
| (153,154) | (154,153):2 |
| (154,153) | (3,1):25 ; (153,154):2 |
| (3,1) | (1,0):1 |

Thus the three primitive routes have lengths 4, 8+4j and 56+4j for j≥0, with exactly one word per route and loop count. The primitive generating function is (t+t^14)/(1−t). Every full return has unique cuts at returns to (0,0); summing the sequence of primitives gives the claimed formula. Its dominant positive singularity is unique on its circle, since equality in the triangle inequality for 2t+t^14=1 forces the phase of t to be positive real.

## Both lanes still lift to positive rows

The signed second differences alone need not remember how much alternating inflation has accumulated. Here that quantity is a **vertex potential** on the surviving graph: label a state by its depth parity ε(v), which is well defined since the graph is bipartite. An edge labeled σ contributes ε(v)σ to the sum of signs on odd steps. The replay propagates a potential H with H(0,0)=0 and checks H(w)−H(v)=ε(v)σ on *every* edge. Its range is [−7,4]; the ordinary sign sum is the slope b−a, in [−11,11]. Thus every newly allowed loop has zero weighted return debt; no additional bounded-gap cost is needed.

For a finite tape of length L, take Q≥3 odd divisible by every odd prime at most L+2. Starting at half-gap 11Q, give step i the signed increment σ_i(1+Q·1_[i odd]). The cumulative increment is (b−a)+QH(v), so half-gaps remain in [4Q−11,15Q+11]. The B row alternates 1 and 1+Q, its successor is the positive constant Q, and the point residues remain twice those of the same admissible 29-address carrier. This is again an admissibility result, with consecutive realization only conditional on Dickson and hole preblocking.

The [rooted trace cut code](https://github.com/eliottcassidy2000/math/blob/4a4913a5531c24b8aa9029a97034142a98e39cfb/05-knowledge/results/kaczynski_rooted_fourth_trace_cut_code_20261212.md) and [37-clock one-vertex frame test](https://github.com/eliottcassidy2000/math/blob/69774b6c6d1a6691ac5e8369a6cacc44693ca5a6/research/gilbreath-period37-one-vertex-frame-slip-exact-membership-budget.md) supply the useful distinction: a vertex potential certifies zero cycle debt, whereas reading an unmarked cycle alone need not identify the potential or protect a gauge choice. The shared structure is cancellation of endpoint differences, not a map between the two state spaces.

## Exact replay of the graph and the potential

```js
const S=[0,1,3,4,6,10,15,21,28,34,39,43,48,54,61,69,78,88,99,109,118,126,133,139,144,148,151,153,154];
const V=S.flatMap(a=>S.map(b=>[a,b])),I=new Map(V.map((v,i)=>[v.join(),i])),s=I.get("0,0");
const E=V.map(([a,b])=>[-1,1].map(sign=>[I.get([b,2*b-a+sign].join()),sign]).filter(([j])=>j!==undefined));
const R=V.map(()=>[]);E.forEach((es,i)=>es.forEach(([j])=>R[j].push(i)));
function reach(out){const q=[s],u=new Set(q);for(const i of q)for(const j of out(i))if(!u.has(j)){u.add(j);q.push(j);}return u;}
const back=reach(i=>R[i]), W=[...reach(i=>E[i].map(([j])=>j))].filter(i=>back.has(i));
const live=new Set(W),F=E.map(es=>es.filter(([j])=>live.has(j))), ee=F.map(()=>0);
W.forEach(i=>F[i].forEach(([j])=>ee[j]++));
if(W.length!==62||W.reduce((v,i)=>v+F[i].length,0)!==66)throw Error("graph size");
const cut=new Set(W.filter(i=>i===s||ee[i]!==1||F[i].length!==1));
const arc=W.filter(i=>cut.has(i)).flatMap(i=>F[i].map(([j])=>{
 let l=1;while(!cut.has(j)){l++;j=F[j][0][0];}
 return V[i].join()+">"+V[j].join()+":"+l;
})).sort().join("|");
if(arc!==["0,0>0,1:1","0,1>1,0:2","0,1>1,3:1","1,0>0,0:1","1,3>3,4:1","1,3>153,154:25","3,4>4,3:2","4,3>3,1:1","4,3>3,4:2","153,154>154,153:2","154,153>3,1:25","154,153>153,154:2","3,1>1,0:1"].sort().join("|"))throw Error("arcs");
const H=new Map([[s,0]]),P=new Map([[s,0]]),q=[s];
for(const i of q)for(const [j,sign] of F[i]){
 const h=H.get(i)+P.get(i)*sign, p=1-P.get(i);
 if(!H.has(j)){H.set(j,h);P.set(j,p);q.push(j);}
 else if(H.get(j)!==h||P.get(j)!==p)throw Error("cycle debt or parity");
}
const range=a=>[Math.min(...a),Math.max(...a)].join();
if(q.length!==62||range([...H.values()])!=="-7,4"||range(W.map(i=>V[i][1]-V[i][0]))!=="-11,11")throw Error("bounds");
```
