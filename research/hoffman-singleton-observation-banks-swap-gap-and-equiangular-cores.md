# Optimal Hoffman–Singleton banks form 252 cliques, nine swaps apart

The [6,300 optimal 24-read banks](https://github.com/eliottcassidy2000/math/blob/9c49a3a62d623f23ff90b53eaa8dc92e6fec9aef/research/hoffman-singleton-optimal-observation-6300-pentagon-stars.md) have [one omitted matching label](https://github.com/eliottcassidy2000/math/blob/2f2870dfebb282b6a409571724a6677075da77f6/research/hoffman-singleton-6300-stars-as-omitted-matching-labels.md) as a local address. Globally their one-swap graph is **252 disjoint copies of K₂₅**, with no cross-component distance below **nine swaps**. The quotient by swapping just the hub gives the familiar 126 splits; their signed cores produce a 126-line equiangular tight frame of dimension 21. The new observer calculation is the exact reconfiguration distance, not a claim of discovering that line count.

## Core and hub behave very differently

Use remainders instead of queried sets (a swap has the same cost on complements). An optimal remainder is a core U, its five pentagons, plus a hub v outside it. For the canonical shore core U=P, any hub in Q works because it attaches once to each P pentagon. All stars are in one orbit by the omitted-label description, so **each** core admits all 25 outside vertices as hubs. The complement of every core is also a core (true for P and Q and transported by the same orbit). There are 252 oriented cores.

A direct local proof of the one-swap components does not need a census of distances. If a pentagon vertex rather than the hub is removed, the unchanged 25 sites still contain four intact pentagons. The old hub has at least four neighbors and must remain the hub of any different optimal completion (other degrees in a pentagon star are at most three). The four residual sites of the partial pentagon form a path and require their unique common-neighbor closure, by girth five and diameter two. The removed vertex was that unique completion. Thus the only one-swap moves between optimal banks change the hub and never change the core.

## Exact gap and frame

Relative to any fixed core U, the intersections with the 252 cores are
```
intersection            0   10   15   25
number of cores          1  125  125    1 .
```
The six-label replay below checks this only against the canonical U; the orbit makes it uniform. A different noncomplementary core can therefore share at most 15 vertices; adding the two hubs raises the common intersection to at most 17. This is a gap of nine swaps. It is attained: for a core B meeting U at 15 and containing v, choose its hub in U∖B.

For clarity the complete remainder histogram relative to a fixed optimum is
```
intersection            2   10    11    12    15    16   17   25  26
number of banks        25  450  1550  1125  1050  1575  500   24   1.
```
It follows from the core histogram rather than comparing millions of pairs. For fixed U the affine group of the given chart is transitive on the 25 possible hubs v outside U. Among the 125 cores B of intersection t, precisely 125(25−t)/25 contain v. When v∈B, the 25 choices of the other hub give 25−t cases of intersection t+2 and t of t+1. When v∉B the alternatives are 26−t cases of t+1 (including coinciding hubs) and t−1 of t. Pairs with the same or complementary cores account for the endpoints of the table.

Let x_U be the balanced sign vector of U in {−1,1}⁵⁰. Each core vertex has two neighbors on its shore and five on the other, and the same is true of the complementary core. Hence A x_U=−3x_U for the Hoffman–Singleton adjacency matrix. Its −3 eigenspace has dimension 21, from the strongly regular relation A²=6I−A+J and trace zero. Normalize by √50 and identify complementary cores as one line. Intersections 10 and 15 give inner products −1/5 and 1/5. For 126 unit representatives the Gram-square sum is 126+126·125/25=756=126²/21. Equality in the trace Cauchy inequality therefore gives a tight frame with frame operator 6I in that eigenspace. The [126 pentagon splits](https://www.math.auckland.ac.nz/~hafner/his.pdf) and the classical line configuration are not new; the calculation identifies them with the quotient of exact Ferrers observation banks and quantifies the jump required to move between quotient classes.

## Compact replay

Use the labels and branch maps in the [six-edge construction](https://github.com/eliottcassidy2000/math/blob/2f2870dfebb282b6a409571724a6677075da77f6/research/hoffman-singleton-6300-stars-as-omitted-matching-labels.md). This builds the explicit banks by those labels, then confirms the intermediate counts; no induced-cycle search is used here.

```js
const n=50,d=7,bs=Array.from({length:n},(_,i)=>1n<<BigInt(i)),A=Array(n).fill(0n);
const add=(u,v)=>{A[u]|=bs[v];A[v]|=bs[u];};
for(let a=0;a<5;a++)for(let b=0;b<5;b++){add(5*a+b,5*a+(b+1)%5);add(25+5*a+b,25+5*a+(b+2)%5);for(let c=0;c<5;c++)add(5*a+b,25+5*c+(b+a*c)%5);}
const nb=A.map(x=>bs.map((b,i)=>x&b?i:-1).filter(i=>i>=0));
if(nb.some(x=>x.length!==d))throw "degree";

const pc=x=>{let n=0;while(x){x&=x-1n;n++}return n};
const B0=((1n<<25n)-1n)|bs[25],hist={},sub={},states=new Set,core=new Set,all=[];
const back=(arr,x)=>arr.find(y=>A[x]&bs[y]);
for(let v=0;v<50;v++)for(let a=0;a<7;a++)for(let b=a+1;b<7;b++){
 const s=nb[v][a],t=nb[v][b],active=nb[v].filter(j=>j!==s&&j!==t);
 const leaf=x=>nb[x].filter(j=>j!==v),L=leaf(s),R=L.map(x=>back(leaf(t),x));
 const T=active.map(u=>L.map(x=>R.indexOf(back(R,back(leaf(u),x)))));
 for(let j=0;j<6;j++){
  let W=bs[v];for(let i=0;i<5;i++){let u=active[i],e=T[i][j];W|=bs[u]|bs[L[e]]|bs[R[e]]|bs[back(leaf(u),L[e])]|bs[back(leaf(u),R[e])]}
  if(pc(W)!==26)throw [v,s,t,j];if(states.has(W))throw "dup";states.add(W);core.add(W^bs[v]);
  const k=pc(W&B0);hist[k]=(hist[k]??0)+1;const flag=v!==25?"differentHub":+(s===27||s===28)+ +(t===27||t===28);(sub[flag]??={})[k]=((sub[flag]??{})[k]??0)+1;
  all.push([v,s,t,j,W]);
 }
}
const out={banks:states.size,cores:core.size,hist,sub};REPORT(out);return {stats:out,all:all.map(([v,s,t,j,W])=>[v,s,t,j,String(W)])};

```
