# True pairwise diameter of the zero-read seed fibers

The [reference-radius result](https://github.com/eliottcassidy2000/math/blob/ff67990f8bc226163d4a842d747296a9ec53913b/research/euler-gilbreath-nine-ten-wheel-exact-fiber-and-diameter.md) gives the largest Hamming distance from the observed tape. Two candidate tapes may disagree even more. The exact free-pair maxima are **57,050** for the nine-test panel capped at 1409, and **42,514** for the ten-test panel capped at 1223. Both use the same observations and [same exact seed](https://github.com/eliottcassidy2000/math/blob/7f7a94e9d3ed66d90211ab5f458783d21478ce22/research/shannon-gilbreath-row110-optimal-nine-prime-panel-decision-diagram.md).

Cut the linked position graph at each singleton layer. On each segment run a product graph on pairs of positions at the same layer. The edge pair contributes one when its two band labels disagree and zero otherwise. Max-plus propagation from the shared left vertex pair to the shared right vertex pair gives the exact local diameter. Both paths concatenate freely across the cuts, so the global diameter is exactly the sum. This proves attainment, not just an upper bound. Both end positions are inferred from the coarse input. It does not assert the competing paths give consecutive primes.

In particular the observed tape does not sit at an endpoint of a diameter in either fiber: its eccentricity is 538 smaller than the diameter in the nine-test case and 280 smaller in the ten-test case.

```js

const N=262144,P=[],F=new Uint8Array(3700000);
for(let p=2;p<F.length&&P.length<N+2;p++)if(!F[p]){P.push(p);for(let j=p*p;j<F.length;j+=p)F[j]=1}
const G=Uint8Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2),lo=G.map(x=>x<3?x:x-((x-3)&2)),alt=G.map(x=>+(x>=3));
function run(cut){
const ok=new Uint8Array(5000000).fill(1);for(let p of P)if(cut.includes(p))for(let j=p+p;j<ok.length;j+=p)ok[j]=0;
const lay=[[3]],ed=[];
for(let i=0;i<N;i++){let W=[],E=[];for(let u of lay[i])for(let b=0;b<=alt[i];b++){let v=u+2*(lo[i]+2*b);if(ok[v]){if(!W.includes(v))W.push(v);E.push([u,v,b]);}}if(!W.length)throw Error("none");lay.push(W);ed.push(E);}
for(let i=N-1;i>=0;i--){ed[i]=ed[i].filter(e=>lay[i+1].includes(e[1]));lay[i]=[...new Set(ed[i].map(e=>e[0]))];}
let last=0,hist={},bubbles=[], terminal=lay[N].length;
for(let i=1;i<=N;i++)if(lay[i].length===1){let w=i-last;if(w>1){bubbles.push([last,i]);hist[w]=(hist[w]??0)+1;}last=i;}
return {cut,hist,bubbles,terminal,last,lay,ed};
}


let rows=[];
for(let cut of [[3,5,13,43,47,67,761,1223,1409],[3,5,7,13,17,47,67,71,761,1223]]){let {lay,ed,bubbles}=run(cut),dia=0,C=0,hs={};
for(const [s,t] of bubbles){let D=new Map([[lay[s][0]+","+lay[s][0],0]]);
for(let j=s;j<t;j++){let G=new Map();for(let [a,b,p] of ed[j])for(let [c,d,q] of ed[j]){let v=D.get(a+","+c);if(v===undefined)continue;let key=b+","+d;G.set(key,Math.max(G.get(key)??-Infinity,v+(p!==q)));}D=G;}let x=D.get(lay[t][0]+","+lay[t][0]);dia+=x;hs[x]=(hs[x]??0)+1;}
rows.push({cut,dia,hs});}if(rows[0].dia!==57050||rows[1].dia!==42514)throw Error(rows);console.log(rows);

```
