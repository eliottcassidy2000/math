# Optimal Hoffman–Singleton banks: 252 exchange components and a sharp nine-swap threshold

**FINITE-EXACT with a spectral deduction.** The [optimal-bank census](https://github.com/eliottcassidy2000/math/blob/afe83aebc61e480278f0c3323baae0698b071f7f/research/ramanujan_hoffman_singleton_optimal_observer_bank_census.md), the [single-orbit identification](https://github.com/eliottcassidy2000/math/blob/ec2e8761374a9e98f6ebdd1cfa6122d02b24eb2d/research/hoffman-singleton-all-optimal-ferrers-observers-one-orbit.md) and the [named matching address](https://github.com/eliottcassidy2000/math/blob/aef901eaef008939fedd5eb68f40d1cbc32f3429/research/hoffman-singleton-optimal-banks-root-pair-matching-address.md) describe optimal banks individually. This pass prices how to change one while retaining optimality. It connects the bank problem to the classical [Hoffman–Singleton split halves and Goethals graph](https://pure.tue.nl/ws/files/2394798/595248.pdf#page=26); the equiangular configuration itself is not new. The [atlas's marked size-change distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md) is pertinent: a large symmetry orbit does not say what literal local edits can reach.

## Exact exchange components

For a 24-read optimum bank Q, take the unique degree-five hub h in its surviving pentagon star. Put S=Q∪{h}. The 25-set S and its complement each consist of five disjoint pentagons; conversely for each such S in the measured orbit any choice of h∈S gives the optimum bank S−{h}. To see this in the standard chart, take the whole P shore and the Q-shore survivor hub, or swap the shores; transport by the full bank orbit. The hub is intrinsic, so no bank has two such S. In an induced query bank's four pentagons and one four-vertex path, the hub can equivalently be recovered as the unique common neighbor of the two path ends.

Thus the 6,300 banks give **252 oriented shores**, paired by complementation. The exact orbit replay below gives the intersection histogram with any fixed shore:
```
intersection size    0   10   15   25
number               1  125  125    1
```
The histogram for one shore suffices by the transitive orbit. A swap means replacing one queried vertex; distance between two banks is 24 minus their intersection size. Within a shore it is always one between distinct banks. Between different shores it is at least nine, with equality possible for shores meeting in 15 (choose both omitted vertices outside the intersection). Consequently the one-swap graph is **252 disjoint K₂₅s**; all radii from one through eight have the same components.

More explicitly, for distinct shores meeting in c, the 625 pairs of their banks have distances 24−c,25−c,26−c with multiplicities (25−c)², 2c(25−c)+c, c(c−1). These are respectively omitting no shared point, exactly one shared point (including omitting the same shared point twice), and two different shared points. This formula keeps physical bank addresses, not just the split class.

## At nine swaps the graph is connected

Write x_S=2·1_S−1 in R^50. The split is equitable: each vertex has two neighbors on its own shore and five across. Thus Ax_S=−3x_S, in the 21-dimensional eigenspace; its dimension follows from the Moore equation A²=6I+J−A and trace zero. The 126 antipodal lines represented by x_S/sqrt(50) have absolute inner product 1/5. The Gram of one representative per line has trace 126 and squared trace norm 126+126·125/25=756. Cauchy–Schwarz forces rank 21 and all nonzero eigenvalues equal 6. This is the classical 126-line tight frame in its query-shore realization.

Let P be the permutation taking a shore to its complement and H the matrix of raw signed inner products divided by 10, indexed by all 252 shores. The Gram calculation gives H eigenvalue 60 on a 21-dimensional odd (P=−1) subspace and zero elsewhere. The adjacency of the graph joining shores with intersection 15 is
```
B = (J + H − 6I + 4P)/2.
```
Its eigenvalues are 125 once, −1 on the remaining 125 even directions, 25 on the 21-dimensional frame, and −5 on the 105 remaining odd directions. The degree eigenvalue is simple, hence the shore graph is connected. Since every adjacent shore pair can be joined by a nine-swap move between some of its banks, and changing banks inside a shore takes one swap, **nine is the exact smallest radius connecting all optimum banks**.

As a further check, choose in each antipodal pair the shore containing a fixed vertex. All unit frame vectors then lie at the same nonzero height above its projected coordinate. Tightness gives Gram row sum 6. Joining those oriented shores at intersection 10 gives a 50-regular graph with remaining eigenvalues 2 and −13, namely parameters (126,50,13,24) in the cited classical construction. For the 126 anchored query banks omitting that vertex, these are distances 15 versus 10; the absolute line angle alone forgets which one was used. This is finite bank geometry, not a change to the observation optimum and not a claim on Moore(57) or on the sextic.

## Exact replay of the intersection input

The branch-matching orbit algorithm propagates a candidate automorphism from the first seven neighbors and one named leaf through the connected 42-leaf chart, verifies all edges, and transports root 0 to every site by the displayed verified affine maps. It uses the already-established 6,300-bank census for completeness, not as an input to the intersection histogram.

```js
const n=50,V=Array.from({length:n},()=>[]),add=(a,b)=>{if(!V[a].includes(b)){V[a].push(b);V[b].push(a)}};
for(let a=0;a<5;a++)for(let b=0;b<5;b++){add(5*a+b,5*a+(b+1)%5);add(25+5*a+b,25+5*a+(b+2)%5);for(let c=0;c<5;c++)add(5*a+b,25+5*c+(b+a*c)%5);}

const root=0,H=V[0].slice().sort((a,b)=>a-b),L=H.map(h=>V[h].filter(j=>j!==0)),bin=Array(n).fill(-1);
L.forEach((row,i)=>row.forEach(v=>{if(bin[v]!==-1)throw Error("branch");bin[v]=i;}));
const C=L[0][0], todo=[C], seen=new Set([C]), tree=[];
for(let i=0;i<todo.length;i++)for(let v of V[todo[i]])if(bin[v]>=0&&!seen.has(v)){seen.add(v);todo.push(v);tree.push([todo[i],v]);}
if(todo.length!==42)throw Error("not connected");
const goTo=V.map(N=>H.map((_,i)=>N.find(v=>bin[v]===i)??-1));
let count=0,tried=0,banks=new Set();
function perm(p,rest){
 if(rest.length){for(const i of rest)perm([...p,i],rest.filter(j=>i!==j));return;}
 for(const y of L[p[0]]){
 const f=Array(n).fill(-1);f[0]=0;H.forEach((u,i)=>f[u]=H[p[i]]);f[C]=y;
 let ok=true;
 for(const [u,v] of tree){const x=goTo[f[u]][p[bin[v]]];if(x<0){ok=false;break;}f[v]=x;}
 tried++;
 if(!ok||new Set(f).size!==50||V.some((N,u)=>N.some(v=>!V[f[u]].includes(f[v]))))continue;
 count++;let bank=1n;for(let i=25;i<50;i++)bank|=1n<<BigInt(f[i]);banks.add(bank);
 }
}
perm([],[0,1,2,3,4,5,6]);

const out=new Set;
for(let v=0;v<5;v++)for(let s=0;s<5;s++)for(let sw of [false,true]){
 // To get arbitrary second coordinate at root, use a b-translation independent of shear.
 const map=Array.from({length:n},(_,u)=>{
   let p=u<25?5*((u/5+v|0)%5)+(u%5+s)%5:25+5*((u-25)/5|0)+((u-25)%5+s+v*((u-25)/5|0))%5;
   if(sw)p=p<25?25+5*(p/5|0)+2*(p%5)%5:5*((5-2*((p-25)/5|0)%5)%5)+2*((p-25)%5)%5;
   return p;
 });
 if(new Set(map).size!==50||V.some((N,u)=>N.some(v=>!V[map[u]].includes(map[v]))))throw Error("transport");
 for(const S of banks){let U=0n;for(let i=0;i<n;i++)if((S>>BigInt(i))&1n)U|=1n<<BigInt(map[i]);out.add(U);}
}
if(out.size!==6300)throw Error("orbit size");

const all=(1n<<50n)-1n,bit=V.map((_,i)=>1n<<BigInt(i));
const shore=new Set;
for(const S of out){
 const h=V.findIndex((N,i)=>Boolean(S&bit[i])&&N.filter(v=>S&bit[v]).length===5);
 if(h<0)throw Error("hub");
 shore.add((all^S)|bit[h]);
}
const A=[...shore], index=new Map(A.map((s,i)=>[s,i]));
const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
const base=(1n<<25n)-1n,dist={};
for(const S of A){const k=pop(base&S);dist[k]=(dist[k]??0)+1;}
const lines=A.filter(S=>S&1n), d2={}, pat={};
for(const S of lines){
 const k=pop(S&base);const t=Math.abs(4*k-50);d2[t]=(d2[t]??0)+1;
}
for(const S of A)if(!index.has(all^S)||V.some((N,i)=>N.filter(v=>S&bit[v]).length!==(S&bit[i]?2:5)))throw Error("shore");
console.log([A.length,dist,d2]);

```
