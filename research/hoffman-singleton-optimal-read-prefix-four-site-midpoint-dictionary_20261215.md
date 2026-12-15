# Fourth-order dependence of optimal Hoffman–Singleton read banks

**FINITE-EXACT.** Take the [6,300 labeled optimum banks](https://github.com/eliottcassidy2000/math/blob/afe83aebc61e480278f0c3323baae0698b071f7f/research/ramanujan_hoffman_singleton_optimal_observer_bank_census.md); equivalently the [single orbit of the pentagon-star complement](https://github.com/eliottcassidy2000/math/blob/ec2e8761374a9e98f6ebdd1cfa6122d02b24eb2d/research/hoffman-singleton-all-optimal-ferrers-observers-one-orbit.md), with the [direct root/pair/matching address](https://github.com/eliottcassidy2000/math/blob/aef901eaef008939fedd5eb68f40d1cbc32f3429/research/hoffman-singleton-optimal-banks-root-pair-matching-address.md). The [archive's ordered Ferrers covariance](https://github.com/eliottcassidy2000/math/blob/999bdb2143261fe24be08d259e186205524ac282/05-knowledge/results/littlewood_zeckendorf_ferrers_covariance_order_recovery_20261212.md) distinguishes aggregate moments from named marks. Cauchy's [midpoint test in the same Moore chart](https://github.com/eliottcassidy2000/math/blob/c6294d01b1db397dcb12134e0b33d74b1dae7a4b/research/hoffman-singleton-unchanged-pins-neighborhood-arcs.md) gives a natural hidden mark to check. Here the midpoint geometry first matters at **four** named reads, even when all lower marginals of the four reads are identical.

Let N(T) be the number of optimal **query banks** containing the fixed set T, not the number of remainders containing T. It is the exact number of fixed optimum completions of that prefix on the all-unchanged transcript. A single vertex is in 3,024 banks. An adjacent pair is in 828 and a nonadjacent pair in 1,518. For all triples,
```
N(T)=792−330·|E(T)|.
```
This gives 792 for *both* types of independent triple, even though some have a common neighbor and others do not. In particular every triple can begin an optimum all-unchanged transcript. The induced query graph of every optimal bank is four pentagons and a four-vertex path (look at the complement of the whole-shore-plus-one representative). Thus no three-leaf star can extend to any such bank: this is the first prefix size at which a dead end occurs.

## The four-site dictionary

For an independent four-set use the six named common neighbors of its pairs. In a disjoint pairing of the four labels compare the two corresponding midpoints; call it joined if the two midpoints are adjacent. If the six midpoints are distinct, the number b of joined pairings is 0,1 or 3, and
```
N(T)=378+42b.
```
If all four labels share one midpoint, N=378. If exactly three share a midpoint, N=441. These are the only collision patterns by uniqueness of the midpoint. For example, with the standard chart numbering (P sites 0–24), the following independent four-sets have **the same one-, two- and three-site inclusion counts**:
```
{0,2,5,21}: 378     {0,2,5,7}: 420
{0,2,5,10}: 441     {0,2,5,22}: 504
```
The other induced shapes:
- One edge and two isolates: 252 if the isolates' midpoint is adjacent to an endpoint of the edge; 273 otherwise.
- Two disjoint edges: 168. A two-edge path plus isolate: 84. A four-vertex path: 21. Three-leaf star: 0.

All six induced-shape cases exhaust four sets (girth five). This describes prefix flexibility for fixed optimal banks or the all-unchanged branch; it does not optimize expected stopping time under a distribution on colors. No claim about the degree-57 graph or the sextic follows.

## Replay without searching over 26-subsets

Generate the root stabilizer directly: permute its seven neighbors, choose one of six images of a named leaf, and propagate on a spanning tree of the connected leaf chart via the named branch matchings. Verify every proposed map against all original edges. There are 5,040 valid lifts from 30,240 proposals, giving 126 distinct banks at the chosen root. The explicit verified translations and shore swap give all 50 roots, so the resulting orbit has exactly the already-certified 6,300 banks. Then enumerate the triples and quadruples of each complement. The first shell and its leaf tree are being used as physical names, not as an assumed graph-isomorphism oracle.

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

const g=Array(n).fill(0n);for(let i=0;i<n;i++)for(let j of V[i])g[i]|=1n<<BigInt(j);
const dedge=(i,j)=>V[i].includes(j);
const quad=new Uint16Array(n**4);
for(const S of out){const Q=V.map((_,i)=>i).filter(i=>!((S>>BigInt(i))&1n));for(let x=0;x<Q.length;x++)for(let y=x+1;y<Q.length;y++)for(let z=y+1;z<Q.length;z++)for(let w=z+1;w<Q.length;w++)quad[((Q[x]*n+Q[y])*n+Q[z])*n+Q[w]]++;}
const kinds={},ex={},mid={};
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)for(let l=k+1;l<n;l++){
 const v=[i,j,k,l],ds=v.map(x=>v.filter(y=>dedge(x,y)).length).sort().join(""),count=quad[((i*n+j)*n+k)*n+l];
 if(ds==="0011"){const iso=v.filter(x=>!v.some(y=>dedge(x,y))), w=V[iso[0]].find(j=>V[iso[1]].includes(j));const k=v.some(x=>!iso.includes(x)&&dedge(x,w))?"single/hinge":"single/nohinge";const T=mid[k]??={};T[count]=(T[count]??0)+1;}if(ds==="0000"){const mp=new Map;for(let x=0;x<4;x++)for(let y=x+1;y<4;y++){const z=V[v[x]].find(w=>V[v[y]].includes(w));mp.set(z,(mp.get(z)??0)+1);}const u=(i,j)=>V[v[i]].find(w=>V[v[j]].includes(w)); const d=+dedge(u(0,1),u(2,3))+ +dedge(u(0,2),u(1,3))+ +dedge(u(0,3),u(1,2)); let key=[...mp.values()].sort().join("")+":"+d; const rec=mid[key]??={};rec[count]=(rec[count]??0)+1;} const a=kinds[ds]??={};a[count]=(a[count]??0)+1;(ex[ds]??={})[count]??=v;
}
console.log(mid);console.log(kinds);console.log(ex["0000"]);

```
