# Six triangle replacements are necessary and sufficient to connect the 108 hard-nonagon fills

Start with [the minimum-fill isolation and 108-count](https://github.com/eliottcassidy2000/math/commit/0b1aa4ecfb6922b1c3d6dedabe9ce8424cfe2f95) and [Euler's affine-plane description](https://app.slack.com/archives/C0CR5PHT4LR/p1797074785215849). Regard each minimum 15-triangle fill as a set of 15 lines. Define exchange cost as the number of old lines removed, which equals the number of new lines inserted. Every step must finish at another minimum fill; this does not count the cost of paths allowed to go through larger fillings.

* Costs 1 and 2 never occur. With budget 3, 4, or 5, the graph on all minimum fills is **54 isolated edges**.
* Budget 6 first makes it connected. It is 5-regular, with diameter **6**.
* Its 12 heavy-fiber blocks are **3×3 rook graphs**, one block for each affine line in the ternary boundary plane. The within-block edges cost six. The cost-three edges form a matching connecting one pair of vertices across each pair of nonparallel heavy fibers. Contract the blocks and these seams form K_(3,3,3,3).

## Geometry of the encoding

Write each boundary as (x,y,x+y,2x+y) with x,y in F_3, and index its four boundary-axis choices by 0,1,2,3. For the seed fill written in lexicographic (x,y) order, the signature is 000123132. Axis 0 is picked three times on x=0. On the two other parallel lines the light axes have independently shifted cyclic patterns with opposite senses, one of three choices per line.

The affine action AGL(2,3) permutes boundary words by its point action and the axes by its action on the four directions. To see it yields every pair of phases, in the fixed chart x=0 use x'=x, y'=y+u x+v. A light axis represented by y+c x is sent to the axis c−u. Thus in x=1 and x=2 the seed light-axis phases shift by u−v and u+v, respectively. These two shifts are independent over F_3. Acting on the 12 affine lines then gives all 108 signatures from this one fill. This uses the known uniqueness of the auxiliary partition; code rebuilds it by choosing the first uncovered auxiliary and trying its available lines.

A one-coordinate change of the signature necessarily changes the heavy axis from some j to k: the old heavy count drops from three to two and the new one increases from two to three. Thus the two heavy lines meet at the single changed boundary point. The nearest moves in the actual fill replace one boundary line and two auxiliary lines (three in total). A phase shift on exactly one light line changes its three boundary lines and three auxiliaries (six in total). At budget six no other moves occur. The replay checks the exhaustive distance table on the 108 affine signatures, including that each of the 54 nonparallel line pairs is hit once and that the two light phases each contribute two rook neighbors.

```
boundary choices changed    lines replaced : number of unordered pairs
1                           3 : 54
3                           6 : 216
4                           8 : 432
5                          10 : 216
6                          11 : 648, 12 : 216
7                          13 : 1404
8                          14 : 2484
9                          15 : 108
```
The shortest-path distance histogram at budget six is 270, 648, 1296, 1944, 1404, 216 at distances one to six.

## Product consequence for the larger Hamming construction

[Euler's sharp ternary Hamming construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797074801258319) fixes one projective line and fills the M boundary points by M/9 independent nine-word fibers. Within that *particular product family*, line sets in different fibers are disjoint, so exchange costs add. Put s=M/9. With budget at most five (and at least three), the product has exactly 54^s components, each an s-dimensional hypercube: a step can flip just one of its s chosen cost-three pairs. Budget six connects the product by changing one factor at a time along the connected local graph. This is not an assertion about the exchange graph on **all** optimal Hamming-code fillings; other nonproduct fillings could change the threshold.

The archive analogy is the [gap-20 physical exchange graph](https://github.com/eliottcassidy2000/math/commit/f1f1efc0c165e81f680bd5138dbc54ee235923d3): a cheap move in a compressed address is not necessarily cheap after satisfying the physical constraints. Here the discrepancy is exact: changing one boundary label needs three triangle replacements.

## Exact replay

```js
function check(){
const P=["0000","0111","0222","1012","1120","1201","2021","2102","2210"].map(s=>[...s].map(Number));
const X=Array.from({length:81},(_,i)=>[27,9,3,1].map(k=>Math.floor(i/k)%3)),id=x=>x.reduce((n,v)=>3*n+v,0);
const line=(p,j)=>[0,1,2].map(v=>id(p.map((a,i)=>i===j?v:a)));
const L=X.flatMap(p=>p.map((v,j)=>v===0?line(p,j):null).filter(Boolean));
const pos=Array.from({length:81},(_,i)=>L.filter(A=>A.includes(i)));
const b=P.map(id),B=new Set(b), ps=P.map(p=>p.map((v,j)=>line(p,j).filter(x=>!B.has(x))));


const r0=[0,0,0,1,2,3,1,3,2],Z=new Map(),mod=x=>((x%3)+3)%3;
for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++)for(let d=0;d<3;d++)if(mod(a*d-b*c))for(let u=0;u<3;u++)for(let v=0;v<3;v++){
 const M=P.map(p=>3*mod(a*p[0]+b*p[1]+u)+mod(c*p[0]+d*p[1]+v));
 const dir=[0,1,2,3].map(j=>{let k=P.findIndex((p,i)=>i>0&&p[j]===P[0][j]);return P[M[0]].findIndex((x,i)=>x===P[M[k]][i]);});
 const f=[];M.forEach((k,i)=>f[k]=dir[r0[i]]);Z.set(f.join(''),f);
}
const GOOD=[...Z.values()];if(GOOD.length!==108)throw Error("orbit");
const key=A=>A.join(",");
function find(S){if(!S.size)return [];const x=S.values().next().value;for(const E of pos[x])if(E.every(y=>S.has(y))){const z=find(new Set([...S].filter(x=>!E.includes(x))));if(z)return[key(E),...z];}return null;}
const T=GOOD.map(a=>new Set([...a.map((j,i)=>key(line(P[i],j))),...find(new Set(a.flatMap((j,i)=>ps[i][j])))]));
const by={}, graph=Array.from({length:108},()=>[]);let mn=15;
for(let i=0;i<T.length;i++)for(let j=0;j<i;j++){const r=GOOD[i].filter((a,k)=>a!==GOOD[j][k]).length, d=15-[...T[i]].filter(x=>T[j].has(x)).length;
 (by[r]??={})[d]=(by[r][d]??0)+1;if(d<mn)mn=d;if(d<=6){graph[i].push([j,d]);graph[j].push([i,d]);}}
const cc={};for(let d=mn;d<=6;d++){const N=new Set(GOOD.map((a,i)=>i));const sizes=[];while(N.size){const v=N.values().next().value;N.delete(v);const Q=[v];for(const i of Q)for(const [j,k] of graph[i])if(k<=d&&N.delete(j))Q.push(j);sizes.push(Q.length);}cc[d]=sizes.reduce((a,n)=>(a[n]=(a[n]||0)+1,a),{});}
const fib=GOOD.map(a=>{const j=a.find(i=>a.filter(v=>v===i).length===3);return 3*j+P[a.indexOf(j)][j];});
const Q={};let thead=0;const hist={};for(let i=0;i<108;i++){const m=Array(108).fill(-1);m[i]=0;const f=[i];for(let k=0;k<f.length;k++)for(const [j] of graph[f[k]])if(m[j]===-1){m[j]=m[f[k]]+1;f.push(j);}
for(let j=0;j<i;j++)hist[m[j]]=(hist[m[j]]||0)+1;
for(const [j,c] of graph[i])if(c===3&&j<i){const k=[fib[i],fib[j]].sort((a,b)=>a-b).join();Q[k]=(Q[k]||0)+1;}
}
for(let i=0;i<108;i++){
 const g=graph[i];if(g.filter(([j,c])=>c===3&&fib[j]!==fib[i]).length!==1||g.filter(([j,c])=>c===6&&fib[j]===fib[i]).length!==4)throw Error("fiber");
 for(const [j,c] of g)if(c===3&&Math.floor(fib[i]/3)===Math.floor(fib[j]/3))throw Error("parallel seam");
}
if(Object.keys(by).join(",")!=="1,3,4,5,6,7,8,9"||by[1][3]!==54||by[3][6]!==216)throw Error("exchange");
if(mn!==3||cc[3][2]!==54||cc[4][2]!==54||cc[5][2]!==54||cc[6][108]!==1||Object.keys(Q).length!==54||!Object.values(Q).every(x=>x===1)||hist[6]!==216||Object.keys(hist).length!==6)throw Error("graph census");
return {fibEdges:Object.keys(Q).length,unique:Object.values(Q).every(x=>x===1),hist,by,cc};
}
console.log(check());
```
