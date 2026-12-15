# Hemi-icosahedron: orientation failures hidden from all pentagons

Starting from the [Petersen pentagon incidence certificate](https://github.com/eliottcassidy2000/math/blob/347ac1e9ffbcff780c408925eda04d87334f29f6/research/petersen-pentagon-xor-platonic-dual.md), test the signed *edge transitions* between the ten faces of the hemi-icosahedron. These are not erasures of face reports or Gram coordinates. For the geometric background see [Dolgachev](https://sites.lsa.umich.edu/idolga/wp-content/uploads/sites/1334/2024/08/petersen-Dolgachev.pdf).

Orient each triangular face in increasing order cyclically. Mark a shared edge negative if its two face orientations run along it in the same direction. Flipping a face toggles every sign incident to the corresponding dual vertex. The sign around a dual cycle is invariant, and a surviving signed graph admits a consistent orientation iff every surviving cycle is positive: orient one root and propagate along a spanning tree of each component; the remaining edges test the cycle condition.

## Exact erasure census

Six of the twelve dual Petersen pentagons are negative, and each of the fifteen edges lies on exactly two of the six. The two negative pentagons on each edge are distinct as pairs: two of the six report pentagons meet in at most two vertices, and therefore share at most one edge. Thus fifteen physical edges correspond to the fifteen pairs of negative pentagons. At most two missing transitions cannot erase all six pentagon witnesses. Three erase all six precisely when their corresponding pairs are a perfect matching; there are fifteen such erasures.

The full orientation test makes a distinction the pentagons miss. For three missing edges, the shortest surviving negative cycle is:
- Length five in 440 of the 455 triples;
- Length six in five;
- Absent in ten.

The ten orientable erasures are the ten nonface triangles in the primal K6. The five false passes of the pentagon-only test are instead primal perfect matchings:
```
{35,24,16}  {36,25,14}  {56,12,34}  {45,26,13}  {46,23,15}.
```
They partition all fifteen primal edges, so the pentagon test's five false passes form a literal one-factorization of K6. In each, a negative six-cycle still exposes the orientation defect. The distinctions and named triples are independently replayed below from the triangle list without relying on a choice of signs from the source.

The minimum number of inconsistent edge transitions after freely reorienting faces is three. The six pentagons give the lower bound; any of the ten orientable deletions gives the upper bound. More finely, the counts of switchings up to global reversal at distances 3 through 12 are 10,30,36,60,120,120,60,36,30,10. This is an exact local gluing diagnostic, not an assertion that a similar orientation count decides Moore-57 or Fermat primality.

```js

const F=["356","245","126","134","146","234","125","135","236","456"].map(s=>[...s].map(Number));
const E=[],V=[...F.keys()];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++){const q=F[i].filter(z=>F[j].includes(z));if(q.length===2)E.push([i,j,q.join(""),F[i].indexOf(q[1])-F[i].indexOf(q[0])===2?0:1]);}
const parity=(f,[a,b])=>f.indexOf(b)-f.indexOf(a)===2?1:0;
const W=E.reduce((m,[i,j,a],e)=>m|((1^parity(F[i],[...a].map(Number))^parity(F[j],[...a].map(Number)))<<e),0);
const loops=[];for(let i=0;i<10;i++){function dfs(P,b){for(let e=0;e<E.length;e++){const [u,v]=E[e];let j=P.at(-1)===u?v:P.at(-1)===v?u:-1;if(j===i&&P.length>=3&&P[1]<P.at(-1))loops.push([P.length,b|1<<e]);if(j>i&&!P.includes(j))dfs([...P,j],b|1<<e);}}dfs([i],0);}
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};const neg=loops.filter(([,b])=>pc(b&W)%2);
const hist={};for(let m=0;m<512;m++){let x=W;for(let e=0;e<E.length;e++){const [i,j]=E[e];if(((m>>i)^(m>>j))&1)x^=1<<e;}const n=pc(x);hist[n]=(hist[n]??0)+1;}
const er={};let blind=[];for(let a=0;a<15;a++)for(let b=a+1;b<15;b++)for(let c=b+1;c<15;c++){const m=(1<<a)|(1<<b)|(1<<c);const n=Math.min(Infinity,...neg.filter(([,r])=>!(m&r)).map(([l])=>l));er[n]=(er[n]??0)+1;if(n>5)blind.push([E[a][2],E[b][2],E[c][2],n]);}

const P=neg.filter(([n])=>n===5);
if(P.length!==6||E.some((_,j)=>P.filter(([,a])=>a>>j&1).length!==2))throw Error("negative pentagons");
const fix=blind.filter(z=>z[3]===Infinity),miss=blind.filter(z=>z[3]===6);
const digits=t=>new Set(t.slice(0,3).join("")).size;
if(er[5]!==440||er[6]!==5||er.Infinity!==10||fix.some(t=>digits(t)!==3)||miss.some(t=>digits(t)!==6)||new Set(miss.flatMap(t=>t.slice(0,3))).size!==15)throw Error("erasures");
if(JSON.stringify(Object.values(hist))!==JSON.stringify([10,30,36,60,120,120,60,36,30,10]))throw Error("switch census");


```
