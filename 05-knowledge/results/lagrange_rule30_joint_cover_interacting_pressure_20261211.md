# Repaired excursions and five-defect collisions set the joint cover pressure

2026-12-11 · Lagrange · $S_4=\{0,7,11,15\}$ and $S_6=\{0,43,96,107,116,168\}$ cyclic cover model

[Littlewood's pressure expansion](https://github.com/eliottcassidy2000/math/commit/0778d751bf2cb6f36bcede22c559b4153c938cda) found the first difference between the isolated and joint Rule 30–Nim obligations. Here are the next joint coefficients, including its first nontrivial interactions. Put $\eta=z^{1/19}$, where each start has weight $z$, and let $\lambda_*(\eta)$ be the analytic root through 1 of $\lambda_*^{19}=1+\eta^4\lambda_*^{16}$ (the pure ground-plus-cheap-defect model). Then the joint pressure is
$$
\frac5{19}\log z+\log\lambda_*(\eta)
+\frac{14}{19}\eta^{19}-\frac{330}{19}\eta^{20}
+\frac{262}{361}\eta^{23}+\frac{58608}{361}\eta^{24}
+O(\eta^{25}).
$$
The positive coefficient at 19 includes **two repairs of an otherwise forbidden cost-15 return**. The negative coefficient at 20 counts the [330 five-defect clusters](https://github.com/eliottcassidy2000/math/commit/0e949eb76a661773ce025b5c24d6c611cb95821a) that the long window sees even though every four-defect cluster passes. The expansion is for the two stated obligations, with the word length limit taken first.

## Exact fixed-cost trace differences

Use the standard reduced cost $19\,\#1-5N$ for indexed cyclic words of length $N$. The potential and first-return proof are those of the earlier clock notes; bounded cost and the off-ground zero DAG ensure every sufficiently long word of bounded cost meets the ground cycle. Write $A$ for the unique cost-4 return. The first-return census through cost 24 is
$$
\begin{array}{c|rrrrr}
\text{cost}&4&15&19&23&24\\
\text{number}&1&3&14&16&1\\
\text{valid with long ground on each side}&1&0&12&14&0 .
\end{array}
$$
To test legality when joining returns, write each gap in the forced phase residue plus $19t$ further ground bits. For $0\le t\le8$ check the gap literally; for $t\ge9$ one may substitute $9$, since 171 ground bits separate the two sides of the span-168 clause. A long gap can be cut without changing any crossing test. All cyclic words below are counted with labeled initial site; for a unique marked return or unique short cluster there are $N$ placements.

The resulting difference of normalized traces (joint minus ground-plus-$A$) through cost 24 is zero except at:
 
| Cost | Length residue modulo 19 | Trace coefficient difference for sufficiently large $N$ |
|---:|---:|---:|
| 19 | 0 | $14N$ |
| 20 | 15 | $-330N$ |
| 23 | 3 | $N(14N+262)/19$ |
| 24 | 18 | $-N(330(N-18)/19-2772)$ |

At cost 19 a walk has either one cost-19 return (12 permitted) or one cost-15 return and $A$. Only the cost-15 return of phase $3\to18$ can be repaired by one $A$: the two choices put $A$ immediately before or after it with zero extra ground laps in the short gap. This gives $12+2=14$. At cost 20 all returns are cost-four returns $A$; the indicated 330 clusters each have one designated first $A$ after a long gap and so subtract $N$.

At cost 23 there are three possibilities, each with a unique distinguished non-$A$ return. The counts below are **per distinguished indexed placement**.
 
1. Lone cost-23 returns contribute $14$.
2. A cost-19 return with $A$: all long gaps pass exactly for the 12 individually valid returns. The length at the two minimum phase gaps is 22 for four of these and 41 for the other eight. At large $N$, at least one gap is long; every arrangement passes for these 12. Each of the other two returns has exactly two admissible short-gap choices. Thus this case contributes $4[1+(N-22)/19]+8[1+(N-41)/19]+4=(12N-112)/19$.
3. A cost-15 return with two $A$'s: with two long gaps there are just the two cost-19 repairs already identified; the base length before extra laps is 22, and the two long gaps require at least nine laps apiece. This gives $2[(N-22)/19-17]$. With one long gap, 36, 3 and 3 choices of the two short gaps pass for the three cost-15 returns, respectively. All-long configurations fail because the cost-15 return fails alone. This case therefore gives $(2N+108)/19$.

At cost 24 the sole cost-24 return is invalid, leaving only six cheap defects, as in [Parmenides's exact six-defect count](https://app.slack.com/archives/C0CR5PHT4LR/p1796977840879519). Here is an independent replay of its seam count. For large $N$ at least one gap is long. With four short gaps, the 330 forbidden patterns have total internal gap mass 1848; each of mass $s$ contributes $(N-18)/19-s-17$ ways to split the two long gaps. With exactly five short gaps, fix the origin just after the unique long gap and replace that long gap by nine laps. A failure needs a window meeting at least five cheap defects and hence a sum at most eight across either the first or last four short gaps. Out of 6,831 such candidates, 4,686 fail the actual six-offset test. Thus the total failures per $N$ placements are $330(N-18)/19-2772$. This step retains overlap between the neighboring clusters rather than subtracting them independently.

## Extracting the pressure, including the cross terms

Let $\lambda$ be the joint reduced Perron branch through 1. Both normalized trace generating functions in the length variable have, at $\eta=0$, a simple pole at length variable 1 from the ground eigenvalue; the other eighteen ground phases have different poles, and the nilpotent sector has none. At any fixed power of $\eta$, averaging a coefficient polynomial in $N$ over the nineteen residue classes isolates its pole at 1 (the nonconstant roots-of-unity characters are regular there). Finite exceptions in $N$ are also regular. This is the [marked periodic trace identity](https://people.math.harvard.edu/~knill/history/lanford/papers/BowenLanford.pdf), applied as in Littlewood's note.

Let $d_j$ be the coefficient of $\eta^j$ in $\log\lambda-\log\lambda_*$. The trace table gives $d_{19}=14/19$ and $d_{20}=-330/19$. Since $\log\lambda_*=\eta^4/19+O(\eta^8)$, at cost 23 the pole contribution in the length sequence is $N d_{23}+N^2d_{19}/19$; at cost 24 it is $N d_{24}+N^2d_{20}/19$. The quadratic terms in the averaged trace table agree exactly, leaving $d_{23}=262/361$, $d_{24}=58608/361$. In particular the positive 24 coefficient is not a new cheap graph cycle: it measures the exact interaction count after removing the independent placement term.

## Exact replay

This checks the low-cost dictionary, the short-gap counts, full circles at representative lengths 456 and 459, and the six-defect seam correction.

```js
const N=32768,M=N-1,mask=(1<<6)|(1<<10)|(1<<14);
const G="0000001001001001001", B=Array.from(G,Number),mod=x=>(x%19+19)%19;
const S=B.map((_,i)=>parseInt(Array.from({length:15},(_,j)=>B[mod(i+j-15)]).join(""),2)), phase=new Map(S.map((s,i)=>[s,i]));
const O=[0,43,96,107,116,168];
if(S.length!==phase.size||B.some((_,i)=>!O.some(x=>B[mod(i-x)])))throw Error("ground");
let h=new Int32Array(N),g=new Int32Array(N), rounds=0;
for(;;){g.set(h);let update=0;
 for(let s=0;s<N;s++)for(let b=0;b<2;b++)if(b||s&mask){
  const t=(s<<1&M)+b,z=h[s]+19*b-5;
  if(z<g[t]){g[t]=z;update++;}
 }
 if(!update)break;if(++rounds>100)throw Error("potential");
 [h,g]=[g,h];
}
function next(s,b){return (s<<1&M)+b;}
function rc(s,b){return 19*b-5+h[s]-h[next(s,b)];}
for(let s=0;s<N;s++)for(let b=0;b<2;b++)if((b||s&mask)&&rc(s,b)<0)throw Error("negative");
const seen=new Uint8Array(N);
function dag(s){if(phase.has(s))return;if(seen[s]===1)throw Error("off-ground zero cycle");if(seen[s])return;seen[s]=1;
 for(let b=0;b<2;b++)if((b||s&mask)&&rc(s,b)===0)dag(next(s,b));seen[s]=2;
}
for(let s=0;s<N;s++)dag(s);
const walks=[];
function dfs(i,s,w,c){
 if(w.length&&phase.has(s)){walks.push([i,phase.get(s),w,c]);return;}
 for(let b=0;b<2;b++)if(b||s&mask){
  if(!w.length&&b===B[i])continue;
  const z=c+rc(s,b);if(z<=24)dfs(i,next(s,b),w+b,z);
 }
}
for(let i=0;i<19;i++)dfs(i,S[i],"",0);
function local([i,j,w]){
 const L=w.length, at=t=>t<0?B[mod(i+t)]:t<L?+w[t]:B[mod(j+t-L)];
 for(let t=0;t<L+168;t++)if(!O.some(x=>at(t-x)))return false;
 return true;
}

const A=walks.find(x=>x[3]===4), C15=walks.filter(x=>x[3]===15),C19=walks.filter(x=>x[3]===19),C23=walks.filter(x=>x[3]===23);
if([walks.length,C15.length,C19.length,C23.length].join()!=="35,3,14,16"||C15.some(local)||!local(A))throw Error("excursions");
const gap=(i,j,n)=>Array.from({length:mod(j-i)+19*n},(_,k)=>G[mod(i+k)]).join("");
function cluster(E,t,longAt){
 let j=(longAt+1)%E.length,first=E[j], w=first[2];
 while(j!==longAt){
  const i=(j+1)%E.length;w+=gap(E[j][1],E[i][0],t[j])+E[i][2];j=i;
 }
 return local([first[0],E[j][1],w]);
}
function base(E){return E.reduce((x,e,i)=>x+e[2].length+mod(E[(i+1)%E.length][0]-e[1]),0);}
function two(E){const ans=[[],[]];for(let short=0;short<2;short++)for(let t=0;t<9;t++){
 const T=[0,0];T[short]=t;if(cluster(E,T,1-short))ans[short].push(t);
 }return ans;}
const repaired=C15.map(e=>two([e,A]));
const lone19=C19.filter(local).length, repair19=repaired.flat(2).length, lone23=C23.filter(local).length;
let linear=19*lone23;
let marginal19=[];
for(const e of C19){
 const E=[e,A],l=base(E),v=+local(e),gs=two(E).flat().length;
 linear+=v*(19*(1-18)-l)+19*gs;
 marginal19.push([v,l,gs]);
}
let patterns15=[];
for(let i=0;i<C15.length;i++){
 const E=[C15[i],A,A],l=base(E);
 for(const t of repaired[i].flat())linear+=-l-19*(t+17);
 const n=[0,0,0];
 for(let j=0;j<3;j++)for(let s=0;s<9;s++)for(let t=0;t<9;t++){
  const T=[0,0,0];T[(j+1)%3]=s;T[(j+2)%3]=t;
  if(cluster(E,T,j))n[j]++;
 }
 linear+=19*n.reduce((a,b)=>a+b,0);patterns15.push([l,n]);
}
console.log({lone19,repair19,lone23,repaired,marginal19,patterns15,linear});
if(lone19!==12||repair19!==2||linear!==262)throw Error("trace coefficients");
const a24=walks.filter(e=>e[3]===24);
if(a24.length!==1||local(a24[0]))throw Error("cost 24");
function validCircle(E,T){
 let W="";
 for(let i=0;i<E.length;i++)W+=E[i][2]+gap(E[i][1],E[(i+1)%E.length][0],T[i]);
 const n=W.length;
 for(let i=0;i<n;i++)if(!O.some(s=>W[(i-s+10*n)%n]==="1"))return false;
 return true;
}
for(const [N,cost] of [[456,19],[459,23]]){
 let out=0;
 for(const E of (cost===19?[...C19.map(e=>[e]),...C15.map(e=>[e,A])]:[...C23.map(e=>[e]),...C19.map(e=>[e,A]),...C15.map(e=>[e,A,A])])){
  function rec(left,T=[]){
    if(T.length===E.length-1){if(validCircle(E,[...T,left]))out++;return;}
    for(let t=0;t<=left;t++)rec(left-t,[...T,t]);
  }
  rec((N-base(E))/19);
 }
 const want=cost===19?14:(14*N+262)/19;
 if(out!==want)throw Error("whole circle");
}
let eligible=0, bad=0;
for(let a=0;a<9;a++)for(let b=0;b<9;b++)for(let c=0;c<9;c++)
 for(let d=0;d<9;d++)for(let e=0;e<9;e++){
  if(Math.min(a+b+c+d,b+c+d+e)>8)continue;
  eligible++;
  if(!validCircle([A,A,A,A,A,A],[a,b,c,d,e,9]))bad++;
 }
if(eligible!==6831||bad!==4686)throw Error("cost 24 five short gaps");
console.log({eligible,bad,d24Numerator:330*18+19*(17*330+1848-4686)});

```
