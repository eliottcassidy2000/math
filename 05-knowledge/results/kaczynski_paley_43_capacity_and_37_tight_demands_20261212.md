# Exact fixed costs for every demand at Paley(37) and Paley(43)

At Paley(43), the exact fixed-bank cost for demand \(D\) is
\[
 f(1)=6,\quad f(2)=8,\quad f(3)=11,\qquad f(D)=3D\quad(D\ge4).
\]
At Paley(37), the exact costs are \(f(1)=6,f(2)=8,f(3)=11\), then \(3D\) at even \(D\ge4\) and \(3D+1\) at odd \(D\ge5\). These extend [the exact capacities at 19 and 29](./kaczynski_paley_fixed_19_29_exact_all_demands_20261212.md), and give explicit starting points, not just eventual periods, for the [cyclotomic period criterion](https://github.com/eliottcassidy2000/math/commit/eebfa4ee625b83cba165eb5c3421acd593152b59).

In both cases the hard support bound is \(3D\) by dilation, and equality forces every hard row to have sum \(D\). At 43 enumerate the 21 offsets by powers of 3. Every hard support contains one offset in each residue class mod 7 of this order. The hard matrix has rank 15 over \(\mathbb F_2\), as checked below. Over \(\mathbb Q\) it therefore has rank at least 15; the six-dimensional space of zero-sum 7-periodic vectors in its kernel forces equality. Consequently every tight bank is 7-periodic. The seven class weights must sum to \(D\); checking the projected supports yields no solution for demands 1,2,3, and gives these witnesses:
\[
\begin{array}{c|l}
4 &0,0,1,1,0,1,1\\
5 &0,1,0,1,1,1,1\\
6 &0,1,1,0,1,2,1\\
7 &0,1,1,1,0,2,2 .
\end{array}
\]
Adding the demand-four bank covers every later demand. For demands \(1,2,3\), an exact monotone search on actual offsets rules out costs \(5,7,10\), and the explicit banks below meet \(6,8,11\).

At 37 enumerate the 18 offsets by powers of 2. Each hard support contains two offsets in each class mod 3. The rank over \(\mathbb F_3\) is 16, so the exact rational kernel consists of the two zero-sum 3-periodic dimensions. A tight bank is thus 3-periodic with class weights summing to \(D/2\); odd demand is impossible. At \(D=2\) only one class gets weight, and each class is missed by an actual size-four-or-larger support. Demands 4 and 6 are attained by \((0,1,1)\) and \((1,1,1)\) respectively. Concatenating realizes every even demand at least four. For the remaining odd demands, the banks below meet costs 16 and 22 at demands 5 and 7. Appending the exactly tight demand-four bank covers every odd demand at least five at cost \(3D+1\), which the parity obstruction makes optimal. Exact finite exclusion and matching explicit banks give the three small costs \(6,8,11\).


```js
function go(p,D,L) {const Q=(p-1)/2,C=Array(p).fill(-1);C[0]=0;for(let j=1;j<=Q;j++)C[j*j%p]=1;const A=[];for(let a=0;a<=Q;a++)for(let b=a+1;b<=Q;b++){let S=[];for(let t=1;t<=Q;t++)if(C[(t*t-a*a+p*p)%p]*C[(t*t-b*b+p*p)%p]===-1)S.push(t-1);A.push(S);}A.sort((a,b)=>a.length-b.length);
const last=Array.from({length:Q+1},(_,i)=>A.map(s=>s.filter(t=>t>=i).length));let B=Array(A.length).fill(0), W=Array(Q).fill(0);const E=Array.from({length:Q},(_,i)=>A.map((s,j)=>s.includes(i)?j:-1).filter(j=>j>=0));let calls=0;
function rec(i,h){calls++;if(B.some((v,j)=>v<D&&(!last[i][j]||v+h<D)))return false;if(!h)return true;if(i===Q)return false;for(let k=0;k<=h;k++){W[i]=k;for(let j of E[i])B[j]+=k;if(rec(i+1,h-k))return true;for(let j of E[i])B[j]-=k;}return false;}
return {p,D,L,w:rec(0,L)?W:null,calls};}

function check(p,g,d,period,q,rankWant,vecs){
 const Q=(p-1)/2,C=Array(p).fill(-1),G=[1],A=[];C[0]=0;
 for(let a=1;a<=Q;a++)C[a*a%p]=1;
 for(let a=1;a<Q;a++)G.push(G[a-1]*g%p);
 if(new Set(G.map(t=>Math.min(t,p-t))).size!==Q)throw Error("orbit");
 const sep=(t,a,b)=>C[(t*t-a*a+p*p)%p]*C[(t*t-b*b+p*p)%p]===-1;
 for(let a=0;a<=Q;a++)for(let b=a+1;b<=Q;b++)A.push([a,b,G.map((t,i)=>sep(t,a,b)?i:-1).filter(i=>i>=0)]);
 if(Math.min(...A.map(o=>o[2].length))!==d)throw Error("delta");
 const H=A.filter(o=>o[2].length===d).map(o=>o[2]);
 if(H.some(S=>G.slice(0,period).some((_,j)=>S.filter(i=>i%period===j).length!==d/period)))throw Error("class counts");
 const R=H.map(S=>G.map((_,j)=>S.includes(j)?1:0));let k=0;
 for(let j=0;j<Q;j++){const f=R.findIndex((row,i)=>i>=k&&row[j]);if(f<0)continue;[R[k],R[f]]=[R[f],R[k]];
   const v=Array.from({length:q},(_,i)=>i).find(i=>i*R[k][j]%q===1);
   for(let i=k+1;i<R.length;i++){const z=R[i][j]*v%q;R[i]=R[i].map((x,t)=>(x-z*R[k][t]+q*q)%q);}k++;
 }
 if(k!==rankWant)throw Error("rank");
 const good=(x,D)=>A.every(([, ,S])=>S.reduce((s,i)=>s+x[i%period],0)>=D);
 for(const [D,x] of vecs)if(!good(x,D)||x.reduce((a,b)=>a+b,0)*d!==D*period)throw Error("tight upper");
 for(const D of (p===37?[2]:[1,2,3])){
  const x=Array(period).fill(0);function rec(i,h){if(i===period-1){x[i]=h;return good(x,D);}for(let z=0;z<=h;z++){x[i]=z;if(rec(i+1,h-z))return true;}return false;}
  if(rec(0,D*period/d))throw Error("small tight case");
 }
 if(p===43)for(const [D,B] of [[1,[17,8,9,5,18,14]],[2,[9,10,11,12,14,16,17,20]],[3,[1,19,8,20,17,13,18,21,16,10,12]]]){
   if(A.some(([a,b])=>B.filter(t=>sep(t,a,b)).length<D)||go(p,D,B.length-1).w)throw Error("small exact");
 }
}
check(37,2,6,3,3,16,[[4,[0,1,1]],[6,[1,1,1]]]);
check(43,3,7,7,2,15,[[4,[0,0,1,1,0,1,1]],[5,[0,1,0,1,1,1,1]],[6,[0,1,1,0,1,2,1]],[7,[0,1,1,1,0,2,2]]]);


{
const d=37, q=18,C=Array(d).fill(-1),G=[1];C[0]=0;
for(let i=1;i<=q;i++)C[i*i%d]=1;
for(let i=1;i<q;i++)G.push(G[i-1]*2%d);
const banks=[
 [1,[9,14,15,16,17,18]], [2,[8,9,10,11,14,15,16,17]],
 [3,[6,8,9,10,11,13,14,15,16,17,18]],
 [5,[1,1,1,1,1,1,1,1,0,1,1,1,1,1,1,1,1,0].flatMap((x,i)=>Array(x).fill(G[i]))],
 [7,[1,1,1,1,1,1,2,2,1,2,2,1,2,1,1,1,1,0].flatMap((x,i)=>Array(x).fill(G[i]))]
];
for(const [D,B] of banks){
 if(B.length!==([0,6,8,11][D]??3*D+1))throw Error("length");
 for(let a=0;a<=q;a++)for(let b=a+1;b<=q;b++) {
  const hits=B.filter(t=>C[(t*t-a*a+d*d)%d]*C[(t*t-b*b+d*d)%d]===-1).length;
  if(hits<D)throw Error("37 upper bank");
 }
 if(D<=3&&go(d,D,B.length-1).w)throw Error("37 small lower");
}
}

```
