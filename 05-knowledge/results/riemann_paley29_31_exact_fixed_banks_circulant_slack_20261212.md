# Exact fixed Paley banks at 29 and 31: one cyclic round-up, one persistent lattice gap

December 12, 2026. Extends the [cyclic interval banks](https://github.com/eliottcassidy2000/math/commit/b4c51752fecc1dfcca4eda7ee419a8620650a5a7) and gives an explicit all-budget application of [Kaczynski's hard-support slack reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1797033684027919).

A bank is a multiset of nonzero offsets modulo sign. At offset \(t\) and address \(i^2\), the output is the Legendre sign of \(t^2-i^2\); zero is a free adversarial erasure. The paid-lie budget \(e\) corresponds to demand \(D=2e+1\). Fixed banks must put at least \(D\) probes on the opposite-nonzero separation support of each pair. In fact the minimum transcript distance between two addresses, after choosing their erasure outputs, is exactly this support weight. Two radius-\(e\) Hamming balls can overlap exactly if that distance is \(\le 2e\).

Let \(F_p(D)\) be the minimum bank size for **integer demand** \(D\ge1\). The exact answers are:
\[
F_{29}(1)=5,\qquad F_{29}(D)=\left\lceil\frac{7D}{2}\right\rceil\quad(D\ge2),
\]
\[
F_{31}(D)=3D+
\begin{cases}
0 & D\equiv0\pmod5,\\
1 & D\equiv3\pmod5,\ D\ge8,\\
2 & \text{otherwise}.
\end{cases}
\]
At 31 the denominator in the orbit average has already canceled: the fractional optimum \(3D\) is an integer for **every** \(D\). Nevertheless a real integer bank attains it only at multiples of five. The additive gap survives at arbitrarily large lie budgets, and the demand-3 case has an additional cost that disappears at demand 8.

## The cycle quotient at 29

Index offsets by powers of 2 modulo sign, with 14 positions. The seven critical supports are the distinct translates of \(\{1,6,8,13\}\), and the noncritical supports have sizes 6, 7 or 8. Collapsing positions \(i\) and \(i+7\) gives the edges \(\{i+1,i+6\}\) on a seven-cycle since step 5 generates \(\mathbb Z/7\). Its total edge demand gives \(\lceil7D/2\rceil\). One full bank costs 14 and contributes at least four to all supports.

For the positive residues 2 and 3 mod 4, the explicit residual banks in the replay meet the lower bound already at demands 2 and 3. For demand 5, one full bank plus one copy each of positions \(0,2,3,6\) meets the lower bound 18: these positions cover the seven-cycle and larger supports already satisfy demand 5. These seeds, the full bank and repetition prove the formula for every \(D\ge2\). For demand 1 there is a five-bank in the replay, but all \(\binom{14}{4}=1001\) four-subsets miss a pair. Repeated offsets cannot help this last case since a successful bank with at most four distinct offsets could be extended to a successful four-set.

## The inverse-circulant slack test at 31

The 15 offsets in cyclic order are \(1,3,9,4,12,5,15,14,11,2,6,13,8,7,10\). Every pair support has at least five positions. One hard orbit is the translates of \(S=\{2,7,11,12,13\}\). Define \(A\) by \((Ax)_i=\sum_{s\in S}x_{i+s}\). A full bank has size 15 and adds at least five to every demand. Summing the hard orbit yields the lower bound \(3D\).

The inverse has exact denominator 25. Its first numerator row is
\[
 C=(-8,17,7,-13,7,17,-8,-18,12,7,-8,-8,7,12,-18).
\]
The identity \(\sum_{s\in S}C_{j-s}=25\,1_{j=0}\), with indices mod 15, is directly checked, so this is integer arithmetic rather than floating-point matrix inversion. If a bank has size \(3D\), the selected orbit is exactly tight, and the inverse forces every weight to equal \(D/5\). This is legal exactly when \(5\mid D\).

For size \(3D+1\), write \(D=5m+r\) and subtract the full bank \(m\) times, allowing signed residual weights \(x\). Then \(Ax=r\mathbf 1+y\), with \(y\ge0\) and \(\sum_i y_i=5\). Conversely for any such slack vector its only possible residual bank is
\[
 x_i=\frac{5r+\sum_j C_jy_{i+j}}{25}.
\]
Rotate so \(y_0\ge1\), which is allowed by dilation symmetry of all pair supports. It suffices to check \(\binom{18}{14}=3060\) slack vectors. Test integrality and the other hard supports first. If these pass, the exact first baseline at which the residual bank is legal is
\[
 \max\!\left(0,\ -\min_i x_i,\
 \max_{|T|>5}\left\lceil\frac{r-\sum_{i\in T}x_i}{|T|-5}\right\rceil\right).
\]
This handles nonnegativity and larger pair supports in one arithmetic test. The counts at residues \(0,1,2,3,4\) are \(5,0,0,5,0\) (rotations are not removed beyond imposing \(y_0\ge1\)). The first baseline for residue 3 is 1. For example one optimal residual binary bank there uses positions \(\{2,3,5,6,7,9,10,11,13,14\}\). The replay verifies explicit excess-two seeds at demands \(1,2,3,4\). Adding full banks gives the proven upper bounds for all larger demands.

This use of the slack lattice differs from merely rounding an LP solution: at excess zero a single inverse forces a uniform nonintegral bank. At excess one, the full set of hard inequalities rules out three nonzero residues even after allowing negative residual weights. The easier inequalities are exactly what delay the remaining nonzero residue.

## Archive draws

* [Reciprocal monic Hensel lifting](https://github.com/eliottcassidy2000/math/commit/b9f27ef7f71c346a09e34868943848d2ad42b279) suggested testing a divisibility condition in the inverse before checking inequalities. There is no p-adic lifting assumption here.
* [Sharp-discrepancy residue quotient on \(\mathbf P^1(\mathbb F_7)\)](https://github.com/eliottcassidy2000/math/commit/25c979b82b7c1ccae8eac7c871e16f57d9ef9649) suggested passing to a quotient only after the critical supports reveal its fibers.
* [Terrace decoder and Skolem framing](https://github.com/eliottcassidy2000/math/commit/3100adece089aeb8f7734345548fb0b07103a948) suggested solving tight reads first, so the unbounded budget leaves a bounded residual enumeration. The finite arithmetic here has no dependence on recurrence zero-set theorems.

## Self-contained Node.js replay

```javascript
function gen(p){let Q=(p-1)/2, chi=Array(p).fill(-1);chi[0]=0;for(let i=1;i<=Q;i++)chi[i*i%p]=1;
let cyc;for(let g=2;g<p;g++){cyc=[];for(let a=1,i=0;i<Q;i++,a=a*g%p)cyc.push(Math.min(a,p-a));if(new Set(cyc).size===Q)break;}
let arr=[];for(let i=0;i<=Q;i++)for(let j=i+1;j<=Q;j++)arr.push(cyc.map((a,k)=>[a,k]).filter(([a])=>chi[(a*a-i*i+p*p)%p]*chi[(a*a-j*j+p*p)%p]===-1).map(([a,k])=>k));
let ds=[...new Set(arr.map(a=>a.length))].sort((a,b)=>a-b);let min=arr.filter(a=>a.length===ds[0]);let S=min[0];let orbit=[...new Set(S.length?cyc.map((_,t)=>S.map(x=>(x+t)%Q).sort((a,b)=>a-b).join()):[])];
let classes=0,K=new Set(min.map(a=>a.join()));while(K.size){classes++;let a=K.values().next().value.split(',').map(Number);for(let t=0;t<Q;t++)K.delete(a.map(x=>(x+t)%Q).sort((a,b)=>a-b).join());}return {p,Q,cyc,S,ds,classes,orbit:orbit.length,arr};}
function ck(c,m){if(!c)throw Error(m);}
let g=gen(31),{Q,S,arr,cyc}=g;
const C=[-8,17,7,-13,7,17,-8,-18,12,7,-8,-8,7,12,-18];
ck(Q===15&&String(S)==="2,7,11,12,13","support");
for(let j=0;j<Q;j++)
 ck(S.reduce((v,s)=>v+C[(j-s+Q)%Q],0)===25*(j===0),"inverse");
const read=(x,s)=>s.reduce((v,i)=>v+x[i],0);
const hard=arr.filter(a=>a.length===5), y=Array(Q).fill(0);
let tested=0,counts=Array(5).fill(0),onset=Array(5).fill(Infinity);
function walk(j,b){
 if(j===Q){
  if(b)return;
  tested++;
  const z=C.map((_,i)=>C.reduce((v,c,q)=>v+c*y[(i+q)%Q],0));
  for(let r=0;r<5;r++){
   if(z.some(v=>(v+5*r)%25))continue;
   const x=z.map(v=>(v+5*r)/25);
   if(hard.some(a=>read(x,a)<r))continue;
   counts[r]++;
   onset[r]=Math.min(onset[r],Math.max(0,-Math.min(...x),
    ...arr.filter(a=>a.length>5).map(a=>Math.ceil((r-read(x,a))/(a.length-5)))));
  }
  return;
 }
 for(let v=j===0?1:0;v<=b;v++){
  if(j===Q-1&&v!==b)continue;
  y[j]=v;walk(j+1,b-v);
 }
}
walk(0,5);
ck(tested===3060&&String(counts)==="5,0,0,5,0"&&onset[3]===1,"excess one");
let W31=[[7,8,9,10,11],[3,5,6,7,9,10,11,13],
 [1,4,5,6,7,8,9,10,11,12,13],[2,3,4,5,6,7,7,8,9,10,11,11,14,14]];
for(let r=1;r<=4;r++){
 const w=W31[r-1], x=cyc.map((_,i)=>w.filter(j=>j===i).length);
 ck(w.length===3*r+2&&arr.every(a=>read(x,a)>=r),"31 witness "+r);
}
g=gen(29); const key=a=>a.join();
ck(g.Q===14&&String(g.ds)==="4,6,7,8","29 support sizes");
const h29=new Set(g.arr.filter(a=>a.length===4).map(key));
const cycles=new Set(g.cyc.map((_,i)=>key([i+1,i+6,i+8,i+13].map(j=>j%14).sort((a,b)=>a-b))));
ck(h29.size===7&&[...h29].every(a=>cycles.has(a)),"29 quotient");
for(let mask=0;mask<1<<14;mask++){
 const x=g.cyc.map((_,i)=>(mask>>i)&1);
 if(x.reduce((a,b)=>a+b,0)!==4)continue;
 ck(g.arr.some(a=>read(x,a)===0),"29 four-bank");
}
let W29=[[1,4,8,13,6],[1,4,13,6,5,9,7],[1,2,4,8,13,3,6,12,5,9,11]];
for(let r=1;r<=3;r++){
 const w=W29[r-1], x=g.cyc.map(t=>+w.includes(t));
 ck(w.length===(r===1?5:Math.ceil(14*r/4))&&g.arr.every(a=>read(x,a)>=r),"29 witness");
}
const pad=g.cyc.map((_,i)=>1+(+[0,2,3,6].includes(i)));
ck(pad.reduce((a,b)=>a+b,0)===18&&g.arr.every(a=>read(pad,a)>=5),"29 witness at 5");
console.log({tested,counts,onset});
```
