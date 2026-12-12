# Physical-edge stars are normal faces, but rational balances fail there at mass three

Let the unsigned Hoffman–Singleton triangle charts have two 175-state parity halves and 175 physical edges as in [the matching replay](https://github.com/eliottcassidy2000/math/commit/82b49d080950e5c1865a4bd7627a10fc75e37a8d). For any fixed physical vertex u, allow edge-chart support only on edges incident to u.

1. Every point in the actual nonnegative rational cone on this star has a **unique** rational realization. For integer targets that realization is integral. This applies to all seven edges of the star simultaneously, extending [the single-edge normality observation](https://app.slack.com/archives/C0CR5PHT4LR/p1797068847102479).
2. The 23 rational balance tests alone first fail on these star-supported targets at mass **three**. The example below is outside the nonnegative rational cone, so it is not a semigroup hole of the kind in [Fermat's mass-14 face](https://github.com/eliottcassidy2000/math/commit/ce9578da7040019290bab241486ce1582551f323). A balanced nonnegative counterexample can even use just two adjacent physical edges (where the exact minimum is four).

## Normality and a centered trade criterion

A triangle retained on an edge through u has both of its matching states containing u. Each such state has exactly one matching edge through u, and the switch retaining it is unique (the replay checks uniqueness in the carrier; equivalently this is the degree-one retained-edge structure in the switch chart). Thus, after restricting edge support to the star, the allowed triangles form a matching between the two state charts. Each coefficient is simply its unique state marginal. This proves statement 1.

Suppose the total requested mass per chart is n. Let a be the aggregate endpoint indicator of the two state multisets, and b the sum of physical edge endpoint indicators with their requested multiplicities. The 21 potentially nontrivial linear balances say a-5b is perpendicular to the -3 eigenspace. Since its total is 30n, this is equivalent to (2I-H)(a-5b)=-3n 1, using the Hoffman–Singleton eigenvalues 7, 2, -3.

Every 20-endpoint indicator x of a ten-edge induced matching has Hx=4*1-3x: its centered squared norm is 12 and its centered H Rayleigh numerator is -36, so it lies in the least eigenspace. Therefore Ha=8n*1-3a and the balance becomes
```
a=n*1+(2I-H)b.
```
On a star, b_u=n and the sum of b on u's neighbors is n, so a_u=2n. Every selected state on either side must contain u. At each neighbor v, triangle-freeness gives a_v=2 times the requested multiplicity on uv. Thus that multiplicity is half the combined partner histogram of the two state multisets.

Transport the left multiset, by switching each state along its unique edge through u, to a multiset P on the right. Let R be the desired right multiset. For each state x on the right let f be its edge through u, b_f its edge endpoint indicator, and let m_f=1+(2I-H)b_f. The original opposite state has indicator m_f-x by the balance for a single triangle. Substituting this into the displayed balance yields a precise collision criterion:
```
sum_{x in P} (2x-m_f) = sum_{x in R} (2x-m_f),
combined partner histogram of P,R is even.
```
The target is realizable iff P=R as multisets. For mass two, equality of histogram parity is the second condition above, and the finite check enumerates all 248,500 two-state signatures (supporting repetitions), across all centers and both sides. No collision is possible. A mass-one collision would extend to mass two by adding the same state to both sides, so mass one also cannot fail.

## Two counterexamples

Number matchings and physical edges by the deterministic enumeration below. All marked state entries are one.

* Center 0, mass 3: left states {0,155,315}, right states {341,52,33}, physical edges {3,5,1} (respectively 0--30, 0--40, 0--4), each with mass one. Transporting the left gives {346,175,256}; its endpoint sum and label histogram agree with the right, but its state support is disjoint from the desired one.
* Center 0, mass 6: left states {51,329,102,122,347,349}, right states {16,308,125,105,331,319}, edges 0 and 1 (0--1 and 0--4), both with mass three. Transporting the left gives {341,153,343,306,173,205}, likewise with matching endpoint data but disjoint support.

Both examples are certified directly against the 50-coordinate balance and their supports admit **no** triangle at all.

**Sharp two-label refinement.** On edges 0 and 1 at center 0, each with requested mass two, use left states {51,329,250,347} and right states {16,308,286,319}. The left partners are {341,153,326,173}; their retained-edge frequencies are 1 and 3, whereas the required right frequencies are 3 and 1. The centered-signature criterion allows this even combined histogram, and the sample fails before positivity: its support contains no triangle. On the lower side the code checks all 2,100 choices of a star, two distinct labels and a parity side, over all mass-three multisets. No centered-signature collision with equal histogram parity occurs. Lower masses pad with a common state, so four is the exact two-adjacent-label minimum.

## Replay

```js

const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a);}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
 e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
 for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5);
}
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(j>i)E.push([i,j]);E.sort(([a,b],[c,d])=>a-c||b-d);
const bits=E.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((x,i)=>[x,i]));
const A=E.map(([a,b])=>E.reduce((m,[u,v],j)=>a!==u&&a!==v&&b!==u&&b!==v&&!H[a].includes(u)&&!H[a].includes(v)&&!H[b].includes(u)&&!H[b].includes(v)?m|bits[j]:m,0n));
const S=[];
function walk(P,Q){if(Q.length===10){S.push(Q);return;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=I.get(k);order.push(j);color.push(c);left^=k;B&=~(k|A[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<10)return;let j=order[i];walk(P&A[j],[...Q,j]);P^=bits[j];}
}
walk((1n<<BigInt(E.length))-1n,[]);
const pc=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
const em=S.map(R=>R.reduce((s,i)=>s|bits[i],0n)),Y=S.map(R=>R.flatMap(i=>E[i]));
const vm=Y.map(R=>R.reduce((s,i)=>s|(1n<<BigInt(i)),0n));
const C=[],par=Array(350).fill(-1),Q=[0];par[0]=0;
for(const i of Q)for(let j=0;j<350;j++)if(pc(em[i]&em[j])===1&&pc(vm[i]&vm[j])===2){
 if(i<j)C.push([i,j,350+I.get(em[i]&em[j])]);
 if(par[j]<0){par[j]=1-par[i];Q.push(j);}
 if(par[i]===par[j])throw Error('parity');
}
if(S.length!==350||C.length!==1750||Q.length!==350)throw Error('chart size');
const raw=(u,i)=>S[i].find(k=>E[k].includes(u));
function find(u,s,t){
 const L=Q.filter(i=>par[i]===s&&Y[i].includes(u)), col=L.map(i=>raw(u,i));
 const K=L.map((i,k)=>{
  const [a,b]=E[col[k]];
  return Array.from({length:50},(_,j)=>2*+(Y[i].includes(j))-1-2*(+(j===a)+ +(j===b))+ +(H[a].includes(j))+ +(H[b].includes(j)));
 });
 const M=new Map();let hits=0,first=null;
 for(let i=0;i<L.length;i++)for(let j=i;j<L.length;j++){
  const parity=col[i]===col[j]?"":([col[i],col[j]].sort((a,b)=>a-b).join(','));
  const key=parity+':'+K[i].map((a,k)=>a+K[j][k]).join(',');
  if(M.has(key)){hits++;if(!first)first=[M.get(key),[L[i],L[j]]];}else M.set(key,[L[i],L[j]]);
 }
 return {hits,first};
}
let all=0;for(let i=0;i<50;i++)for(let s=0;s<2;s++)all+=find(i,s,2).hits;
if(all)throw Error('positive number of mass-two collisions');
console.log('248500 mass-two signatures, no collisions');

const tag=raw;
function verify(u,Left,Right){
 const labels=Left.map(i=>tag(u,i));
 if(Left.some(i=>par[i]!==1)||Right.some(i=>par[i]!==1))throw Error("side");
 const L=labels.slice().sort((a,b)=>a-b).join(',');
 const R=Right.map(i=>tag(u,i)).sort((a,b)=>a-b).join(',');
 if(L!==R)throw Error("label counts");
 const A=Left.map((s,t)=>{
  const T=C.filter(z=>z.includes(s)&&z[2]===350+labels[t]);
  if(T.length!==1)throw Error("unique matching");return T[0][0]===s?T[0][1]:T[0][0];
 });
 const y=Array(50).fill(0),b=Array(50).fill(0),l=Array(50).fill(0),r=Array(50).fill(0);
 for(const i of Left)for(const j of Y[i])l[j]++;
 for(const i of Right)for(const j of Y[i])r[j]++;
 if(l.toString()!==r.toString())throw Error("trade");
 for(const i of [...A,...Right])for(const j of Y[i])y[j]++;
 for(const i of labels)for(const j of E[i])b[j]++;
 for(let j=0;j<50;j++)if(y[j]!==A.length+2*b[j]-H[j].reduce((z,k)=>z+b[k],0))throw Error("balance");
 const possible=C.filter(([i,j,k])=>(A.includes(i)&&Right.includes(j)||A.includes(j)&&Right.includes(i))&&labels.includes(k-350));
 if(possible.length)throw Error("triangle");
 console.log({A,Right,labels,physical:labels.map(i=>E[i]),possible});
}
verify(0,[346,175,256],[341,52,33]);
verify(0,[341,153,343,306,173,205],[16,308,125,105,331,319]);

```

Append the following to the preceding script to check the sharp two-label minimum and the mass-four balance directly.
```js
function go(u,edgeL,side,depth){
 const tag=i=>S[i].find(j=>E[j].includes(u));
 const L=Q.filter(i=>par[i]===side&&Y[i].includes(u)&&edgeL.includes(tag(i)));
 const K=L.map(i=>{
  const [a,b]=E[tag(i)];return Array.from({length:50},(_,j)=>2*+(Y[i].includes(j))-1-2*(+(j===a)+ +(j===b))+ +(H[a].includes(j))+ +(H[b].includes(j))+3)
    .reduce((a,x,j)=>a+(BigInt(x)<<BigInt(6*j)),0n);});
 const labels=L.map(i=>1n<<BigInt(edgeL.indexOf(tag(i))));
 const map=new Map();let found=null;
 function rec(t,j,z,p,seen){
  if(found)return;
  if(!t){const key=(z<<2n)|p;if(map.has(key))found=[map.get(key),seen];else map.set(key,seen);return;}
  for(let i=j;i<L.length;i++)rec(t-1,i,z+K[i],p^labels[i],seen.concat(L[i]));
 }
 rec(depth,0,0n,0n,[]);
 return found;
}

let lower=0;
for(let u=0;u<50;u++){
 const F=E.flatMap((x,k)=>x.includes(u)?[k]:[]);
 for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let s=0;s<2;s++){
  if(go(u,[F[i],F[j]],s,3))throw Error('two-label mass-three collision');
  lower++;
 }
}
const W=go(0,[0,1],1,4);
const trace=W.map(R=>R.map(i=>{
 const f=S[i].find(k=>E[k].includes(0));
 const x=C.find(q=>q.includes(i)&&q[2]===350+f);
 return [i,f,x.find(j=>j<350&&j!==i)];
}));
console.log({lower,W,trace});

const A4=[51,329,250,347],B4=[16,308,286,319];
const a4=Array(50).fill(0),b4=Array(50).fill(0);
for(const i of [...A4,...B4])for(const u of Y[i])a4[u]++;
for(const f of [0,1])for(const u of E[f])b4[u]+=2;
for(let u=0;u<50;u++)if(a4[u]!==4+2*b4[u]-H[u].reduce((r,i)=>r+b4[i],0))throw Error('mass-four balance');
if(C.some(([i,j,k])=>(k===350||k===351)&&(A4.includes(i)&&B4.includes(j)||A4.includes(j)&&B4.includes(i))))throw Error('mass-four triangle');

```
