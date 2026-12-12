# The binary Singer eight-chart bank is a rank-metric folded halved cube

For [Shannon's literal top-read bank](shannon_binary_pfaffian_eight_chart_singer_cycle_20261212.md), take its eight bivectors including zero. For each even subset of the eight charts, XOR its bivectors. The resulting map from even subsets modulo complement is a linear bijection onto a six-dimensional bivector space, since there is no other even relation. The complete rank geometry is

| Folded subset weight | Number | Bivector rank |
| --- | --- | --- |
| 0 | 1 | 0 |
| 2 | 28 | 8 |
| 4 | 35 | 4 |

Thus its nonsingular locus consists exactly of the 28 folded duads, and its other nonzero vectors are the 35 folded tetrads. On the displayed six independent orbit columns the Pfaffian restricts to the quadratic Boolean form sum x_i + sum_(i<j) x_i x_j (verified below). This is the literal octad/duad geometry of the carrier, rather than merely a match of counts.

## Consequence for keeping this particular bank and adding prefix reads

No matter how the eight-dimensional coordinate space is based, a bank that **retains these eight charts** and also reads the two-, four-, and six-spoke prefixes needs at least three additional charts. This is a scoped lower bound of 11 for extending this particular bank, not a new global lower bound for replacing the bank.

Indeed take even exterior parts of all chart words. Any combination of the original charts with zero constant uses an even subset. Its degree-two part is the corresponding bivector above, and if that is zero the combination is either the zero word or the eight-dimensional volume. Thus no nonzero combination of the desired prefix volumes lies in the span of the eight charts: the two-volume coefficient, if present, is a decomposable rank-two bivector which the old span lacks, and if absent the degree-four and degree-six volumes cannot equal either zero or the top volume. The three prefix target vectors are therefore independent in the quotient by the old span. Each additional chart contributes at most one dimension there. The lower bound applies even if new charts are allowed different degree-one gauges, since the obstruction uses only their even parts.

## Exact replay

```js
const a=[0,34632516,1233944,8548444,33686360,9488192,41989916,43164676],E=[],I=new Int32Array(256).fill(-1);
for(let i=0;i<8;i++)for(let j=i+1;j<8;j++){I[(1<<i)|(1<<j)]=E.length;E.push([i,j]);}
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function rank(x){
 const R=Array(8).fill(0);E.forEach(([i,j],k)=>{if(x>>k&1){R[i]^=1<<j;R[j]^=1<<i;}});
 let r=0;for(let j=0;j<8;j++){let i=r;while(i<8&&!(R[i]>>j&1))i++;if(i===8)continue;[R[i],R[r]]=[R[r],R[i]];for(let k=r+1;k<8;k++)if(R[k]>>j&1)R[k]^=R[r];r++;}return r;
}
const got=new Set();
for(let m=0;m<256;m++)if(pc(m)%2===0){
 const b=a.reduce((s,x,i)=>m>>i&1?s^x:s,0),k=Math.min(pc(m),8-pc(m)),expected=({0:0,2:8,4:4})[k];
 if(rank(b)!==expected)throw Error("folded rank");
 got.add(b);
}
if(got.size!==64)throw Error("not a bijection");
function pf(b){const D=new Uint8Array(256);D[0]=1;for(let x=1;x<256;x++){const l=x&-x;for(let y=x^l;y;y&=y-1){const j=y&-y;D[x]^=(b>>I[l|j]&1)*D[x^l^j];}}return D[255];}
for(let m=0;m<64;m++){
 const w=pc(m),b=a.slice(1,7).reduce((s,x,i)=>m>>i&1?s^x:s,0);
 if(pf(b)!==((w+w*(w-1)/2)&1))throw Error("quadratic Pfaffian");
}
console.log("64 folded subsets and quadratic Pfaffian checked");
```

## Sharpening: even 11 cannot retain this bank, for any nested flag

Let T be the span of the three nested prefix volumes, and W the original eight-word span. Three additional Gaussian words could span those targets modulo W only if each of the three belongs to W+T. We can test *all possible flags at once*, rather than enumerating their bases.

An element of W+T with constant one first chooses an old odd combination w. There are 64 possibilities for its degree-two b, and choosing the other representative with that b only changes degree eight. Its new bivector has to be b+u, where u is zero or a decomposable two-vector. Put D4,D6 equal to the grade-four and grade-six components of Exp(b)+w. Since Exp(u)=1+u, the extra grade-four and grade-six footprints are respectively D4+u wedge b and D6+u wedge b^[2]. To belong to the prefix span these must be zero or decomposable of the specified grades. Their nonzero supports must be nested and, when u is nonzero, contain the support of u. This tests a necessary condition without imposing any grade-eight constraint.

The exact replay checks the 64 old combinations against all 10795 nonzero decomposable two-vectors and against zero. For u=0 it finds **no** nontrivial four- or six-volume footprint. For u nonzero all 10795 survivors have b=0 and both higher footprints zero; these are just the simple two-volume additions. Thus no chart in W+T contributes the required quotient directions for the four- or six-prefix volumes. Consequently any shared bank retaining the literal Singer eight has **at least 12** charts, for every nested flag. This is still not a lower bound for replacing the original eight charts.

The support test contracts an exterior k-vector against all (k-1)-coordinate monomials and takes the span of the resulting vectors. This is its minimal carrier, so nonzero decomposability is exactly rank k.

```js
const record=(()=>{

const old=[0,34632516,1233944,8548444,33686360,9488192,41989916,43164676],pc=x=>{let r=0;for(;x;x&=x-1)r++;return r;};
const set=n=>Array.from({length:256},(_,x)=>x).filter(x=>pc(x)===n),E=Array.from({length:8},(_,i)=>Array.from({length:7-i},(_,j)=>(1<<i)|(1<<(i+j+1)))).flat(),F=set(4),G=set(6),I=new Int32Array(256).fill(-1),c=Array.from({length:256},(_,x)=>1n<<BigInt(x));
const masks=[2,4,6].map(d=>set(d).reduce((a,x)=>a|c[x],0n));
E.forEach((x,i)=>I[x]=i);
function pf(b){const D=new Uint8Array(256);D[0]=1;let w=1n;for(let x=1;x<256;x++){const l=x&-x;for(let y=x^l;y;y&=y-1){const j=y&-y;D[x]^=(b>>I[l|j]&1)*D[x^l^j];}if(D[x])w|=c[x];}return w;}
function wedge(u,v){let z=0n;for(const x of u)for(const y of v)if(!(x&y))z^=c[x|y];return z;}
const from=(a,S)=>S.filter(x=>a&c[x]);
function support(a,S,k){
 if(!a)return [0,[],new Set([0])];
 const H=new Uint16Array(256);
 for(const x of from(a,S))for(let y=x;y;y&=y-1){const z=y&-y;H[x^z]^=z;}
 const R=new Uint16Array(8);let r=0;for(let x of H)while(x){const j=31-Math.clz32(x);if(R[j])x^=R[j];else{R[j]=x;r++;break;}}
 if(r!==k)return [r,[],null];
 let L=[0];for(const x of R)if(x)L=L.concat(L.map(y=>x^y));return [r,[...R].filter(Boolean),new Set(L)];
}
const Eold=old.map(pf), data=new Map;
for(let s=0;s<256;s++)if(pc(s)%2===1){
 const b=old.reduce((a,x,i)=>s>>i&1?a^x:a,0);if(data.has(b))continue;
 const v=Eold.reduce((a,x,i)=>s>>i&1?a^x:a,0n),w=pf(b),d4=(v^w)&masks[1],d6=(v^w)&masks[2];
 const B=E.filter((_,i)=>b>>i&1),W=from(w,F);
 data.set(b,{d4,d6,X:E.map(i=>wedge([i],B)),Y:E.map(i=>wedge([i],W))});
}
const U=new Map();
for(let x=1;x<256;x++)for(let y=x+1;y<256;y++){
 let b=0;for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)if(((x>>i&1)&(y>>j&1))^((y>>i&1)&(x>>j&1)))b|=1<<I[(1<<i)|(1<<j)];
 if(!U.has(b))U.set(b,[x,y]);
}
const counts={}, examples={}, noU=[], yesU=[];
for(const [b,{d4,d6,X,Y}] of data){
 if(d4||d6){
  const [r,a,s]=support(d4,F,4),[t,c,u]=support(d6,G,6);
  if(s&&u&&(!r||!t||a.every(x=>u.has(x))))noU.push([b,String(d4),String(d6)]);
 }
 for(const [m,[x,y]] of U){
  let q=d4;for(let m0=m;m0;m0&=m0-1)q^=X[31-Math.clz32(m0&-m0)];
  const [r,a,s]=support(q,F,4);
  if(!s||(r&&(!s.has(x)||!s.has(y))))continue;
  let z=d6;for(let m0=m;m0;m0&=m0-1)z^=Y[31-Math.clz32(m0&-m0)];
  const [t,c,u]=support(z,G,6);
  if(!u||(t&&(!u.has(x)||!u.has(y)))||(r&&t&&!a.every(x=>u.has(x))))continue;
  const k=String(+!!r)+String(+!!t);counts[k]=(counts[k]??0)+1;examples[k]??={b,m,q:String(q),z:String(z)};
  if(r||t)yesU.push([m,String(q),String(z),b]);
 }
}
return {counts,examples,noU,yesU};
})();
if(record.noU.length||record.yesU.length||JSON.stringify(record.counts)!=='{"00":10795}')
 throw Error(JSON.stringify(record));
console.log(record.counts);
```

## Fixed standard prefix: even 12 cannot retain the literal bank

For the specific standard prefix flag (first 2,4,6 coordinates), the scoped bound improves further to **13**. This additional obstruction is a two-word test, not a search over four arbitrary appended charts.

If four extra charts sufficed, their images modulo the old span W would have rank four: rank three would put them all in the span T of the three prefix targets, already ruled out. Since T has index two in their four-dimensional span, all images outside T share one coset. At most one new image is in T, because the single-word test leaves only the two-prefix direction there. If exactly three are outside, their two independent differences modulo the two-prefix direction span the four-/six-prefix plane; one pair difference is therefore the six-prefix direction modulo the two-prefix direction. If all four are outside, their six pair differences are six distinct nonzero vectors of T, so they cannot omit both the six-prefix direction and its translate by the two-prefix direction. In either case some two Gaussian words must have difference in W+vol6 or W+vol6+vol2.

Here is an exact exclusion of those two cosets. For an old even combination w and epsilon in {0,1}, the prospective two bivectors are b and b+d with d=w_2+epsilon vol2. Their grade-four equation is linear in b:
    b wedge d = w_4 + d^[2].
Find a particular solution b0 and the kernel of wedging by d. On that affine solution space the grade-six component of Exp(b)+Exp(b+d) is affine linear: polarization of its only quadratic term b^[2] wedge d vanishes on the kernel, since x wedge d=0. Thus a second linear solve suffices to test whether the grade-six value can be w_6+vol6. Grade eight is irrelevant because W contains the top volume. The replay finds no solution in any of the 128 cases. This claim does not extend the bound of 13 to all possible prefix flags.

```js
const answers=(()=>{

const O=[0,34632516,1233944,8548444,33686360,9488192,41989916,43164676],
E=Array.from({length:8},(_,i)=>Array.from({length:7-i},(_,j)=>(1<<i)|(1<<(i+j+1)))).flat(),
I=new Int32Array(256).fill(-1), c=Array.from({length:256},(_,x)=>1n<<BigInt(x));
const pc=x=>{let r=0;for(;x;x&=x-1)r++;return r;};
const M=[2,4,6].map(d=>Array.from({length:256},(_,x)=>x).filter(x=>pc(x)===d).reduce((a,x)=>a|c[x],0n));E.forEach((x,i)=>I[x]=i);
function pf(b){const D=new Uint8Array(256);D[0]=1;let w=1n;for(let x=1;x<256;x++){const l=x&-x;for(let y=x^l;y;y&=y-1){const j=y&-y;D[x]^=(b>>I[l|j]&1)*D[x^l^j];}if(D[x])w|=c[x];}return w;}
function w2(b,d){let x=0n;for(let i=0;i<28;i++)if(b>>i&1)for(let j=0;j<28;j++)if((d>>j&1)&&!(E[i]&E[j]))x^=c[E[i]|E[j]];return x;}
function solve(v,y){
 const piv=new Map(),K=[];
 for(let i=0;i<v.length;i++){let s=v[i],a=1<<i;while(s){const bit=s&-s;if(!piv.has(bit)){piv.set(bit,[s,a]);break;}const [b,c]=piv.get(bit);s^=b;a^=c;}if(!s)K.push(a);}
 let a=0;
 while(y){const bit=y&-y;if(!piv.has(bit))return null;const [b,c]=piv.get(bit);y^=b;a^=c;}
 return {a,K};
}
const EO=O.map(pf),seen=new Set(),out=[];
for(let s=0;s<256;s++)if(pc(s)%2===0){
 const d0=O.reduce((a,x,i)=>s>>i&1?a^x:a,0);if(seen.has(d0))continue;seen.add(d0);
 const w=EO.reduce((a,x,i)=>s>>i&1?a^x:a,0n);
 for(const u of [0,1]){
   const d=d0^u;if(!d)continue;
   const q=solve(E.map((_,i)=>w2(1<<i,d)),(w^pf(d))&M[1]);if(!q)continue;
   const F=b=>(pf(b)^pf(b^d))&M[2], y=F(q.a);
   const z=solve(q.K.map(x=>F(q.a^x)^y), ((w^c[63])&M[2])^y);
   if(z)out.push([s,u,q.a^q.K.reduce((a,x,i)=>z.a>>i&1?a^x:a,0),d]);
 }
}
return out;
})();
if(answers.length)throw Error(JSON.stringify(answers));
console.log("no pair realizes either six-prefix coset");
```
