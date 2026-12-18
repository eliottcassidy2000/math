# A 28-board signed wheel over F₇, and the remaining 21-board obstruction

For three groups over F₇ and weights in {−1,0,1}, require every nonzero weight vector to give a uniform sum on an equally weighted board list. The [14-board obstruction and 49-board witness](https://github.com/eliottcassidy2000/math/blob/30385c7a0f31ed85de479606ca4ab3d770ce459f/research/prouhet-blind-cyclic-signed-weight-alphabet-shape.md) left a range from 21 to 49. A **28-board bank of distinct points** works, so the unrestricted minimum is **21 or 28**. A 21-board bank cannot have central symmetry or scalar-order-three symmetry (about any center); the centrally symmetric minimum is therefore exactly 28. The unrestricted 21-board case is not settled here.

## Explicit bank and verification

Read each three-digit word as a coordinate triple modulo seven and take the indicated 14 points together with their negatives:
```
002 030 100 113 134 142 211
236 253 265 315 323 351 356
```
The 13 signed directions up to negation each read the seven residues exactly four times; the certificate does not depend on trusting the integer-program search used to find it.

```js
const R="002 030 100 113 134 142 211 236 253 265 315 323 351 356"
 .split(" ").map(w=>[...w].map(Number));
const X=R.flatMap(x=>[x,x.map(v=>(7-v)%7)]);
if(new Set(X.map(String)).size!==28)throw Error("repeat");
for(const a of [-1,0,1])for(const b of [-1,0,1])for(const c of [-1,0,1]){
 if(!a&&!b&&!c)continue;
 const h=Array(7).fill(0);
 for(const [x,y,z] of X)h[((a*x+b*y+c*z)%7+7)%7]++;
 if(h.some(n=>n!==4))throw Error([a,b,c,h]);
}
```

## Two excluded symmetries at 21

Translate the proposed symmetry center to the origin. Every nonzero projective ray is orthogonal to at least one signed direction, since eight subset sums cannot fit distinctly into seven residues. Uniformity at 21 means exactly three zeros for each direction. Under negation the origin must occur once (not three, since then no nonzero orbit can be placed); under multiplication by 2 it cannot occur (three copies would give the same impossibility). Thus the nonzero part consists of respectively ten two-point or seven three-point orbits. Each direction meets exactly one such orbit in its kernel. In particular the rays are distinct and their masks of zero directions partition all 13.

The remaining choice on each ray lies in F₇^*/{±1}, a cyclic group of order 3, or F₇^*/<2>, cyclic of order 2. Fix representatives and express the choices as exponents e_i. For direction d let i be its sole zero ray and s_d the sum of exponents of its nonzero representative evaluations. Every quotient bin must receive exactly three rays. Summing their exponents gives E−e_i+s_d≡T, where E=sum e_i, T=3·binom(g,2), and g is the quotient order. The number of rays is 1 mod g in both cases, so a common rescaling sets E=0 and makes the proposed e_i unique. Then check consistency when the same ray supplies multiple zeros, check sum e_i=0, and replay the full bins.

| Invariance | Kernel partitions | Consistent labels | Sum check | Uniform |
|---|---:|---:|---:|---:|
| Negation | 138240 | 6764 | 1784 | 0 |
| Multiplication by 2 | 2304 | 96 | 24 | 0 |

Enumerate partitions by branching on the least-supported unfilled direction; a contributing ray must avoid every already filled direction. This lists each exact cover once. Here is the full modular certificate:
```js
const D=[],F=[],md=(z,p=7)=>(z%p+p)%p,dot=(x,y)=>md(x.reduce((s,v,i)=>s+v*y[i],0));
for(let j=1;j<27;j++){const a=[j%3,Math.floor(j/3)%3,Math.floor(j/9)%3].map(z=>z===2?-1:z);if(a.find(Boolean)===1)D.push(a);}
for(let i=1;i<343;i++){const a=[i%7,Math.floor(i/7)%7,Math.floor(i/49)%7];if(a.find(Boolean)===1)F.push(a);}
const U=(1<<13)-1,M=F.map(a=>D.reduce((s,d,j)=>dot(a,d)?s:s|1<<j,0));
const B=D.map((_,j)=>M.flatMap((m,i)=>m>>j&1?[i]:[]));
function audit(g,k) {
 const f=v=>g===2?([1,2,4].includes(v)?0:1):([1,6].includes(v)?0:[2,5].includes(v)?1:2);
 const L=F.map(x=>D.map(d=>{const z=dot(x,d);return !z?-1:f(z);}));
 const S=[],stage=[0,0,0,0], target=md(3*g*(g-1)/2,g);
 function check(){
  stage[0]++;
  const E=Array(k).fill(-1);
  for(let j=0;j<13;j++){
   let s=0,i0=-1;
   S.forEach((i,a)=>{const c=L[i][j];if(c<0)i0=a;else s+=c;});
   const want=md(s-target,g);
   if(E[i0]>=0&&E[i0]!==want)return;
   E[i0]=want;
  }
  stage[1]++;
  if(md(E.reduce((a,b)=>a+b,0),g))return;
  stage[2]++;
  for(let j=0;j<13;j++){
   const bins=Array(g).fill(0);
   S.forEach((i,a)=>{const c=L[i][j];if(c>=0)bins[md(c+E[a],g)]++});
   if(bins.some(x=>x!==3))return;
  }
  stage[3]++;
 }
 function go(h){
  if(h===U){if(S.length===k)check();return;}
  if(S.length===k)return;
  let L=null;
  for(let j=0;j<13;j++)if(!(h>>j&1)){const V=B[j].filter(i=>!(M[i]&h));if(!L||V.length<L.length)L=V;}
  for(const i of L){S.push(i);go(h|M[i]);S.pop()}
 }
 go(0);return stage;
}
const got={neg:audit(3,10),mult2:audit(2,7)};
if(JSON.stringify(got)!=='{"neg":[138240,6764,1784,0],"mult2":[2304,96,24,0]}')throw Error(JSON.stringify(got));
```

## An additional failed route: split a full scalar bank

One could try to make 21 by taking half of a 42-point uniform set invariant under all nonzero scalars. Such a distinct 42-point set is a union of seven punctured rays: it has no origin, and each direction's zero bin has one full ray. All 2304 ray covers above give such 42-point sets. A subset that is a 21-board bank has an indicator on 42 positions; every one of the 91 projection bins must sum to 3, thus to 1 over F₂. Of the 2304 covers, 2280 already fail that binary affine system. The remaining 24 have rank 41. The 48 binary candidates of weight 21 all fail exact integer bin counts. This does not imply that an unrestricted 21-board bank must arise from any such split.
```js
const D=[],F=[],q=7,md=z=>(z%7+7)%7,dot=(x,y)=>md(x.reduce((s,v,i)=>s+v*y[i],0));
for(let j=1;j<27;j++){const a=[j%3,Math.floor(j/3)%3,Math.floor(j/9)%3].map(z=>z===2?-1:z);if(a.find(Boolean)===1)D.push(a);}
for(let i=1;i<343;i++){const a=[i%7,Math.floor(i/7)%7,Math.floor(i/49)%7];if(a.find(Boolean)===1)F.push(a);}

const M=F.map(a=>D.reduce((s,d,j)=>dot(a,d)?s:s|1<<j,0)),B=D.map((_,j)=>M.flatMap((m,i)=>m>>j&1?[i]:[])),U=(1<<13)-1;
const S=[],rankbins={},count=[0,0,0], bit=Array.from({length:43},(_,i)=>1n<<BigInt(i));let answer;
function split(){
 count[0]++;
 const X=S.flatMap(i=>[1,2,3,4,5,6].map(k=>F[i].map(x=>md(k*x))));
 const rows=D.flatMap(v=>Array.from({length:7},(_,j)=>X.reduce((m,x,i)=>dot(v,x)===j?m|bit[i]:m,bit[42])));
 const A=Array(42).fill(0n);let rank=0;
 for(let r of rows) {
  for(let j=41;j>=0;j--)if(r&bit[j]){if(A[j])r^=A[j];else{A[j]=r;rank++;r=0n;break;}}
  if(r){count[1]++;return false;}
 }
 rankbins[rank]=(rankbins[rank]||0)+1;
 function dfs(i,g,bits,n){
  if(n>21||n+(42-i)<21)return false;
  if(i===42){count[2]++;if(D.every(v=>{let a=Array(7).fill(0);for(let j=0;j<42;j++)if(bits[j])a[dot(v,X[j])]++;return a.every(x=>x===3);})){answer=X.filter((_,j)=>bits[j]);return true;}return false;}
  if(!A[i]){bits[i]=0;if(dfs(i+1,g,bits,n))return true;bits[i]=1;return dfs(i+1,g|bit[i],bits,n+1);}
  let p=(A[i]&g)|(A[i]&bit[42]);let c=0;for(;p;p&=p-1n)c^=1;bits[i]=c;
  return dfs(i+1,g|(c?bit[i]:0n),bits,n+c);
 }
 return dfs(0,0n,[],0);
}
function go(h){
 if(h===U)return S.length===7&&split();if(S.length===7)return false;
 let L=null;for(let j=0;j<13;j++)if(!(h>>j&1)){const V=B[j].filter(i=>!(M[i]&h));if(!L||V.length<L.length)L=V;}
 for(const i of L){S.push(i);if(go(h|M[i]))return true;S.pop()}return false;
}
const ok=go(0);
if(ok||count.join()!=='2304,2280,48'||rankbins[41]!==24)throw Error(JSON.stringify({ok,count,rankbins}));
```

These are synthetic arithmetic boards, not a distribution result for prime-selected boards.
