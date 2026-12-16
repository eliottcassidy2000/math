# The unit-difference wheel first loses a new word at 13, at length 35

Extend the [wheel-105 exact cutoff](https://github.com/eliottcassidy2000/abstract-structures/blob/46d3c6e627d0872f3715f8b099adef941d44b54b/concepts/guarded-computation/gilbreath-dyadic-lift-all-widths-and-wheel105-first-exclusion.md) and the [next wheel at 11](https://github.com/eliottcassidy2000/math/blob/e40e48b6b9fdbb585ee9f7aacf6d4462ee4020fb/research/gilbreath-unit-half-gap-wheel-7-11-new-exclusions.md). Work with increasing odd prime-candidate vertices, all above the tested primes, and exact unit differences of successive half-gaps. This is a wheel statement, **not** an assertion that any displayed word occurs in consecutive primes.

The first failures among words passing primes 3,5,7,11 have **35 vertices**. Exactly four fail, the reversal and letter-swap orbit of
```
w = 11221212121212212212112211212121121
r = 12112121211221121221221212121212211   (the reverse)
```
All four pass the lower wheels and fail p=13. At length at most 35 no prime larger than 13 kills a word passing 3,5,7,11: for 17 this is checked at lengths 33–35, and for p≥19 the elementary blocking bound below already rules out such failures. (An arbitrary extension of a killed word also fails, but the result above is about the *first* failure.)

## Finite search and why the prefix bound is exhaustive

For w_i∈{1,2} without a monochromatic triple, set c₀=c₁=0 and c_(i+2)=2c_(i+1)−c_i+δ_i, with δ_i=2 if the sum of the triple is 2 mod 3, and −2 otherwise. At a prime p>3, one common choice of initial slope g and point x exists iff some g makes the set {2ig+c_i} omit a residue. The search carries one growing mask per slope in each wheel. When all masks at a lower prime have filled it prunes the word immediately. For a proposed failing length n at the new prime, it also prunes if *any* slope misses more symbols than the remaining vertices can supply. Letter swap allows fixing the first letter to 1 without omitting an orbit; it negates every correction c and preserves the unit-branch wheel test.

For completeness the [affine blocking bound](https://github.com/eliottcassidy2000/abstract-structures/blob/aedd6699756f00a087bf87a7cd9bf4bd1f8fc1db/concepts/guarded-computation/gilbreath-wheel-redei-affine-phase-budget.md) has a short polynomial proof here. A failure needs n≥p. Then the points (i,c_i) meet every vertical line too. If n=p+k≤2p−2, write F(X,Y)=∏_i(X−iY−c_i). Failure means F(X,Y) is divisible by X^p−X for every Y∈F_p. The coefficient of X^(k+1) in the remainder is 1 plus the original coefficient of X^(k+1), a polynomial in Y of degree at most p−1; it must vanish identically. But the leading coefficient in Y^(p−1) is the coefficient of X^(k+1) in ∏_i(X−i). That product also has X^p−X as a factor, and the leading term of its monic degree-k quotient forces the coefficient to be −1. Contradiction. Thus only p≤(n+1)/2 can fail. The finite search at p=13 begins at 25 and at p=17 begins at 33, so it verifies every length omitted by neither bound.

## Breaking the obstruction with larger differences

Now fix the 35-letter word and a common residue b∈{1,2} of the **absolute** half-gap differences. At each transition the signed difference has forced sign and magnitude b+3t, t≥0. One repair is one transition with t>0. Require positive half-gaps, the named mod-3 word, and passage at every odd prime up to 35 (larger primes cannot fail a fixed offset pattern). At every prime the entire tape must share one initial point. CRT combines these points for the fixed tape, without assuming prime realization.

The exact tradeoff is:
```
orientation          b     least cap     repairs at least cap     least cap with just one
w and swap(reverse w) 1        8                   8                          14
w and swap(reverse w) 2       16                   6                         106
reverse w and swap w  1        8                   8                         158
reverse w and swap w  2       16                   5                          28
```
Here a cap is the maximum of the actual half-gaps. The symmetry preserving positivity and the cap is **reflection of the integer tape**, which swaps letters and reverses the word together. Pure reversal of residue labels does not preserve the positive gap problem. The change from cap 14 to cap 158 for the same b is a concrete loss of orientation data in the more symmetric unit-branch obstruction.

Example: for w, b=1, start with half-gap 6 and add 3 to the magnitude of the signed difference between half-gap indices 24 and 25 (zero-based). The cap is 14. The starting point may be chosen by CRT with mod-3 residue 1, odd parity, and residues (4,3,1,7,6,2,2,2,3) at primes (5,7,11,13,17,19,23,29,31). For the reverse, b=2, changing magnitude 2 to 5 at the **first** difference with starting gap 11 gives cap 28. The larger single-repair optima need larger increments at different positions. The [earlier 27-letter repair](https://github.com/eliottcassidy2000/math/blob/1752029e29f3f9de21b6369f4254fa85c98c6bee/research/gilbreath-wheel1155-word-minimum-cap-versus-one-defect.md) gives a distinct, smaller obstruction; its caps are not predictions for the next wheel.

Three inherited checks matter: the [March truncated toothpick tomography](https://github.com/eliottcassidy2000/math/blob/cbb51e9e815d6635bcf4713171753caaec0b5353/01-canon/theorems/THM-2507-truncated-radon-toothpick-tomography-and-nonaffine-root-boundary.md) preserves one slope across whole data; the [square-sum ladder](https://github.com/eliottcassidy2000/math/blob/dbbc83d13b0846c4ca1ef66620f511d43f2ef44d/research/three-rail-7-21-63-square-sum-quadratic-spacing.md) distinguishes a signed formal move from a positive physical edge; and the [finite-wheel persistent-orange construction](https://github.com/eliottcassidy2000/math/blob/1b4bb19878c4a2635b8e2360d0a5d29534bebd07/research/gilbreath-any-finite-wheel-persistent-orange-by-unit-puncture.md) shows why a sequence of stronger wheel exclusions need not settle an anchored prime wall. Here the exact repair preserves *one starting phase* at each prime and searches actual positive magnitudes, not only their residues.

## Replay (Node.js)

```js
const assert=require('node:assert/strict');
function first(L,p){
 const P=[5,7,11,p],W=new Int32Array(L),C=new Int32Array(L),X=P.map(t=>new Int32Array(t*(L+1))),A=P.map(t=>(1<<t)-1);
 const dif=P.map(t=>Array.from({length:L},(_,i)=>Array.from({length:t},(_,g)=>2*i*g%t)));
 const out=[];let visits=0;
 function pc(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0xf0f0f0f)*0x1010101)>>>24;}
 function step(n){
  for(let a=1;a<=2;a++){
   if(n===0&&a===2) continue;
   if(n>=2&&W[n-1]===a&&W[n-2]===a)continue;
   visits++;
   W[n]=a;C[n]=n<2?0:2*C[n-1]-C[n-2]+((W[n-2]+W[n-1]+a)%3===2?2:-2);
   let ok=true;
   for(let j=0;j<4&&ok;j++){
    const t=P[j],x=X[j],cur=(n+1)*t,last=n*t,c=(C[n]%t+t)%t,alls=A[j],row=dif[j][n];let rem=L-n-1;
    if(j===3){
     for(let g=0;g<t;g++){const u=x[last+g]|(1<<((c+row[g])%t));x[cur+g]=u;if(t-pc(u)>rem){ok=false;break;}}
    }else{
     let pass=false;
     for(let g=0;g<t;g++){const u=x[last+g]|(1<<((c+row[g])%t));x[cur+g]=u;if(u!==alls)pass=true;}
     ok=pass;
    }
   }
   if(ok){if(n+1<L)step(n+1);else out.push(Array.from(W).join(""));}
  }
 }
 step(0);return {L,p,visits,words:out};
}
const mod=(a,p)=>(a%p+p)%p;
function repair(word,base,G){
 const w=Array.from(word,Number),N=w.length,p=Array.from({length:N},(_,i)=>i+1).filter(v=>v>3&&Array.from({length:Math.floor(Math.sqrt(v))-1},(_,i)=>i+2).every(d=>v%d));
 const P=p.length,m=p.map(v=>new Int32Array(N+1)),full=p.map(v=>(1<<v)-1),gap=new Int32Array(N-1),pos=new Int32Array(N);
 const gain=Array.from({length:N-2},(_,i)=>mod(2*base-w[i]-w[i+1]-w[i+2],3)===0?1:-1);
 let best=Infinity,ex=null,steps=0;
 function step(i,g,x,c){
  if(c>=best)return;
  steps++;gap[i-1]=g;pos[i]=x;
  for(let j=0;j<P;j++){const u=m[j][i-1]|(1<<mod(x,p[j]));if(u===full[j])return;m[j][i]=u;}
  if(i===N-1){
   best=c;ex={gaps:Array.from(gap),phase:p.map((v,j)=>[v,Array.from({length:v},(_,i)=>i).find(z=>!(m[j][N-1]>>mod(-z,v)&1))])};return;
  }
  for(let d=base;d<G;d+=3){const h=g+gain[i-1]*d;if(h>0&&h<=G)step(i+1,h,x+2*h,c+(d!==base));}
 }
 for(let j=0;j<P;j++)m[j][0]=1;
 for(let g=1;g<=G;g++)if(mod(2*g-w[1]+w[0],3)===0)step(1,g,2*g,0);
 return {base,G,best:Number.isFinite(best)?best:null,ex,steps};
}
const O=w=>[...new Set([w,w.split('').reverse().join(''),w.replace(/[12]/g,x=>3-Number(x)),w.split('').reverse().join('').replace(/[12]/g,x=>3-Number(x))])];

function one(w,b,limit){
 const n=w.length,W=Array.from(w,Number),P=[5,7,11,13,17,19,23,29,31].filter(p=>p<=n),F=P.map(p=>(1<<p)-1),mod=(x,p)=>(x%p+p)%p;
 const s=Array.from({length:n-2},(_,i)=>mod(2*b-W[i]-W[i+1]-W[i+2],3)===0?1:-1),u=[0];
 for(const t of s)u.push(u.at(-1)+b*t);
 let best=limit+1,eg=null,tests=0;
 for(let j=0;j<s.length;j++)for(let t=1;3*t<limit;t++){
  const g=u.map((x,i)=>x+(i>j?3*t*s[j]:0)),high=Math.max(...g),low=Math.min(...g);
  if(high-low>=best)continue;
  const v=[0];for(const x of g)v.push(v.at(-1)+2*x);
  for(let z=1-low;z+high<best;z++){
   if(mod(2*z-W[1]+W[0],3)!==0)continue;
   tests++;
   const phases=[];let ok=true;
   for(let q=0;q<P.length;q++){
    const p=P[q];let mask=0;
    for(let i=0;i<n;i++) {mask|=1<<mod(v[i]+2*i*z,p);if(mask===F[q]){ok=false;break;}}
    if(!ok)break;
    for(let j=0;j<p;j++)if(!(mask>>mod(-j,p)&1)){phases.push([p,j]);break;}
   }
   if(ok){best=z+high;eg={j,t,z,phases};break;}
  }
 }
 return {w,b,best,eg,tests};
}
const W="11221212121212212212112211212121121", R=W.split("").reverse().join("");
for(let n=25;n<35;n++)assert.equal(first(n,13).words.length,0);
assert.deepEqual(first(35,13).words,[W,R]);
for(let n=33;n<=35;n++)assert.equal(first(n,17).words.length,0);
for(const [w,b,G,e,H] of [[W,1,8,8,14],[W,2,16,6,106],[R,1,8,8,158],[R,2,16,5,28]]){
 assert.equal(repair(w,b,G-1).best,null);
 assert.equal(repair(w,b,G).best,e);
 assert.equal(one(w,b,H).best,H);
}
```
The last routine enumerates all possible single-repair locations and all positive increments whose resulting gap span fits below its current best bound. Checking through any verified witness cap exhausts every smaller cap.

## Full cap frontier, and where the reversal penalty enters

Here is the minimum cap for repair budgets 1 through 8 (a budget allows *at most* that many repaired differences):
```
orientation  residue     1    2   3   4   5   6   7   8
w               1       14   14  14  11  11  11  11   8
w               2      106   28  22  17  17  16  16  16
reverse w       1      158   22  14  11  11  11  10   8
reverse w       2       28   28  25  19  16  16  16  16
```
There are no new drops after eight: those are already the unrestricted optima. The reversal can hurt at one repair and help at two repairs; for residue 1 the two orientations converge again at four repairs. In the one-repair column the caps through prime 11 alone are (14,91,98,28). Prime 13 lifts them to (14,106,158,28); no larger prime changes the one-repair optimum. Thus the 60-unit increase from 98 to 158 for the reversed word occurs at the first new wheel itself, not somewhere among the later wheels.

The following code is meant as an addition to the replay definitions above. The search delays no decision: whenever a prefix fills some prime's residue clock, no continuation can repair that prefix. Substituting a cap and budget into this test lists precisely the allowed gap tapes, so each reported cap is checked directly and its predecessor is excluded.
```js
function repairBudget(word,base,G,limit,only){
 const w=Array.from(word,Number),N=w.length,p=Array.from({length:N},(_,i)=>i+1).filter(v=>v>3&&Array.from({length:Math.floor(Math.sqrt(v))-1},(_,i)=>i+2).every(d=>v%d));
 const P=p.length,m=p.map(v=>new Int32Array(N+1)),full=p.map(v=>(1<<v)-1),gap=new Int32Array(N-1),pos=new Int32Array(N);
 const gain=Array.from({length:N-2},(_,i)=>mod(2*base-w[i]-w[i+1]-w[i+2],3)===0?1:-1);
 let best=Infinity,ex=null,steps=0,count=0;
 function step(i,g,x,c){
  if(c>limit || (only&&ex))return;
  steps++;gap[i-1]=g;pos[i]=x;
  for(let j=0;j<P;j++){const u=m[j][i-1]|(1<<mod(x,p[j]));if(u===full[j])return;m[j][i]=u;}
  if(i===N-1){
   if(c<best){best=c; if(!only) count=0;} if(c!==best)return;count++;ex={gaps:Array.from(gap),phase:p.map((v,j)=>[v,Array.from({length:v},(_,i)=>i).find(z=>!(m[j][N-1]>>mod(-z,v)&1))])};return;
  }
  for(let d=base;d<G;d+=3){const h=g+gain[i-1]*d;if(h>0&&h<=G)step(i+1,h,x+2*h,c+(d!==base));}
 }
 for(let j=0;j<P;j++)m[j][0]=1;
 for(let g=1;g<=G;g++)if(mod(2*g-w[1]+w[0],3)===0)step(1,g,2*g,0);
 return {base,G,best:Number.isFinite(best)?best:null,ex,steps,count};
}

const frontier = [["11221212121212212212112211212121121",1,[14,14,14,11,11,11,11,8]],["11221212121212212212112211212121121",2,[106,28,22,17,17,16,16,16]],["12112121211221121221221212121212211",1,[158,22,14,11,11,11,10,8]],["12112121211221121221221212121212211",2,[28,28,25,19,16,16,16,16]]];
for(const [w,b,row] of frontier) for(let d=1;d<=8;d++){
 const G=row[d-1];
 assert.notEqual(repairBudget(w,b,G,d,true).best,null);
 assert.equal(repairBudget(w,b,G-1,d,true).best,null);
}
```
