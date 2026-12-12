# An extra deletion lowers the prime cap for the deepest gap-20 row

This combines [Euclid's two extremal layers](https://github.com/eliottcassidy2000/math/commit/4790481ff676d34d6e18b1b93105070717447de1) with [Weil's guard dictionary](https://github.com/eliottcassidy2000/math/commit/3d3317823e5b48ce4e07de30de1db62a6d8a1515). An exact wheel image means the full survivor set of a start class, in the common 208-site envelope. Only one deletion residue may be chosen per prime.

Each depth-33 board is one of the seven 200-site peaks with three extra half-offsets omitted: 425, 494, and one of 393 or 395. The depth-34 boards add omission 360. Every seed gives the same sharp guard budget:

| Sites / depth | Chosen omission | Minimum extra primes beyond 89# | First full prime cap | Least extra-prime product |
|--|--:|--:|--:|--:|
|197 / 33|393|2|101|9,797|
|197 / 33|395|3|113|1,194,749|
|196 / 34|393|3|113|1,107,061|
|196 / 34|395|4|131|156,512,119|

**The reversal.** The size-198 precursor omitting 393 and 425 needs cap 109. Delete 494, and the deeper board needs only cap **101**: 494−393=101, and the complete envelope class 90 mod 101 is exactly {393,494}. Use residue 37 mod 97 for 425. In the 395 branch there is no comparable sharing. At size 196 both 360 and 395 have just prime 113 available up through that cap; 131 supplies the missing second prime. One can take residues 37 at 97, 58 at 109, 21 at 113 and 2 at 131. These are half-offsets; in start coordinates replace a residue r by −2r.

**Exact precursor and lower bounds.** At 89# the only wheel omission mask contained in any of the 28 target masks is its original eight-omission seed. The first two seeds each give four addresses; the other five each give two. Beyond 89 the only collision possible between extra deleted sites is 393,494 at 101: no other pair difference has a prime factor above 89. Thus the guard-count lower bounds are global. The union recurrence checks choices in increasing prime order for the cap. It also minimizes the product through 773, enough because primes above the span 737 can delete only a singleton and at most four such primes are ever needed. Using more than the minimum number of primes cannot lower any displayed product: its product is at least 97 to the number of primes.

The seven-seed CRT address counts, which are not counts of guard assignments, are:

| Sites, deletion | At its first full cap | With the minimum-product sparse supplement | At full 131# |
|--|--:|--:|--:|
|197, 393|18|18|6,995,840|
|197, 395|2,960|18|2,527,680|
|196, 393|9,488|18|2,480,800|
|196, 395|161,280|36|161,280|

The two branches have seven boards each but different address weights. These counts are exact in one orientation, not estimates of prime occurrence.

## Exact replay

Process a prime by taking the union with one complete residue class. Retain each choice separately when counting addresses; for optimization, keep only the lexicographically least (number of effective new primes, product) at an omission mask. Skip residues that add nothing only in optimization. There are at most 12 local mask bits per target. The same replay checks all 28 binary-entry depths.

```js

const w = "572919291999875765732795697327516951695361596153697987996591635765732795:59765732799899787956997875765736597215787536373839";
const bank=[];
for(const a of [0,1])for(const b of [0,1,2]){
 const v=[...w];
 if(a){v[47]="9";v[49]="3";}
 if(b===1){v[92]=":";v[93]="5";}
 if(b===2){v[89]="9";v[90]="7";}
 bank.push(v.join(""),v.reverse().join(""));
}

const P=[];for(let p=2;p<=737;p++)if(P.every(q=>p%q))P.push(p);
const A=bank.map(w=>{const a=[0];for(const c of w)a.push(a.at(-1)+(c===":"?10:Number(c)));return a;});
const data={P,A};


const X=A.filter((_,i)=>i%2===0);
const union=[...new Set(X.flat())].sort((a,b)=>a-b);
const forced=P.filter(p=>p>2).map(p=>[p,Array.from({length:p},(_,i)=>i).filter(i=>!X[0].some(x=>x%p===i))]).filter(([p,a])=>a.length===1).map(([p,a])=>[p,a[0]]);
const U=Array.from({length:738},(_,i)=>i).filter(i=>!forced.some(([p,r])=>i%p===r));
const bit=U.map((_,i)=>1n<<BigInt(i)), mask=xs=>xs.reduce((s,x)=>s|bit[U.indexOf(x)],0n),count=x=>{let i=0;for(;x;x&=x-1n)i++;return i;};


const L=[[78,444,576,828,1054,1176,1234,148],[78,444,576,828,1054,1176,1234,504],[78,444,576,828,1054,1176,1234,804],[78,444,576,828,1054,1176,1234,1078],[78,444,576,828,1054,1176,1234,844]].map(s=>mask(s.map(x=>x/2))),R=[[36,280,576,828,1134,1234,148,16],[36,280,576,828,1134,1234,148,594],[36,280,576,828,1134,1234,148,706],[36,280,576,828,1134,1234,148,1054],[36,280,576,828,1134,1234,148,1114],[36,280,576,828,1134,1234,148,1458],[36,280,576,828,1134,1234,504,16],[36,280,576,828,1134,1234,504,594],[36,280,576,828,1134,1234,504,706],[36,280,576,828,1134,1234,504,1054],[36,280,576,828,1134,1234,504,1114],[36,280,576,828,1134,1234,504,1458],[36,280,576,828,1134,1234,804,16],[36,280,576,828,1134,1234,804,594],[36,280,576,828,1134,1234,804,706],[36,280,576,828,1134,1234,804,1054],[36,280,576,828,1134,1234,804,1114],[36,280,576,828,1134,1234,804,1458],[36,280,576,828,1134,1234,1078,16],[36,280,576,828,1134,1234,1078,594],[36,280,576,828,1134,1234,1078,706],[36,280,576,828,1134,1234,1078,1054],[36,280,576,828,1134,1234,1078,1114],[36,280,576,828,1134,1234,1078,1458],[36,280,576,828,1134,1234,540,706],[36,280,576,828,1134,1234,960,1458]].map(s=>mask(s.map(x=>x/2)));
const decode=a=>U.flatMap((x,i)=>a&bit[i]?[2*x]:[]);
const cons=[...new Set(X.flat())], N=mask(cons);
const primeClasses=P.filter(p=>p>2).map(p=>Array.from({length:p},(_,i)=>mask(U.filter(x=>x%p===i)))).filter(h=>h.every(Boolean)).map(h=>h.filter(s=>s!==0n && !(s&N)&&count(s)<=10));
const ok=a=>primeClasses.every(h=>h.some(s=>(s&a)===s));
if(![...L,...R].every(ok))throw Error("peak");

const peak=[...L,...R], memo=new Map();
function depth(s){if(memo.has(s))return memo.get(s);
  const u=U.filter((x,i)=>!(s&bit[i]));
  let g=u.slice(1).map((x,i)=>x-u[i]), k=0;
  while(g.some(x=>x>1)){g=g.slice(1).map((x,i)=>Math.abs(x-g[i]));k++}
  memo.set(s,k);return k;
}

const seeds=[[8,18,140,288,402,414,567,617],[18,140,288,297,402,414,567,617],[18,140,288,353,402,414,567,617],[18,140,288,402,414,527,567,617],[18,140,288,402,414,557,567,617],[18,140,288,402,414,567,617,729],[39,222,288,402,414,527,588,617]];
const Q=[];for(let p=2;p<=773;p++)if(Q.every(q=>p%q))Q.push(p);
function board(D){
 const full=(1<<D.length)-1, ix=new Map(D.map((d,i)=>[d,1<<i]));
 const groups=p=>{const a=new Array(p).fill(0);for(const x of U)a[x%p]|=ix.get(x)??(1<<D.length);
 return a.map((m,r)=>[m,r]).filter(([m])=>m<=full);};
 let old=new Map([[0,1n]]);
 for(const p of Q.filter(p=>p>2&&p<=89)){
  const b=new Map();for(const [m] of groups(p))for(const [k,n] of old)b.set(k|m,(b.get(k|m)||0n)+n);
  old=b;
 }
 const starts=[...old].map(([m,n])=>[D.filter((_,i)=>!(m>>i&1)),String(n)]);
 let A=new Map([...old].map(([m])=>[m,{k:0,z:1n,guards:[]}]));
 let first=[];const M=[];
 for(const p of Q.filter(p=>p>89)){
  const G=groups(p).filter(([m])=>m);
  const B=new Map(A);
  for(const [v,t] of A)for(const [m,r] of G)if((m|v)!==v){
   const k=m|v,n={k:t.k+1,z:t.z*BigInt(p),guards:[...t.guards,[p,r,D.filter((_,i)=>m>>i&1)]]};const o=B.get(k);
   if(!o||n.k<o.k||(n.k===o.k&&n.z<o.z))B.set(k,n);
  }
  A=B;
  if(A.has(full)&&(!first.length||A.get(full).k<first.at(-1)[1])){const e=A.get(full);first.push([p,e.k,String(e.z),e.guards]);}
  if(G.some(([m])=>(m&(m-1))!==0)&&p<737)M.push([p,G.filter(([m])=>(m&(m-1))!==0).map(([m])=>D.filter((_,i)=>m>>i&1))]);
 }
 const e=A.get(full);
 return {first,z:String(e.z),guards:e.guards,old:starts,multi:M};
}

const qs=Q.filter(p=>p>2&&p<=131);
const tot={};for(const i of [0,1,2,3,4,5,6])for(const a of [393,395])for(const h of [0,1]){
 const D=[...seeds[i],a,425,494,...(h?[360]:[])],T=new Set(D),R=D.slice(8);
 const C=(P)=>{const d=D.length,full=(1<<d)-1,ix=new Map(D.map((z,i)=>[z,1<<i]));let T=new Map([[0,1n]]);
 for(const p of P){const a=Array(p).fill(0);for(const y of U)a[y%p]|=ix.get(y)??(1<<d);const X=new Map();for(const m of a)if(m<=full)for(const [k,w] of T)X.set(k|m,(X.get(k|m)||0n)+w);T=X;}return String(T.get(full)||0n);};
 const opt=board(D);const p=opt.first[0][0],g=opt.guards.map(x=>x[0]);
 const exp=[[101,2,"9797","97,101"],[113,3,"1194749","97,109,113"],[113,3,"1107061","97,101,113"],[131,4,"156512119","97,109,113,131"]][h*2+(a===395?1:0)];
 const o=opt.old;
 if(p!==exp[0]||opt.first.length!==1||opt.first[0][1]!==exp[1]||opt.z!==exp[2]||g.join()!==exp[3]||
  o.length!==1||o[0][0].join()!==R.join()||o[0][1]!==String(i<2?4:2)||
  depth(mask(D))!==33+h)throw Error("extremal certificate "+[i,a,h]);
 const key=h+':'+a;const x=[C(qs.filter(q=>q<=p)),C(qs.filter(q=>q<=89||g.includes(q))),C(qs)].map(BigInt);tot[key]=(tot[key]??[0n,0n,0n]).map((n,i)=>n+x[i]);
}

const out=Object.fromEntries(Object.entries(tot).map(([k,v])=>[k,v.map(String)]));
const exp={"0:393":["18","18","6995840"],"1:393":["9488","18","2480800"],"0:395":["2960","18","2527680"],"1:395":["161280","36","161280"]};
if(JSON.stringify(out)!==JSON.stringify(exp))throw Error("weighted addresses"); console.log(out);
```
