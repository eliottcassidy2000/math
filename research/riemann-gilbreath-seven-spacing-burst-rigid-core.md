# Every seven-spacing zero-charge burst has the same 32-gap core

The [sharp seven-spacing result](https://github.com/eliottcassidy2000/abstract-structures/blob/9c63e23b57feda8384cfc4231b8d7f972b8acd17/abstract-concepts/gilbreath-depth-five-seven-zero-charge-spacings.md) concerns first positive hot depth five, ordinary gap cap 14, and no restriction on the number of long gaps. I enumerated and deduplicated the *words* for a seven-spacing zero-charge burst, not just their wheel lifts. There are **exactly four** fully admissible words:
```
a 4 6 2 3 4 3 2 6 7 5 1 6 5 3 7 6 5 4 3 6 5 7 3 2 3 1 5 6 7 6 5 6 b
a in {3,5}, b in {1,3}.
```
All four have exactly the same first-hit columns inside the recorded word: 0,3,8,12,15,20,24,28. Their spans are 296,300,300,304, so **296 is the sharp admissible minimum**, not just one example.

None of the four words has all the required prime sites at any positive start ≤10^15, even before asking about composite interlopers. The entire exclusion uses divisibility by primes ≤491 for starts >997; smaller starts are checked directly. The upper bound scopes only these seven-spacing maximal bursts.

## Word enumeration

A vertex keeps a width-six first-hit word and its start residue modulo 1155. Join by 4 or by 3 then 5, requiring that the full overlap has exactly the indicated first-hit columns. This last check ensures that the marks are *successive*, rather than a selected subsequence omitting an intervening mark. Read every path of weight seven, test its actual 35 offsets through prime 31, and deduplicate its half-gap word. Any larger prime cannot be exhausted by 35 sites.

```js

const H=[],D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
function gen(w,e){let i=w.length;if(i===6){H.push(w);return}for(let h=1;h<=7;h++){const f=[h];for(let j=1;j<=i;j++)f[j]=Math.abs(e[j-1]-f[j-1]);if(i>0&&(i===5?f[i]<2:f[i]>1))continue;gen([...w,h],f)}}
gen([],[]);
const hit=w=>{let a=w.slice(),marks=new Set(Array.from({length:w.length-5},(_,i)=>i));for(let t=1;t<=5;t++){a=D(a);for(let j of marks)if(t===5?a[j]<2:a[j]>1)marks.delete(j);}return [...marks]}
const offsets=w=>w.reduce((a,h)=>(a.push(a.at(-1)+2*h),a),[0]);
const J={3:new Map(),4:new Map(),5:new Map()};
for(let s=0;s<H.length;s++)for(let t=0;t<H.length;t++)for(let k of [3,4,5])if(H[s].slice(k).every((x,i)=>x===H[t][i])){
 if(!J[k].has(s))J[k].set(s,[]);J[k].get(s).push([t,H[t].slice(6-k)]);
}
const W=1155,U=Array.from({length:W},(_,x)=>[3,5,7,11].every(p=>x%p)),A=new Map();const Q=H.map(w=>{const l=offsets(w);return Array.from({length:W},(_,x)=>x).filter(x=>l.every(h=>U[(x+h)%W]))});
function add(s,t,k,w,marks){
 const O=offsets(w);
 if(hit(w).join()!=marks.join())return;
 for(let x of Q[s])if(O.slice(7).every(h=>U[(x+h)%W])){
  const u=s*W+x,v=t*W+(x+O[k])%W;if(!A.has(u))A.set(u,[]);
  A.get(u).push([v,k/4,w.slice(6),marks.slice(1)]);
 }
}
for(let s=0;s<H.length;s++){
 for(let [t,b] of J[4].get(s)??[])add(s,t,4,[...H[s],...b],[0,4]);
 for(let [t,b] of J[3].get(s)??[])for(let [u,c] of J[5].get(t)??[])add(s,u,8,[...H[s],...b,...c],[0,3,8]);
}
let result=new Map(),best=Infinity;
function dfs(x,n,w,m){if(n===7){
  let O=offsets(w);if([13,17,19,23,29,31].some(p=>new Set(O.map(o=>o%p)).size===p))return;
  if(hit(w).join()!==m.join())throw ["unexpected",w,m,hit(w)];
  let p=O.at(-1);best=Math.min(p,best);result.set(w.join(""),[m,p,O]);return;}
 for(let [y,k,b,tail] of A.get(x)??[])if(n+k<=7)dfs(y,n+k,[...w,...b],[...m,...tail.map(z=>z+4*n)]);
}
for(let x of A.keys())dfs(x,0,H[Math.floor(x/W)],[0]);const words=[...result];console.log({H:H.length,states:A.size,words:result.size,best,ex:words.map(([w,[m,v]])=>[w,m,v])});

```

## Divisibility replay

The four words survive the 37-wheel in 4,752, 2,400, 6,300 and 3,240 residue classes, respectively. This leaves 2,249,392 starts at the stated horizon. The largest least eliminating prime above 37 is respectively 181,167,491,167.

```js

const X=10**15, P=[2,3,5,7,11,13,17,19,23,29,31,37],extra=[];
for(let p=41;p<=997;p+=2){let prime=true;for(let q=3;q*q<=p;q+=2)if(p%q===0){prime=false;break}if(prime)extra.push(p)}
const words=["3462343267516537654365732315676561","3462343267516537654365732315676563","5462343267516537654365732315676561","5462343267516537654365732315676563"];
function replay(w){
 let O=[0];for(let h of w)O.push(O.at(-1)+2*Number(h));
 const ok=p=>{let R=new Uint8Array(p).fill(1);for(let o of O)R[(p-o%p)%p]=0;return R};
 let V=[0],M=1,l=[];
 for(let p of P){const R=ok(p),T=[];for(let x of V)for(let j=0;j<p;j++){let y=x+j*M;if(R[y%p])T.push(y)}V=T;M*=p;l.push(V.length);}
 const masks=extra.map(p=>[p,ok(p)]);let v=0,last=0;
 for(let x of V)for(let t=x;t<=X;t+=M)if(t>997){v++;const h=masks.findIndex(([p,R])=>!R[t%p]);if(h>=0)last=Math.max(last,masks[h][0]);else throw ["survivor",t,w];}
 function prime(t){for(let d=2;d*d<=t;d++)if(t%d===0)return false;return t>=2}
 for(let q=3;q<=997;q+=2)if(O.every(o=>prime(q+o)))throw ["small",q,w];
 return [l,V.length,v,last];
}
console.log(words.map(replay));

```
