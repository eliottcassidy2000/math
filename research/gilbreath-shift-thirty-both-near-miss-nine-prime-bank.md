# One wheel can reject both shift-thirty near misses: nine primes exactly

The [four completed prime screens](https://github.com/eliottcassidy2000/math/blob/f4d8313f7d79e43e42b911e01c56396b4ad1dbf2/research/gilbreath-shift-thirty-four-completed-screen-union-and-near-miss-certificates.md) produced two eleven-endpoint hits, each disqualified by an actual extra prime. Take the ten [first targeted addresses](https://github.com/eliottcassidy2000/math/blob/ffdc7594b688ac633a3beb0f12430f7463e30a4c/research/gilbreath-shift-thirty-near-miss-targeted-cover-frontier.md) together with the thirteen fresh extras recorded by the [second targeted scan](https://github.com/eliottcassidy2000/math/blob/36e8d984a4329a1b82f586cd97c8f98a8e6d890e/research/gilbreath-shift-thirty-targeted-wheel-global-coverage-price.md). The two sets are disjoint. Not all 23 extras are needed to reject the old starts; here the target deliberately kills *all* 23 addresses simultaneously on a fresh progression.

| Protected endpoints | First feasible cap | Primes at that cap | Global minimum number of primes | First cap attaining that minimum |
|--:|--:|--:|--:|--:|
| 11 | 43 | 10 | 9 | 73 |
| 12 | 43 | 10 | 9 | 103 |

In half-offset coordinates (p,r) forces divisibility by p when a site h satisfies h=r mod p, by setting the actual start to −2r modulo p. A shared ten-prime bank at cap 43 is
```
(11,9) (13,12) (17,4) (19,8) (23,18) (29,2) (31,3) (37,33) (41,13) (43,32).
```
The nine-prime banks at their earliest caps are
```
11 endpoints: (13,12) (17,8) (19,8) (23,14) (37,20) (41,13) (53,32) (71,69) (73,2).
12 endpoints: (13,12) (19,8) (23,14) (29,10) (31,20) (43,32) (53,42) (71,69) (103,88).
```
Their CRT strides are respectively 40,245,411,274,991 and 85,118,581,914,613 before any other small-prime screening. The bank at cap 43 works unchanged for both lengths. The earliest nine-prime banks do not optimize the rest of the window; the global partial-cover score remains a separate constraint.

**Completeness.** Every allowed class is a mask of its intersections with the 23 addresses; on the same prime a strict subset mask can be dropped for this pure targeted question. Search branches on one as-yet uncovered site, using at most one residue at each prime. For an upper bound on further coverage, use the largest remaining mask size at each unused prime and sum the top k values. The cap 41 failure proves infeasibility at all lower caps. To show no smaller bank can work with *any* primes, note that primes larger than 316 (the span of the target half-offsets) hit at most one chosen site, whereas the prime 2 cannot be used on odd starts. In the relaxed replay discard every actual singleton mask and provide independent priced singleton masks for *every* site. This weakens the original constraints and still cannot reach the target in eight. The displayed nine-prime banks are checked directly. No assertion of primality of future endpoints is needed.

```js
const H=[32,95,161,191,236,242,285,294,312,324,8,20,42,60,75,140,144,152,168,233,272,282,300], E=[0,30,62,99,137,167,215,245,275,305,335,365];
function solve(n,cap){
 const P=[]; for(let p=3;p<=cap;p+=2)if(P.every(q=>p%q))P.push(p);
 const O=P.flatMap((p,i)=>Array.from({length:p},(_,r)=>r).filter(r=>!E.slice(0,n).some(e=>e%p===r)).map(r=>({p,r,i,u:1n<<BigInt(i),b:H.reduce((b,x,j)=>b|(x%p===r?1<<j:0),0)})).filter(o=>o.b)).filter((o,_,A)=>!A.some(w=>w.i===o.i&&w.b!==o.b&&(w.b&o.b)===o.b));
 const J=H.map((_,j)=>O.filter(o=>o.b>>j&1)),all=(1<<H.length)-1, memo=new Map(),w=[];let nodes=0,ans=null;
 function pc(x){let t=0;while(x){x&=x-1;t++;}return t;}
 function go(m,used,k){
  nodes++;if(!m){ans=w.slice();return true}if(!k)return false;
  const K=used*8388608n+BigInt(m);if((memo.get(K)??0)>=k)return false;memo.set(K,k);
  let C=null;
  for(let j=0;j<H.length;j++)if(m>>j&1){
   const a=J[j].filter(o=>!(used&o.u));
   if(!a.length)return false;if(!C||a.length<C.length)C=a;
  }
  const sizes=new Uint8Array(P.length);
  for(const o of O)if(!(used&o.u))sizes[o.i]=Math.max(sizes[o.i],pc(o.b&m));
  if(sizes.sort().reverse().slice(0,k).reduce((a,b)=>a+b,0)<pc(m))return false;
  const union=C.reduce((a,o)=>a|o.b,0);
  C.sort((a,b)=>pc(b.b&m)-pc(a.b&m));
  for(const o of C){w.push(o);if(go(m&~o.b,used|o.u,k-1))return true;w.pop();}
  return false;
 }
 for(let k=1;k<=P.length;k++)if(go(all,0n,k))return {n,cap,k,nodes,ans:ans.map(o=>[o.p,o.r])};
 return {n,cap,k:null,nodes};
}
function relaxed(n,cap){
 const P=[]; for(let p=3;p<=cap;p+=2)if(P.every(q=>p%q))P.push(p);
 let O=P.flatMap((p,i)=>Array.from({length:p},(_,r)=>r).filter(r=>!E.slice(0,n).some(e=>e%p===r)).map(r=>({p,r,i,u:1n<<BigInt(i),b:H.reduce((b,x,j)=>b|(x%p===r?1<<j:0),0)})).filter(o=>o.b)).filter((o,_,A)=>!A.some(w=>w.i===o.i&&w.b!==o.b&&(w.b&o.b)===o.b));
 O=O.filter(o=>(o.b&(o.b-1))!==0);
 for(let j=0;j<H.length;j++){const i=P.length;P.push(1000+j);O.push({p:1000+j,r:0,i,u:1n<<BigInt(i),b:1<<j});}
 const J=H.map((_,j)=>O.filter(o=>o.b>>j&1)),all=(1<<H.length)-1, memo=new Map(),w=[];let nodes=0,ans=null;
 function pc(x){let t=0;while(x){x&=x-1;t++;}return t;}
 function go(m,used,k){
  nodes++;if(!m){ans=w.slice();return true}if(!k)return false;
  const K=used*8388608n+BigInt(m);if((memo.get(K)??0)>=k)return false;memo.set(K,k);
  let C=null;
  for(let j=0;j<H.length;j++)if(m>>j&1){
   const a=J[j].filter(o=>!(used&o.u));
   if(!a.length)return false;if(!C||a.length<C.length)C=a;
  }
  const sizes=new Uint8Array(P.length);
  for(const o of O)if(!(used&o.u))sizes[o.i]=Math.max(sizes[o.i],pc(o.b&m));
  if(sizes.sort().reverse().slice(0,k).reduce((a,b)=>a+b,0)<pc(m))return false;
  const union=C.reduce((a,o)=>a|o.b,0);
  C.sort((a,b)=>pc(b.b&m)-pc(a.b&m));
  for(const o of C){w.push(o);if(go(m&~o.b,used|o.u,k-1))return true;w.pop();}
  return false;
 }
 for(let k=1;k<=P.length;k++)if(go(all,0n,k))return {n,cap,k,nodes,ans:ans.map(o=>[o.p,o.r])};
 return {n,cap,k:null,nodes};
}
const a=[[11,41,null],[12,41,null],[11,43,10],[12,43,10],[11,71,10],[11,73,9],[12,101,10],[12,103,9]];
for(const [n,c,k] of a) if(solve(n,c).k!==k)throw Error("finite cap "+n+" "+c);
for(const n of [11,12])if(relaxed(n,317).k!==9)throw Error("unbounded cap");
```
