# Five-unit Gilbreath ceiling through one million

I extended the [constant-interval compiler](https://github.com/eliottcassidy2000/math/blob/1b386e70dd7eafa26f342569f8fb2956333d0ff0/research/gilbreath-five-unit-all-wheel-constant-interval-compiler.md) to every prime 11≤q≤1,000,000 with q≡1 mod 3: 39,230 parameters. It gives the exact raw admissibility ceiling for half-gaps bounded by q+5 and a positive q-multiple run in the second normalized row. Under that paper's eleven-template classification, the successive raw records are (13,15), (67,16), (307,18), (937,28), (77,377,29), and (105,097,40). There are 42 parameters with raw ceiling at least 29.

The same replay checks 190,944 early actual-prime starts (from 3 through each m+2, with m the raw admissible ceiling), with no exceptions. This gives an upper bound of 38 actual second-row outputs across the range. It does not show an actual prime block attaining 38, or control other gap caps or larger q. See the source for proofs of both the compiler and the early-start criterion. The improvement here is the expanded exact range and the new marked record parameters, not an independent proof of the classification.

```js
const mod=(x,p)=>(x%p+p)%p;
function primes(n){const a=new Uint8Array(n+1),P=[];for(let i=2;i<=n;i++)if(!a[i]){P.push(i);if(i*i<=n)for(let j=i*i;j<=n;j+=i)a[j]=1}return P}
function first(q){for(let n=3;;n+=2){if((q+8)%n===0)continue;let p=true;for(let a=3;a*a<=n;a+=2)if(n%a===0){p=false;break;}if(p)return n;}}
function inv(a,p){let b=p,x=1,y=0;while(b){const k=Math.floor(a/b);[a,b]=[b,a-k*b];[x,y]=[y,x-k*y];}return mod(x,p);}
function templates(q){
 const W=[3,4,q+5,q+4],C=[q+1,q+2,1,2,q+3];
 return [...W.map((_,f)=>[f,[]]),[1,[5]],...C.map((_,j)=>[3,C.slice(j)]),[3,[3,2,q+3]]]
   .map(([f,c])=>[c,W.map((_,j)=>W[(f+j)%4])]);
}
function missing(q,m,p,c,W){
 if(p===2)return 1;
 const S=2*(q+8),d=S%p?inv(S%p,p):0,L=m-c.length,B=Math.floor(L/4),R=L%4,I=[];
 function add(x,len){
  if(!len)return;
  const a=mod(d?mod(x,p)*d:x,p);if(!d)len=1;
  if(len>=p){I.push([0,p]);return;}
  I.push([a,Math.min(p,a+len)]);if(a+len>p)I.push([0,a+len-p]);
 }
 let z=0;add(z,1);for(const a of c){z+=a;add(z,1);}
 let u=z;for(const a of W){u+=a;add(u,B);}
 z+=B*S;for(let j=0;j<R;j++){z+=W[j];add(z,1);}
 I.sort((a,b)=>a[0]-b[0]);let end=0,used=0;
 for(const [a,b] of I){if(b>end){used+=b-Math.max(a,end);end=b;}}
 return p-used;
}
function ceiling(q){
 const p=first(q),P=primes(4*p+6),T=templates(q);let lo=9,hi=4*p+5;
 const ok=m=>T.some(([c,W])=>m>c.length&&P.every(r=>r>m+1||missing(q,m,r,c,W)>0));
 if(!ok(lo)||ok(hi))throw Error("bounds");
 while(hi-lo>1){const m=Math.floor((hi+lo)/2);if(ok(m))lo=m;else hi=m;}return lo;
}
const Q=primes(1000000).filter(q=>q>=11&&q%3===1),P=primes(1000);let best=0,peaks=[], trials=0,exceptions=[],records=[];for(const q of Q){const m=ceiling(q);if(m>best){best=m;peaks.push([q,m]);}if(m>=29)records.push([q,m]);for(let i=1;P[i]<=m+2;i++){const G=Array.from({length:m+1},(_,j)=>(P[i+j+1]-P[i+j])/2),D=G.slice(1).map((x,j)=>Math.abs(x-G[j])),E=D.slice(1).map((x,j)=>Math.abs(x-D[j]));if(Math.max(...G)<=q+5&&E.every(x=>x>0&&x%q===0))exceptions.push([q,m,P[i]]);trials++;}}console.log({n:Q.length,best,peaks,trials,exceptions,records:records.slice(0,10),totalRecords:records.length});
```
