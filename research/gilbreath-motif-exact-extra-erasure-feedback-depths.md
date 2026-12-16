# Extra exact feedback budgets for the 64 unmarked-count motifs

Use the same [64 Gilbreath motifs and distinct-prime decoder](https://github.com/eliottcassidy2000/math/blob/9ec64db329132f3cd4c03f494d32d92e0bff9173/research/gilbreath-motif-mixed-fault-feedback-without-trusted-count.md). There is no trusted mark count. An erasure is located and consumes the prime; a wrong answer is unlocated. Additional exact rows are:

| Wrong | Erased | Minimum depth | Minimum prime cap at that depth |
|---:|---:|---:|---:|
|0|0|3|23|
|1|0|5|47|
|0|3|6|53|
|0|4|7|71|

In particular, the erasure depth for 0 through 4 erased queries is precisely r+3, but the least allowable prime grows 23,31,43,53,71. This distinguishes an extra physical measurement from an extra possible reply error. A first query at 19 works in the no-fault case at cap 23, and 41 works for each of the other three displayed rows at its least cap.

The replay reuses the exact state recursion: each possible number of lies spent has a separate candidate mask, and a located erasure only consumes the prime. For global depth exclusions we include thirteen primes above 206, which all measure count but are physically distinct. This is more duplicate-partition stock than any of the tested depths, so no larger prime can improve the excluded depth. At the finite cap test we use the preceding prime. This is a codebook statement, not an arithmetic prime-packet theorem.

```js

const E=[[0,3,8,18,29,32,53],[0,6,14,27,41,47,71]],D=[[60,63],[72,75]],ph=[0,3],P=[];
for(let q=2;q<=277;q++)if(P.every(p=>q%p))P.push(q);
const mod=(a,p)=>(a%p+p)%p;
const clash=([a,h],[b,k])=>k-h<D[a][b];
const shape=X=>[...new Set(X.flatMap(([a,h])=>E[a].map(i=>i+h)))].sort((a,b)=>a-b);
const adm=S=>P.filter(p=>p>5&&p<=S.length).every(q=>new Set(S.map(x=>x%q)).size<q);
function extend(R){
 let T=[];for(const [X,S] of R){
   const hmax=Math.max(...X.map(([a,h])=>h+Math.max(...D[a])));
   for(let a=0;a<2;a++)for(let h=X.at(-1)[1]+1;h<hmax;h++)
    if(!mod(h-ph[a]+ph[X[0][0]],15)&&X.some(z=>clash(z,[a,h]))){
     const Y=[...X,[a,h]],U=shape(Y);if(adm(U))T.push([Y,U]);
    }
 }return T;
}
let R=[[[[0,0]],E[0]],[[[1,0]],E[1]]],C=[R];while(R.length&&C.length<12){R=extend(R);C.push(R);}

const X=C.slice(0,5).flat(),w=Math.max(...X.map(([,S])=>S.at(-1)));
const J=P.filter(p=>p>5&&p<=277),A=X.map(([,S])=>[S.length,...J.map(p=>new Set(S.map(h=>h%p)).size)]);

const count=x=>{let c=0;for(;x;x&=x-1n)c++;return c;};
function adapt(cap,D, trusted=-1, e=2, e0=0){
const H=[], primes=[], Sig=[], a=[];
J.forEach((p,k)=>{if(p>cap)return;const C=new Map();const val=A.map(r=>r[k+1]);val.forEach((r,i)=>C.set(r,(C.get(r)??0n)|(1n<<BigInt(i))));primes.push(p);H.push([...C.values()]);a.push(val);});
const F=(1n<<BigInt(H.length))-1n,ALL=(1n<<BigInt(A.length))-1n;
const L=H.map((_,i)=>1n<<BigInt(i));
const ids=A.map((_,i)=>1n<<BigInt(i)), I=new Map(ids.map((v,i)=>[v,i]));
const dif=A.map((_,i)=>A.map((_,j)=>a.reduce((s,c,k)=>s|(c[i]!==c[j]?L[k]:0n),0n)));
const bad=new Set;let states=0,hit=0;
function go(U,V,W,R,d,er){
 let T=U|V|W;if(!(T&(T-1n)))return 1;
 if(!d)return 0;

 const key=[U,V,W,R,d,er].join();if(bad.has(key)){hit++;return 0;}
 states++;
 let pairs=[],S=T;
 while(S){const b=S&-S;S^=b;const i=I.get(b),q=(U&b)?e:(V&b)?e-1:e-2;pairs.push([i,q]);}
 let must=0n;
 for(let i=1;i<pairs.length;i++)for(let j=0;j<i;j++){
  const [x,p]=pairs[i], [y,q]=pairs[j],need=p+q+1+er,D=dif[x][y]&R;
  let n=count(D);if(Math.min(n,d)<need){bad.add(key);return 0;}
  if(n===need&&d===need)must|=D;
 }
 let opts=[];
 for(let k=0;k<H.length;k++)if(R&L[k]&&(!must||must&L[k])){
  let m=new Set(),next=[],max=0;
  for(const b of [...H[k],0n]){const z=b&T;if(m.has(z))continue;m.add(z);
   let X=U&b,Y=e?((V&b)|(U&~b)):0n,Z=e>1?((W&b)|(V&~b)):0n;
   if(X===U&&Y===V&&Z===W){next=null;break}
   if(((X|Y|Z)&((X|Y|Z)-1n))===0n)continue;
   const s=count(X)*(d*d+d+2)+count(Y)*(2*d+1)+count(Z);
   next.push([X,Y,Z,s]);max=Math.max(max,s);
  }
  if(next)opts.push([max,k,next]);
 }
 opts.sort((a,b)=>a[0]-b[0]);
 for(const [_,k,N] of opts){
  N.sort((a,b)=>b[3]-a[3]);let ok=true;for(const [X,Y,Z] of N)if(!go(X,Y,Z,R^L[k],d-1,er)){ok=false;break;}
  if(ok&&(!er||go(U,V,W,R^L[k],d-1,er-1))){if(d===D)hit=primes[k];return 1;}
 }
 bad.add(key);return 0;
}
const T=trusted<0?ALL:A.reduce((w,row,i)=>row[0]===trusted?w|ids[i]:w,0n);
return {cap,D,trusted,result:go(T,0n,0n,F,D,e0),states,bad:bad.size,hit};
}


for(const [e,r,d,p,q,root] of [[0,0,3,23,19,19],[1,0,5,47,43,41],
 [0,3,6,53,47,41],[0,4,7,71,67,41]]){
 const PASS=adapt(p,d,-1,e,r), CAP=adapt(q,d,-1,e,r), DEPTH=adapt(277,d-1,-1,e,r);
 if(!PASS.result||PASS.hit!==root||CAP.result||DEPTH.result)throw Error([e,r]);
}
```
