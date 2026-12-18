# Removing guard prime 11 erases the span-65 orientation gap

For the [tied span-65 pair at ordinary separation 150](https://github.com/eliottcassidy2000/math/blob/74afbf6d719578a4dc3d292eddf58834b645c9fd/research/hardy-gilbreath-span65-minimum-spacing-guard-prime-cutoff.md), here are the exact largest-prime cutoffs for a single CRT origin forcing every intervening site composite while not excluding any of the sixteen marked sites.

| Guard policy | Apex 7 first | Apex 1 first |
|---|---:|---:|
| All legal residues | 79 | 73 |
| Exclude the shared residue mod 11 | 83 | 79 |
| Do not count 11 as a guard | 89 | 89 |

The residue coordinates here are half-offset classes r, with start n≡−2r mod p. The legal classes at 11 are {5,6} and {1,4,6,7}; their only common class is 6, equivalently n≡10 mod 11. Thus **every minimum-cap cover in either orientation uses exactly that shared class**. Changing the class costs one prime rung in each orientation. Removing 11 entirely costs two rungs in the first order and three in the second, and makes their sharp cutoffs equal.

This is a different observation from [the universal covariance veto at prime 11](https://github.com/eliottcassidy2000/math/blob/052633395137719d9b15a5d4b454ef769f5b0527/research/gilbreath-span65-prime-veto-and-extreme-correlation.md): here 11 acts in a deterministic composite-cover optimization at one fixed spacing, not in an average of marked-site weights. A guard certificate gives an admissible progression, not a prime realization.

## Exact replay

Restrict the set of legal classes at prime 11 in the preceding exact-cover program; all other classes remain available. For these shapes the forced preliminary classes are unchanged when 11 is removed: it was not a unique legal class in either order. An exhaustive branch either picks an uncovered site and tries every feasible class that covers it, or picks a prime and branches on its residual classes. Omitting a prime cannot improve coverage compared with using any available class. The four printed witnesses are verified against every mark and unmarked site.

```js

const A=[0,2,15,18,29,32,54,65],B=[0,2,14,20,27,33,54,65];
const P=Array.from({length:400},(_,i)=>i+2).filter(n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;});
function setup(a,b){
const D=[...a,...b.map(x=>x+75)],E=Array.from({length:141},(_,x)=>x).filter(x=>(x<=65||x>=75)&&!D.includes(x));
const allow=p=>Array.from({length:p},(_,i)=>i).filter(r=>D.every(x=>x%p!==r));
let W=E.filter(x=>!P.some(p=>p>2&&p<17&&allow(p).length===1&&x%p===allow(p)[0]));
let bank=P.filter(p=>p>2).map(p=>[p,allow(p).map(r=>[r,W.reduce((u,x,i)=>x%p===r?u|1n<<BigInt(i):u,0n)]).filter(pair=>pair[1])]);
const pc=new Uint8Array(65536);for(let i=1;i<65536;i++)pc[i]=pc[i>>1]+(i&1);const size=x=>pc[Number(x&65535n)]+pc[Number(x>>16n&65535n)]+pc[Number(x>>32n&65535n)]+pc[Number(x>>48n)];
return {D,W,bank,size};
}
function cover(order,limit,cap,mode='all'){
const {W,bank,size}=setup(order?B:A,order?A:B);
const arr=bank.map(([p,l])=>[p,p!==11?l: mode==='drop'?[]:l.filter(([r])=>mode==='all'||(mode==='compatible'?r===6:r!==6))]).filter(([p,l])=>p<=limit&&l.length).map(([p,l])=>[p,l.sort((a,b)=>size(b[1])-size(a[1]))]);
if(arr.length>30)throw Error("limit");
const all=(1n<<BigInt(W.length))-1n, reg=arr.map(([p,l],i)=>l.map(([r,v])=>({p,r,v,i})));
const hits=W.map((_,k)=>reg.flat().filter(o=>o.v&(1n<<BigInt(k))));
const path=[], memo=new Set();let nodes=0,halt=false;
function dfs(m,bits,n){
 if(!m)return true;if(++nodes>cap){halt=true;return false;}
 let capacity=0, live=0n, cv=[];
 for(let i=0;i<arr.length;i++)if(bits>>i&1){let mx=0;for(const o of reg[i]){const t=o.v&m;if(!t)continue;live|=t;mx=Math.max(mx,size(t));}cv[i]=mx;capacity+=mx;}
 if(capacity<n||live!==m)return false;
 const key=m<<30n|BigInt(bits);if(memo.has(key))return false;
 let opts=null,bestScore=Infinity;
 for(let i=0;i<arr.length;i++)if(bits>>i&1){if(!cv[i])return dfs(m,bits^(1<<i),n);const seen=new Set();const os=reg[i].filter(x=>{let a=x.v&m;if(!a||size(a)<cv[i]-(capacity-n)||seen.has(a))return false;seen.add(a);return true;});if(os.length<bestScore){opts=os;bestScore=os.length;}}
 for(let k=0;k<W.length;k++)if(m>>BigInt(k)&1n){
   const o=hits[k].filter(x=>(bits>>x.i&1)&&size(x.v&m)>=cv[x.i]-(capacity-n));
   if(o.length<bestScore){bestScore=o.length;opts=o;if(bestScore<=1)break;}
 }
 opts.sort((a,b)=>size(b.v&m)-size(a.v&m));
 for(const o of opts){const u=o.v&m;path.push([o.p,o.r]);if(dfs(m^u,bits^(1<<o.i),n-size(u)))return true;path.pop();if(halt)return false;}
 memo.add(key);return false;
}
const ok=dfs(all,(1<<arr.length)-1,W.length);
const fixed=bank.filter(([p,l])=>p<17&&!l.length).map(([p])=>[p,Array.from({length:p},(_,i)=>i).find(r=>setup(order?B:A,order?A:B).D.every(x=>x%p!==r))]).filter(x=>x[1]!=null);
return {order,limit,ok,nodes,halt,path:ok?[...fixed,...path]:null};
}

const ruledOut=[[0,79,"incompatible",828],[1,73,"incompatible",2417],[0,83,"drop",187],[1,83,"drop",9397]];
for(const [o,L,m,N] of ruledOut){const z=cover(o,L,350000,m);if(z.ok||z.halt||z.nodes!==N)throw Error(JSON.stringify(z));}
const witnesses=[[0,"incompatible",83,[[3,1],[5,1],[7,6],[11,5],[13,9],[17,8],[19,4],[31,14],[23,13],[37,24],[73,47],[79,44],[71,63],[47,3],[43,12],[67,17],[61,53],[29,1],[53,4],[41,37],[59,33],[83,39]]],[0,"drop",89,[[3,1],[5,1],[7,6],[13,9],[17,8],[19,5],[23,7],[67,47],[89,3],[53,31],[59,17],[73,50],[31,14],[37,23],[43,12],[61,44],[71,57],[29,4],[41,39],[79,38],[47,16],[83,78]]],[1,"incompatible",79,[[3,1],[5,1],[7,1],[11,7],[13,5],[17,12],[19,4],[23,7],[79,59],[29,9],[61,47],[31,17],[43,3],[37,13],[53,45],[59,1],[67,35],[73,32],[41,39],[47,29],[71,24]]],[1,"drop",89,[[3,1],[5,1],[7,1],[13,5],[17,12],[19,5],[23,9],[43,17],[41,5],[31,22],[29,1],[79,23],[73,35],[61,3],[37,21],[89,48],[53,45],[47,42],[67,38],[71,39],[59,5],[83,47]]]];
for(const [o,m,L,T] of witnesses){
 const {D}=setup(o?B:A,o?A:B);
 const E=Array.from({length:141},(_,x)=>x).filter(x=>(x<=65||x>=75)&&!D.includes(x));
 if(new Set(T.map(x=>x[0])).size!==T.length||Math.max(...T.map(x=>x[0]))!==L||
    T.some(([p,r])=>!P.includes(p)||r<0||r>=p||p===11&&(m==="drop"||r===6))||
    D.some(x=>T.some(([p,r])=>x%p===r))||
    E.some(x=>!T.some(([p,r])=>x%p===r)))throw Error("guard witness");
}
```
