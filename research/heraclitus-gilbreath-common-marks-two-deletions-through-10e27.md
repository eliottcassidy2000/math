# All 38 common-mark vectors fail with two deletions through 10^27

The [one-deletion replay](https://github.com/eliottcassidy2000/abstract-structures/blob/be97c3b22b934517aa80f395e5af0f68bcfb9212/abstract-concepts/gilbreath-five-block-common-marks-one-deletion.md) proves two distinct failures per start through 10^36. For its same 38 common-mark vectors, this verifies **three distinct failures per start through 10^27**, even if the two dropped marks are chosen after seeing the start. All 82 named placements are covered because the same common marks are present in every member of a group. The test uses no hole guard assumption. It does not extend the two-deletion statement to 10^36.

At a prime digit we keep the *set* of hit mark IDs if its size is at most two, or the absorbing state overflow. Merge is set union truncated at three, so it is associative and never charges two divisors of the same mark twice. Encode a pair in two base-256 slots sorted by mark ID. Each combined prime restriction enumerates exactly those least CRT representatives whose union has not overflowed. Propagate each survivor over its remaining progression, merging prime hits on a flat array. This proposed next test checks actual divisors of named marked integers in the stated finite range; it says nothing about other placements or Gilbreath itself.

The bounded scan covers 199,500,930 start/progression pairs prior to the final sieve. Primes through 251 suffice for every group. For starts larger than 2000 these small divisors are proper, since all offsets are nonnegative. The 1..2000 direct check accepts only proper divisors or the marked value 1 (which is nonprime).

## Exact replay

Take the `X,input` arrays from the [pinned one-deletion replay](https://github.com/eliottcassidy2000/abstract-structures/blob/be97c3b22b934517aa80f395e5af0f68bcfb9212/abstract-concepts/gilbreath-five-block-common-marks-one-deletion.md), then append this code. The merge was also tested against literal set union on all size-at-most-two subsets of a twelve-ID bank.
```js
const B=10n**27n, P=Array.from({length:250},(_,i)=>i+2).filter(p=>{for(let i=2;i*i<=p;i++)if(p%i===0)return false;return true;});
function f(a,b){if(!b||a===b)return a;if(!a)return b;if(a<0||b<0)return -1;let i=a&255,j=a>>>8,x=b&255,y=b>>>8;if(!j&&!y)return i<x?i+256*x:x+256*i;if(j&&y)return -1;if(j)return x===i||x===j?a:-1;return i===x||i===y?b:-1;}
function check(Y0){
let Y=[...Y0].sort((a,b)=>a-b), n=Y.length;
let A=P.map(p=>{let bad=new Int32Array(p);Y.forEach((x,i)=>{let z=(p-x%p)%p;bad[z]=f(bad[z],i+1);});let dig=Array.from({length:p},(_,i)=>i).filter(i=>bad[i]>=0),w=dig.reduce((s,i)=>s+(bad[i]===0?1:bad[i]<256?.1:.005),0)/p;return{p,P:BigInt(p),bad,dig,w};}).sort((a,b)=>a.w-b.w||a.p-b.p);
let M=1n,k=0;while(B/M>4000n)M*=A[k++].P;
let count=0,remain=[];
for(let i=k;i<A.length;i++){let v=A[i],b=Number(M%v.P);v.inv=1;while(b*v.inv%v.p!==1)v.inv++;}
function scan(s,id){const N=1+Number((B-s)/M),L=new Int32Array(N);let left=N;count+=N;if(id)L.fill(id);
for(let i=k;i<A.length;i++){
 const {p,P,bad,inv}=A[i],a=Number(s%P);
 for(let t=0;t<p;t++)if(bad[t])for(let j=(t-a+p)*inv%p;j<N;j+=p)if(L[j]>=0){L[j]=f(L[j],bad[t]);if(L[j]<0&&!--left)return;}
}
for(let j=0;j<N;j++)if(L[j]>=0){let z=s+M*BigInt(j);if(z>2000n)remain.push([String(z),[Y[(L[j]&255)-1]??null,Y[(L[j]>>>8)-1]??null]]);}
}
let mods=[1n];for(let i=0;i<k;i++){let v=A[i],b=Number(mods[i]%v.P);v.inv=1;while(b*v.inv%v.p!==1)v.inv++;mods.push(mods[i]*v.P);}
function dfs(i,s,id){if(s>B)return;if(i===k){scan(s,id);return;}let v=A[i],a=Number(s%v.P);for(let r of v.dig){let next=f(id,v.bad[r]);if(next>=0)dfs(i+1,s+mods[i]*BigInt((r-a+v.p)*v.inv%v.p),next);}}
dfs(0,0n,0);
for(let j=1;j<=2000;j++){let D=Y.filter(y=>{let z=j+y;return z<=1||P.some(p=>p<z&&z%p===0);});if(D.length<=2)remain.push([String(j),D]);}
return {count,remain};}
const g=new Map;
for(const [w,h] of input){
 const T=w.flatMap((j,i)=>X[j].map(x=>h[i]+x));
 const prev=g.get(String(h));
 if(!prev)g.set(String(h),new Set(T));
 else{const q=new Set(T);for(const x of prev)if(!q.has(x))prev.delete(x);}
}
const out=[...g.values()].map(check);
if(out.length!==38||out.some(x=>x.remain.length)||out.reduce((s,x)=>s+x.count,0)!==199500930)throw Error("census");
```
