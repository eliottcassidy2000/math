# When a pinned erasure bank can diagnose its singleton reply without repetition

Combine [Hardy's adaptive zero test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b4908b67a369ed8adc43594e0f89dfc10a7616be/notes/project11-ternary-overlap-adaptive-zero-test-and-witness-budget.md) with [Euler's particular 193-read barbell](https://github.com/eliottcassidy2000/math/blob/e6f9d0b127c50b89a28798ae38b71803f073a7a6/research/project11-pencil-nested-erasure-bank-same-27-links.md). That bank uses the fixed right cycle and splits left group 23 into two triangles. The test decides whether the 192 independent ternary digits are all zero in the presence of one wrong answer. Every query is a pair sum on one named graph line and uses different meetings.

With repetitions, this bank gives Hardy's 194-read optimum and retains all 27 right links on all transcripts. Without repetitions, **193 followed by one fresh read is possible in just four out of its 193 singleton branches**. Every other singleton branch needs two fresh replies, and two always suffice. Thus **195 is the exact worst-case without repetitions after this particular fixed initial bank**. This does not rule out a different 194-read nonrepeating adaptive tree with different early queries.

## One-error ambiguity becomes an exact covering problem

Let H have n+1 rows, every n independent, and let α be its check vector, which has no zero entries. Zero replies everywhere imply zero source. At least two nonzero replies imply nonzero source. For just one nonzero received value y at position e, the possible nonzero truths are indexed by f≠e: their true bank words satisfy
```
z_e=y, z_f=−α_e y/α_f, z_i=0 for i not in {e,f}.
```
They are all realized since these words lie in the image hyperplane. Zero source also remains possible. In all cases the lie has already been spent.

Represent a new linear probe as β applied to z. It detects candidate f exactly when β_e/α_e ≠ β_f/α_f. This check is independent of the unit scale y and of the chosen representative β (adding α shifts all ratios equally). Thus one fresh probe works precisely when the ratio at e occurs only once among the n+1 positions. Two fresh probes work iff their undetected candidate sets are disjoint. This also gives the exact adaptive criterion in a branch: follow the new zero answers, since a single new nonzero suffices to reject. All nonzero alternatives have the same response as the target until one such probe detects them.

On the pinned barbell there are 815 allowable sums outside the bank. The four singleton branches admitting one new probe correspond to the two port-incident triangle edges at each of group 23's two triangles. No right-link singleton branch admits one fresh probe. Every one of the other 189 branches has a verified pair of new probes. These conclusions include mixing on either named shore, not only the original selected right links.

## Complete replay of the locality and the two-probe check

Prefix with the arrays B, cycle, rim in [Gauss's explicit 27-link replay](https://github.com/eliottcassidy2000/math/blob/ec026bc4c8c50d683a0e8b1c03b01daaab26c995/research/project11-pencil-288-sums-exactly-27-right-shore-links.md#replay-of-marked-ports-and-four-local-banks). Index the local digits with the incoming meeting first and the outgoing meeting second when distinct, then the other meetings in their recorded B order. Indices below follow that convention.

```js
const n=192, ff=x=>((x%3)+3)%3, V=[],L={};
for(let j=0;j<27;j++){
 const g=cycle[j],s=rim[(j+26)%27],t=rim[j],a=[s,...(s===t?[]:[t]),...B[g].filter(v=>v!==s&&v!==t)];
 L[g]={idx:V.length,a,p:s===t?1:2};
 for(let k=0;k<2*a.length;k++)V.push([g,a[k>>1]]);
}
const E=[];
for(let j=0;j<27;j++){
 const g=cycle[j],h=cycle[(j+1)%27],{idx,a,p}=L[g];
 E.push([idx+p,L[h].idx]);
 const w=a.length===3?(p===1?[0,4,2,5,3,1]:[0,4,3,1,5,2]):(p===1?[0,2,5,6,3,7,4,1]:[0,3,5,7,4,6,1,2]);
 const K=g===23?[[0,2],[0,4],[2,4],[1,3],[1,5],[3,5]]:w.slice(1).map((v,i)=>[w[i],v]);
 for(const [u,v] of K)E.push([idx+u,idx+v]);
}
const used=new Set(E.map(([a,b])=>[Math.min(a,b),Math.max(a,b)].join()));
if(V.length!==n||E.length!==n+1||used.size!==n+1)throw Error("bank size");
const A=E.slice(0,n).map(([a,b],i)=>{let v=new Uint8Array(2*n);v[a]=v[b]=v[n+i]=1;return v;});
for(let i=0;i<n;i++){
 let j=A.findIndex((r,j)=>j>=i&&r[i]);if(j<0)throw Error("rank");
 [A[i],A[j]]=[A[j],A[i]];
 if(A[i][i]===2)for(let k=i;k<2*n;k++)A[i][k]=2*A[i][k]%3;
 for(let j=0;j<n;j++)if(j!==i&&A[j][i]){let t=A[j][i];for(let k=i;k<2*n;k++)A[j][k]=ff(A[j][k]-t*A[i][k]);}
}
const [ea,eb]=E[n],alpha=Array.from({length:n+1},(_,i)=>i===n?1:ff(-A[ea][n+i]-A[eb][n+i]));
if(alpha.some(x=>!x))throw Error("not an erasure bank");
const Q=[];
for(let u=0;u<n;u++)for(let v=u+1;v<n;v++){
 const [g,r]=V[u],[h,s]=V[v];
 if((g===h)===(r===s)||used.has([u,v].join()))continue;
 const beta=Array.from({length:n+1},(_,i)=>i===n?0:ff((A[u][n+i]+A[v][n+i])*alpha[i]));
 const masks=[0n,0n,0n];beta.forEach((b,i)=>masks[b]|=1n<<BigInt(i));
 Q.push({u,v,beta,masks});
}
let one=[],two=0;
for(let e=0;e<=n;e++){
 const q=new Map;
 for(const x of Q){
   const m=x.masks[x.beta[e]]^(1n<<BigInt(e));
   if(!q.has(m))q.set(m,[x.u,x.v]);
 }
 if(q.has(0n))one.push(e);
 else{
   const K=[...q.keys()];
   if(!K.some((x,i)=>K.slice(i+1).some(y=>!(x&y))))throw Error(["two",e]);
   two++;
 }
}
if(Q.length!==815||one.join()!=="93,94,96,97"||two!==189)throw Error("census");
console.log({freshSums:Q.length,one,two});
```
Nothing here changes the overlap equations or constructs a cross-prime lift. This prices a noisy decision after a supplied, marked sequence of observations.
