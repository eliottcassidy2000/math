# The sharp late-sieve offset banks for hulls 756 and 776

The [nine-hull sieve](https://github.com/eliottcassidy2000/math/blob/e72219661c17f9a35b8b79341df77ebb15b507fe/research/gilbreath-all-nine-pareto-hulls-excluded-to-10e15.md) checks all required offsets through small primes. Keep that full first pass through 199, and restrict the second pass (primes 211–739) to a fixed selection of required offsets. Across positive starts up to 10^15:

| Hull | Starts surviving the full through-199 pass | Mandatory offsets | Minimum offsets in the second pass | Number of optimal banks |
| --: | --: | --: | --: | --: |
| 756 | 343 | 7 | 16 | 32 |
| 776 | 446 | 7 | 15 | 1 |
| Both | 789 tagged by hull | 11 | 19 common addresses | 4 |

A common optimum is `0,6,14,30,152,180,212,224,266,516,524,540,572,576,584,600,722,734,750`. At each hull, use only the entries that are actually required there. In particular one shared bank uses fewer than two separate banks (19 versus 31 addresses), but a shared bank restricted to the intersection of sites cannot work. Offset 266 is indispensable for 776 and is not required at 756. The individually mandatory offsets are in the replay.

For a survivor n, encode all allowed late witnesses n+t as a bit mask on the offset universe. A bank works exactly when it hits every survivor mask. Remove any superset of another mask, force every singleton, and branch on the elements of the first uncovered mask. A family of pairwise disjoint uncovered masks bounds the extra addresses needed from below. This verifies the optima and counts, not merely greedy coverage. The minimum survivor starts are 1810593527837 and 874063953857, so a late divisor can never be the site itself. The small-start exceptions to the first wheel were checked separately in the parent sieve. Nothing in the optimization removes any condition from the through-199 sieve or extends the finite prime exclusion.

Archive connections: [joint wheel hull guard frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/90078eca8ce4fea51d364dbfc26a3054ccae2bd9/research/gilbreath-high-modulus-disjoint-hull-guard-frontier.md) suggests optimizing the common budget without merging the two windows' evidence; [physical gap erasure](https://github.com/eliottcassidy2000/abstract-structures/blob/5cf1bc823ac581f63477aefd8b1759bef221b85c/research/gilbreath-fourgram-xor-banks-after-a-physical-gap-erasure.md) motivates keeping a single fixed bank rather than reselecting a witness for each seed; the [shared-root phase card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-shared-root-phase-rank.md) shows why common addresses should be tested jointly. Here the information operation is ordinary hitting, not XOR.

```js
const H=[[0,2,6,14,30,152,156,164,180,212,216,224,240,246,510,512,516,524,540,572,576,584,600,722,726,734,750,756],[0,2,6,14,30,152,156,164,180,212,216,224,240,266,510,512,516,524,540,572,576,584,600,722,726,734,750,776]];
const run=function(T,baseP=199,lastP=739){
const P=Array.from({length:lastP-1},(_,i)=>i+2).filter(x=>{for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true});
let C=[0],M=1;
for(const p of P.filter(x=>x<=31)){const S=new Set(T.map(t=>(p-t%p)%p)),G=[];for(const c of C)for(let j=0;j<p;j++){const x=c+M*j;if(!S.has(x%p))G.push(x);}M*=p;C=G;}
const P2=P.filter(p=>p>31&&p<=baseP);
const Q=P2.map(p=>{const z=M%p;let q=1;while(z*q%p!==1)q++;return [...new Set(T.map(t=>((p-t%p)%p)*q%p))].map(b=>b+p).concat(q)});
let out=[];
for(const c of C){const pts=P2.map((p,i)=>{const f=new Uint8Array(p),a=Q[i],shift=c%p*a[a.length-1]%p;for(let j=0;j<a.length-1;j++)f[(a[j]-shift)%p]=1;return f;});
const N=Math.floor((1e15-c)/M);for(let j=0;j<=N;j++){if(j===0&&c<=31)continue;let k=0;while(k<P2.length&&!pts[k][j%P2[k]])k++;if(k===P2.length)out.push(c+j*M);}
}
const late=P.filter(p=>p>baseP);
return out.map(n=>{const mask=T.reduce((z,t,i)=>late.some(p=>(n+t)%p===0)?z|(1<<i):z,0)>>>0;return [n,mask]});
};
const solve=function(A,n){
 const take=a=>Array.from({length:n},(_,i)=>i).filter(i=>a&(1<<i));
 const bits=x=>take(x).length;
 const V=[...new Set(A)].sort((a,b)=>bits(a)-bits(b)).filter((a,i,S)=>!S.slice(0,i).some(b=>(a&b)===b));
 const f=V.filter(a=>bits(a)===1).reduce((a,b)=>a|b,0);let best=(1<<n)-1, calls=0,count=0; const opt=new Set;
 function go(R,J){calls++;if(!R.length){const d=bits(J),e=bits(best);if(d<e){best=J;opt.clear();}if(d<=e)opt.add(J);return;}
 let k=0,u=0;for(const x of R)if(!(x&u)){k++;u|=x;}if(bits(J)+k>bits(best))return;
 const first=R[0];for(const i of take(first)){const m=1<<i;go(R.filter(x=>!(x&m)),J|m);}}
 go(V.filter(x=>!(x&f)),f);
 return {forced:take(f),size:bits(best),bank:take(best),count:opt.size,calls,edges:V.length};
};
const A=H.map(h=>run(h));
if(A.map(x=>x.length).join()!=='343,446'||A.flat().some(([,m])=>!m))throw Error('survivors');
if(A.map(B=>Math.min(...B.map(x=>x[0]))).join()!=='1810593527837,874063953857')throw Error('minimum');
const U=[...new Set(H.flat())].sort((a,b)=>a-b);
const B=A.map((x,k)=>x.map(([,z])=>H[k].reduce((a,t,i)=>a|((z>>i&1)<<U.indexOf(t)),0)));
const jobs=[...H.map((h,i)=>[h,A[i].map(z=>z[1])]),[U,B.flat()]];
const want=[[16,32,[0,6,30,152,524,584,734]],[15,1,[0,152,224,266,516,734,750]],[19,4,[0,6,30,152,224,266,516,524,584,734,750]]];
jobs.forEach(([t,M],j)=>{const a=solve(M,t.length);
 if(JSON.stringify([a.size,a.count,a.forced.map(i=>t[i])])!==JSON.stringify(want[j]))throw Error('hitting set');
 if(M.some(x=>!a.bank.some(i=>x&(1<<i))))throw Error('bank');
});
```
