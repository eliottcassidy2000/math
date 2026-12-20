# Six-class fence extended to 67 gaps: actual cap-seven ceiling at most 66

Extend the [68-gap fence](https://github.com/eliottcassidy2000/math/blob/5ecb5f70b6b26f0105dd3775693ba3566a4f0aa1/research/gilbreath-cap7-no-68-run-through-223e18.md) for gaps {2,6,10,14}. No actual consecutive-prime run of **67 gaps** starts at a prime at most **223,092,870,000,000,000,000**. Thus actual ceiling at most **66** through this height, with the all-height admissible ceiling still 68.

The [Gauss phase maxima](https://github.com/eliottcassidy2000/math/blob/35414d9291b568f4ca8dde12603a9a72eb558a69/research/gauss-gilbreath-full-cap-seven-odd-alphabet-ceiling-68.md) leave eight phases with peak at least 67. Trace each end of height at least 67, but for d edges still needed include every predecessor of height at least d−1. At d=0 stop irrespective of the longest-path height there. Restricting to longest paths would miss possible 67 paths in the peak-68 phases. Full admissibility of the 68 marks is checked through prime 67. That yields 6,832 named paths in 18 actual start classes. The group intersections have 57–63 compulsory prime marks.

Represent prime starts as 2(j+111546435k)+1. Monotone CRT lifting through 59 gives 8,927,360 candidate indices k≤10^12 across the 18 classes. A prime ≤191 divides a compulsory mark at each index. The first six residue anchors from the earlier maximal fence are not presumed sufficient. Small starts ≤23 were already excluded by Gauss's finite check; the 18 remaining representative starts all exceed the guard primes. Larger starts are never encoded as floating-point integers; the replay stores only small wheel residues and exact k values. The argument tests named prime marks only, not any unproved assumption on adjacency.

```js
const words=(()=>{
const M=4849845,P=[3,5,7,11,13,17,19],A=new Uint8Array(M);A.fill(1);
for(let p of P)for(let j=(p-1)/2;j<M;j+=p)A[j]=0;
const out=new Map(),D=new Int16Array(M),g=[1,3,5,7],other=[29,31,37,41,43,47,53,59,61,67];
for(const r of [3,5,8,10,12,14,17,19]){
 D.fill(-1);const E=[];
 for(let i=0,j=8,p=(8+r*M)%23;i<M;i++){
 if(A[j]&&p!==11){let b=-1;if(i>=7){b=Math.max(D[i-1],D[i-3],D[i-5],D[i-7]);}else{for(let h of g)if(i>=h)b=Math.max(b,D[i-h]);}D[i]=1+b;if(b>=66)E.push(i);}
 if(++j===M)j=0;if(++p===23)p=0;
 }
 function bt(i,t,d){
 if(!d){const w=(i+8+r*M)+":"+t.slice().reverse().join(",");let x=0,p=[0];for(let h of t.slice().reverse())p.push(x+=h);
 if(other.some(b=>new Set(p.map(v=>v%b)).size===b))return;
 out.set(w,{start:i+8+r*M,p});return;}
 for(let h of g)if(i>=h&&D[i-h]>=d-1){t.push(h);bt(i-h,t,d-1);t.pop();}
 }
 for(let i of E)bt(i,[],67);
}

return [...out.values()];
})();
const group={};for(const {start,p} of words)(group[start]??=[]).push(p);
const groups=Object.entries(group).map(([j,W])=>{const x=new Set(W[0]);for(const p of W){const z=new Set(p);for(const i of x)if(!z.has(i))x.delete(i);}
 return {j:+j,count:W.length,I:[...x],spans:[...new Set(W.map(p=>p.at(-1)))].sort((a,b)=>a-b)};
});
function sieveAnchors(G,lim){
 const W=4849845*23;
 const primes=[];for(let p=29;p<=1009;p+=2){if(p%3===0||p%5===0)continue;let ok=true;for(let d=7;d*d<=p;d+=2)if(p%d===0){ok=false;break;}if(ok)primes.push(p);}
 const wheel=primes.filter(p=>p<=59),tail=primes.filter(p=>p>59),res=[];
 for(let {j,I} of G){
  const A=new Map(primes.map(p=>{
    let R=new Uint8Array(p).fill(1);for(let k=0;k<p;k++){
    let v=(j+(W%p)*k)%p;if(I.some(i=>(2*(v+i)+1)%p===0))R[k]=0;}
    return [p,R];
  }));
  let X=[0],M=1;
  for(const p of wheel){
   const Z=[],a=A.get(p), h=M%p;let step=new Float64Array(p);for(let i=0;i<p;i++)step[i]=M*i;
   for(const x of X){let u=x%p;for(let i=0;i<p&&x+step[i]<=lim;i++){if(a[u])Z.push(x+step[i]);u+=h;if(u>=p)u-=p;}}
   X=Z;M*=p;
  }
  if(M<=lim)throw Error("need one period");
  const failed={},survive=[];for(const x of X){
    let q=tail.find(p=>!A.get(p)[x%p]);if(q)failed[q]=(failed[q]||0)+1;else survive.push(x);
  }
  res.push({j,candidates:X.length,last:Math.max(...Object.keys(failed).map(Number)),survive});
 }
 return res;
}
const out=sieveAnchors(groups,10**12);
if(words.length!==6832||groups.length!==18||out.reduce((s,v)=>s+v.candidates,0)!==8927360||Math.max(...out.map(v=>v.last))!==191||out.some(v=>v.survive.length))throw Error("near-extremal sieve");
console.log(groups,out,String(2n*111546435n*10n**12n));
```
