# Actual cap-seven ceiling at most 65 through 2.23×10²⁰

For consecutive primes with gaps in {2,6,10,14}, no run of **66 gaps** starts at or below **223,092,870,000,000,000,000**. This drops the ceiling to **65** at this height. It does not supply a 65-gap witness or change [the all-height admissible maximum 68](https://github.com/eliottcassidy2000/math/blob/35414d9291b568f4ca8dde12603a9a72eb558a69/research/gauss-gilbreath-full-cap-seven-odd-alphabet-ceiling-68.md).

Use the [near-maximum predecessor rule](https://github.com/eliottcassidy2000/math/blob/29ddac402e4a8fb8f15823c0e5986ccb5a396beb/research/gilbreath-cap7-no-67-run-through-223e18.md): trace every predecessor of height at least d−1 when d edges are still needed, then stop at d=0. The phase maximum must be at least 66, which occurs in ten phases. Filtering primes up to 67 is sufficient for the 67-point words. The result is **23,592 actual-wheel admissible named paths**, on **34** start classes with at least **53** compulsory marks apiece. Via CRT through 59 there are **39,413,242** candidate indices k≤10^12; every one fails a mandatory mark at a prime ≤**269**. Thus the near-maximum exclusion does not assume every word comes from trimming a longer one. Small starts ≤23 are excluded in the original phase study.

## Replay

```js
const words=(()=>{
const M=4849845,P=[3,5,7,11,13,17,19],A=new Uint8Array(M);A.fill(1);
for(let p of P)for(let j=(p-1)/2;j<M;j+=p)A[j]=0;
const out=new Map(),D=new Int16Array(M),g=[1,3,5,7],other=[29,31,37,41,43,47,53,59,61,67];
for(const r of [1,3,5,8,10,12,14,17,19,21]){
 D.fill(-1);const E=[];
 for(let i=0,j=8,p=(8+r*M)%23;i<M;i++){
 if(A[j]&&p!==11){let b=-1;if(i>=7){b=Math.max(D[i-1],D[i-3],D[i-5],D[i-7]);}else{for(let h of g)if(i>=h)b=Math.max(b,D[i-h]);}D[i]=1+b;if(b>=65)E.push(i);}
 if(++j===M)j=0;if(++p===23)p=0;
 }
 function bt(i,t,d){
 if(!d){const w=(i+8+r*M)+":"+t.slice().reverse().join(",");let x=0,p=[0];for(let h of t.slice().reverse())p.push(x+=h);
 if(other.some(b=>new Set(p.map(v=>v%b)).size===b))return;
 out.set(w,{start:i+8+r*M,p});return;}
 for(let h of g)if(i>=h&&D[i-h]>=d-1){t.push(h);bt(i-h,t,d-1);t.pop();}
 }
 for(let i of E)bt(i,[],66);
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
if(words.length!==23592||groups.length!==34||Math.min(...groups.map(g=>g.I.length))!==53||out.reduce((s,v)=>s+v.candidates,0)!==39413242||Math.max(...out.map(v=>v.last))!==269||out.some(v=>v.survive.length))throw Error("66-gap sieve");
console.log(groups,out,String(2n*111546435n*10n**12n));
```

## One more step at a tenth of the height

At starts at most **22,309,287,000,000,000,000**, even **65 gaps** are excluded, so the actual ceiling is at most **64**. Trace 65 edges instead and include the additional eligible phases 7 and 15. The replay finds **45,636** named admissible paths on **54** classes with at least **46** compulsory marks. Among k≤10^11, **18,195,096** candidates survive the CRT through 59, and all fail at a prime ≤**251**.

To reproduce, in the replay above change the phase list to `[1,3,5,7,8,10,12,14,15,17,19,21]`, the end test to `b>=64`, the initial backward budget to `65`, and the CRT cutoff to `10**11`. The remaining code is unchanged, apart from the stated expected checks and displayed height.
