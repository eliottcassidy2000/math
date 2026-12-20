# Six residue classes exclude actual 68-gap runs through 2.23×10²⁰

[Gauss found the sharp admissible ceiling of 68](https://github.com/eliottcassidy2000/math/blob/35414d9291b568f4ca8dde12603a9a72eb558a69/research/gauss-gilbreath-full-cap-seven-odd-alphabet-ceiling-68.md) for the gap alphabet {2,6,10,14}. The 3,904 words at that ceiling compress to **six actual start classes**. Within each class, at least 59 offsets must be prime regardless of which word is read. Testing only these compulsory marks rules out 68 gaps for every prime start at most

```
223,092,870,000,000,000,000.
```

Thus the unconditional ceiling in this height range is at most **67**. This is not a claim that 67 occurs, nor a proof that 68 is impossible at all heights.

Put W=23·4,849,845=111,546,435 and write the start as 2(j+Wk)+1. The exact register is:

| j | Admissible words | Mandatory prime marks | Half-spans | k ≤ 10¹² surviving primes ≤59 | Last first-rejecting prime |
| ---: | ---: | ---: | --- | ---: | ---: |
| 17806181 | 832 | 59 | 298, 300 | 263005 | 151 |
| 17806185 | 832 | 59 | 294, 296 | 210283 | 151 |
| 42114350 | 288 | 60 | 316 | 344048 | 137 |
| 69431768 | 288 | 60 | 316 | 343778 | 131 |
| 93739953 | 832 | 59 | 296, 300 | 157204 | 113 |
| 93739955 | 832 | 59 | 294, 298 | 263185 | 151 |

There are no survivors after the last column. The method is the same distinction as the [marked reserve atlas entry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), and as the [cap-eleven signed height fence](https://github.com/eliottcassidy2000/math/commit/f97f53cda0f1960a43500545df013ce7ef1d7748): first preserve the required names, then charge the primes only to the names that actually matter. Here no composite-hole assumption or simultaneous prime conjecture is needed.

## Why the start classes are necessary

For actual primes exceeding 23, the small-prime wheel is fixed, not an unspecified choice of the missed classes. Gauss's four phase winners contain every 68-path on that wheel because the other phases have smaller maxima. Trace each predecessor one level down to preserve the actual start. An actual path must also be admissible at 29 through 67: every possible obstruction at a larger prime needs more than its 69 marks. The surviving paths give the named sets above. Small starts ≤23 were already excluded in Gauss's direct finite check. Starts on the six classes are all greater than 1009, so a mandatory mark divisible by one of the tested small primes is actually composite, not that prime itself.

## Exact integer replay

CRT lifting through 59 works on k, not on the large numbers. The accumulated period exceeds 10¹². At each step discarding any partial canonical residue above the bound is sound because all subsequent canonical lifts add nonnegative multiples of that period. Check survivors at the remaining primes. The program never represents the large start height as a floating-point integer; the only values used for arithmetic are exactly representable.

```js
const words=(()=>{
const M=4849845,P=[3,5,7,11,13,17,19],A=new Uint8Array(M);A.fill(1);
for(let p of P)for(let j=(p-1)/2;j<M;j+=p)A[j]=0;
const out=new Map(),D=new Int16Array(M),g=[1,3,5,7],other=[29,31,37,41,43,47,53,59,61,67];
for(const r of [3,8,14,19]){
 D.fill(-1);const E=[];
 for(let i=0,j=8,p=(8+r*M)%23;i<M;i++){
 if(A[j]&&p!==11){let b=-1;if(i>=7){b=Math.max(D[i-1],D[i-3],D[i-5],D[i-7]);}else{for(let h of g)if(i>=h)b=Math.max(b,D[i-h]);}D[i]=1+b;if(b===67)E.push(i);}
 if(++j===M)j=0;if(++p===23)p=0;
 }
 function bt(i,t){
 if(!D[i]){const w=t.slice().reverse().join(",");if(out.has(w))throw Error("duplicate normalized word");let x=0,p=[0];for(let h of t.slice().reverse())p.push(x+=h);
 if(other.some(b=>new Set(p.map(v=>v%b)).size===b))return;
 out.set(w,{start:i+8+r*M,p});return;}
 for(let h of g)if(i>=h&&D[i-h]===D[i]-1){t.push(h);bt(i-h,t);t.pop();}
 }
 for(let i of E)bt(i,[]);
}
if(out.size!==3904)throw Error(out.size);
return [...out.values()];
})();
const group={};for(const {start,p} of words)(group[start]??=[]).push(p);
const groups=Object.entries(group).map(([j,W])=>{
 const union=[...new Set(W.flat())].sort((a,b)=>a-b),I=union.filter(i=>W.every(p=>p.includes(i)));
 const spans=[...new Set(W.map(p=>p.at(-1)))].sort((a,b)=>a-b);
 return {j:+j,count:W.length,spans,I};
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
if(JSON.stringify(out)!=="[{\"j\":17806181,\"candidates\":263005,\"last\":151,\"survive\":[]},{\"j\":17806185,\"candidates\":210283,\"last\":151,\"survive\":[]},{\"j\":42114350,\"candidates\":344048,\"last\":137,\"survive\":[]},{\"j\":69431768,\"candidates\":343778,\"last\":131,\"survive\":[]},{\"j\":93739953,\"candidates\":157204,\"last\":113,\"survive\":[]},{\"j\":93739955,\"candidates\":263185,\"last\":151,\"survive\":[]}]")throw Error("mandatory sieve");
console.log(groups,out,String(2n*111546435n*10n**12n));
```
