# A smaller exact certificate for the 54-site ternary tape

Fix the 54-site tape certified by [Hadamard](https://github.com/eliottcassidy2000/math/blob/fc3e5fb746363ec6db0430045b33dbe54a4ddb22/research/hadamard-gilbreath-ternary-54-all-relevant-primes-active.md). The minimum positive all-active drift for this particular tape is **5,150,074**. For that drift the smallest positive odd allowed start is **3,527,257,418,981**. The span is 545,907,848. These are exact wheel quantities, not claims about all labels or actual prime realization.

The local slope is forced at 3,5,7,11,13,17 by direct enumeration, to 44974 mod 255255. Check its first 21 positive representatives against the other primes through 53; the first success is 44974+20×255255. At that slope the local address counts in increasing prime order are 1,1,1,1,1,1,2,3,7,6,5,7,8,12,16. Their product is 13,547,520, but one can minimize the root with tables of only 3,360 and 4,032 entries: write each root as the CRT sum of residues at independent primes, split the summands into two banks, sort one bank, and for each entry of the other compare the least sum before wrap with the least sum after wrap. Include the odd-start CRT constraint.

```js
const a=Array.from("022121101001122121101022001022002121101001122121101002",Number);
const p=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53];
const A=p.map(q=>Array.from({length:q},(_,s)=>s?Array.from({length:q},(_,r)=>r)
 .filter(r=>a.every((x,i)=>(s*(r+i)+x)%q!==0)):[]));
if(!p.slice(0,6).every((q,i)=>A[i].flat().length===1&&A[i][44974%q].length===1))throw Error("base");
let s=44974;
while(!p.every((q,i)=>A[i][s%q].length))s+=255255;
if(s!==5150074)throw Error("minimum slope");
const P=[2n,...p.map(BigInt)], M=P.reduce((u,v)=>u*v,1n), S=BigInt(s);
const vals=P.map((q,i)=>{
 const h=M/q;let u=1n;while(h*u%q!==1n)u++;
 return (i===0?[1n]:A[i-1][Number(S%q)].map(r=>2n*S*BigInt(r)%q)).map(v=>v*h*u%M);
});
let L=[0n],R=[0n];
for(const v of vals.sort((a,b)=>b.length-a.length)){
 if(L.length<=R.length)L=L.flatMap(a=>v.map(x=>(a+x)%M));
 else R=R.flatMap(a=>v.map(x=>(a+x)%M));
}
R.sort((a,b)=>a<b?-1:a>b?1:0);
let best=M;
for(const a of L){
 let l=0,h=R.length;
 while(l<h){const j=(l+h)>>1;if(R[j]<M-a)l=j+1;else h=j;}
 for(const j of [0,l])if(j<R.length){const t=(a+R[j])%M;if(t<best)best=t;}
}
if(best!==3527257418981n||!P.every(q=>a.every((v,i)=>
 (best+2n*(S*BigInt(i)+BigInt(v)))%q!==0n)))throw Error("root");
```

This lowers the drift by more than eleven orders of magnitude compared with choosing the first available CRT residue at each prime independently. Minimizing drift (rather than the CRT representative formed from arbitrary local choices) is what shortens the prime search interval. The least root is optimized only after the least drift is fixed.
