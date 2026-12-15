# A bounded composite wheel for the span-498 mod-seven tent

The [smallest admissible mod-seven tent](https://github.com/eliottcassidy2000/math/blob/9e0ab2ee55f915ec01f957663cac877babf7e444/research/gilbreath-mod-seven-sharp-tent-three-scale-slopes.md) has 18 marked labels. Here is an explicit CRT progression requiring no blocker prime greater than **157**. Conversely **137 does not suffice** for any single CRT class using only unit-preserving blockers. The two certificates here put the least prime ceiling between **139 and 157**. The [later exact integer-weight certificate](https://github.com/eliottcassidy2000/math/blob/325e13eb8ae728d9b26f46172abe645a76da492e/research/gilbreath-mod-seven-span-498-exact-blocker-ceiling-151.md) gives a cover at 151 and excludes every cover through 149. The least ceiling is therefore **151**. This is the width-17 analogue of the [span-202 composite-wheel calculation](https://github.com/eliottcassidy2000/each-problem/blob/97c205206dac435e4fc1267f6f04253065a667f3/gilbreath/mod-five-span-202-exact-composite-wheel-and-ten-trillion-scan.md).

## One class covers all 232 unmarked even positions

Write the actual offset as \(2j\). The marked half-offsets are
\[
0,9,18,24,36,39,54,84,96,129,141,171,186,189,201,219,234,249.
\]
Fix an odd starting label \(N\). For any odd blocker prime \(p\), picking a half-offset residue \(a\) means \(N\equiv-2a\bmod p\). Its class must avoid every marked half-offset. The following classes cover every other half-offset between 0 and 249:

```
3:2 5:2 7:6 11:4 13:1 17:12 19:7 23:7 29:19 31:30 37:19 41:33 43:5 47:10 53:16 59:49 61:28 67:21 71:48 73:12 79:30 83:43 89:31 97:3 101:23 103:60 107:26 109:75 113:25 127:58 131:35 137:73 139:66 149:94 151:78 157:51
```

The CRT class is `18301296733744495392341190564719277405172647015682497862096211 (mod 35375166993717494840635767087951744212057570647889977422429870)`.
For \(N>157\), the covered labels are composite, and the odd offsets are automatically even. Every marked form is coprime to the common modulus at its chosen residue. At a prime not dividing the modulus, at most 18 forbidden start classes occur, fewer than that prime because all primes through 157 are in the modulus. Thus the marked linear forms form an admissible tuple. Dickson would give infinitely many consecutive-prime occurrences on this progression. No full tuple is proved here. Reflection of the tent sends each residue to \(249-a\bmod p\) and preserves both ceiling bounds.

## Lower certificate

There are exactly 72 initial wheels through 17, all enumerated in the replay. At least 71 unmarked half-offsets survive even the best of the initial wheels. For a fixed initial wheel and remaining prime ceiling, make a bipartite graph from unused primes to surviving positions whose residues the prime is allowed to cover. A matching of size \(\nu\) bounds the number of primes that can contribute distinct representatives. If an allowed residue class of prime \(p\) covers at most \(b_p\) surviving positions, the maximum possible additional coverage is at most \(\sum_p\max(0,b_p-1)\): assign each covered position to one chosen prime and keep one representative per used prime. This gives the upper bound \(\nu+\sum_p\max(0,b_p-1)\) on the total cover. At ceiling 113 every initial wheel fails this necessary test. Ceiling 127 is already too large for this root-level relaxation to decide. Branch next on the first remaining prime with a multihit allowed residue: either select its multihit class and remove the covered positions, or defer it to matching for at most one position. The latter loses no options because subsequent choices only shrink the residual set. Run the same matching bound at every node, retaining already deferred primes as one-hit matching vertices. All 26,611 nodes, including immediate prunes, terminate without a cover at ceiling 137. A failed small-blocker cover does not rule out actual primes whose unmarked composites have larger factors.

## Exact replay

```js
const out=(()=>{
const O=[0,9,18,24,36,39,54,84,96,129,141,171,186,189,201,219,234,249], U=Array.from({length:250},(_,i)=>i).filter(i=>!O.includes(i)); const prime=n=>n>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).every(d=>n%d);
const opts=p=>Array.from({length:p},(_,a)=>a).filter(a=>!O.some(x=>x%p===a)).map(a=>[a,U.filter(x=>x%p===a).reduce((m,x)=>m|1n<<BigInt(x),0n)]);
const M=U.reduce((m,x)=>m|1n<<BigInt(x),0n);
const pop=x=>{let j=0;while(x){x&=x-1n;j++;}return j};
const ps=Array.from({length:249},(_,i)=>i+2).filter(p=>p>2&&prime(p)); const banks=ps.map(opts);
let early=[{mask:M,cert:[]}], i=0;
for(;ps[i]<=17;i++){let p=ps[i];early=early.flatMap(({mask,cert})=>banks[i].map(([a,v])=>({mask:mask&~v,cert:[...cert,[p,a]]})));} 
const missing=x=>U.filter(j=>x>>BigInt(j)&1n);
const bound=(h,start,end)=>{
 let R=missing(h),slack=0;
 for(let i=start;i<end;i++)slack+=Math.max(0,Math.max(...banks[i].map(([a,v])=>pop(v&h)))-1);
 if(R.length>end-start+slack)return false;
 let mat=Array(end-start).fill(-1),cov=0;
 function aug(x,seen){for(let j=start;j<end;j++){let p=ps[j]; if(seen[j]||O.some(y=>x%p===y%p))continue;seen[j]=true;if(mat[j-start]<0||aug(mat[j-start],seen)){mat[j-start]=x;return true;}}return false;}
 for(let x of R)if(aug(x,[]))cov++;
 if(cov===R.length)return mat.flatMap((x,j)=>x<0?[]:[[ps[j+start],x%ps[j+start]]]);
 return cov+slack>=R.length;
};
let lower=0;
for(let j=i+1;j<=ps.length;j++){
 if(early.some(({mask})=>bound(mask,i,j))){lower=ps[j-1];break;}
}
const cert=[[3,2],[5,2],[7,6],[11,4],[13,1],[17,12],[19,7],[23,7],[29,19],[31,30],[37,19],[41,33],[43,5],[47,10],[53,16],[59,49],[61,28],[67,21],[71,48],[73,12],[79,30],[83,43],[89,31],[97,3],[101,23],[103,60],[107,26],[109,75],[113,25],[127,58],[131,35],[137,73],[139,66],[149,94],[151,78],[157,51]];
if(U.some(x=>!cert.some(([p,a])=>x%p===a))||O.some(x=>cert.some(([p,a])=>x%p===a)))throw Error("cover");
let S=1n,L=2n;for(const [p0,a0] of cert){
 const p=BigInt(p0),a=BigInt(a0);let j=0n;
 while((S+j*L+2n*a)%p!==0n)j++;
 S+=j*L;L*=p;
}
return {lower,early:early.length,leastUncovered:Math.min(...early.map(x=>pop(x.mask))),S:String(S),L:String(L)};
})();
if(out.lower!==127||out.early!==72||out.leastUncovered!==71||out.S!=="18301296733744495392341190564719277405172647015682497862096211"||out.L!=="35375166993717494840635767087951744212057570647889977422429870")throw Error(JSON.stringify(out));
```

## Exact lower-bound search through 137

```js
const O=[0,9,18,24,36,39,54,84,96,129,141,171,186,189,201,219,234,249], U=Array.from({length:250},(_,i)=>i).filter(i=>!O.includes(i)); const prime=n=>n>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).every(d=>n%d);
const opts=p=>Array.from({length:p},(_,a)=>a).filter(a=>!O.some(x=>x%p===a)).map(a=>[a,U.filter(x=>x%p===a).reduce((m,x)=>m|1n<<BigInt(x),0n)]);
const M=U.reduce((m,x)=>m|1n<<BigInt(x),0n);
const pop=x=>{let j=0;while(x){x&=x-1n;j++;}return j};
const ps=Array.from({length:249},(_,i)=>i+2).filter(p=>p>2&&prime(p)); const banks=ps.map(opts);
let early=[{mask:M,cert:[]}], i=0;
for(;ps[i]<=17;i++){let p=ps[i];early=early.flatMap(({mask,cert})=>banks[i].map(([a,v])=>({mask:mask&~v,cert:[...cert,[p,a]]})));} 
early.sort((a,b)=>pop(a.mask)-pop(b.mask));
const safe=U.reduce((a,x)=>(a[x]=ps.map((p,j)=>O.some(y=>x%p===y%p)?-1:j).filter(i=>i>=0),a),[]);
function solve(cap,max=1000000){
 const end=ps.findIndex(p=>p>cap), begin=i;
 let nodes=0, halted=false;
 function go(h,j,used,cert){
  if(++nodes>max){halted=true;return null;}
  if(!h)return cert;
  const n=pop(h); let slack=0,first=-1,options;
  for(let k=j;k<end;k++){
   let opt=[],best=0;
   for(let [a,v] of banks[k]){const z=v&h;if(!z||!(z&(z-1n)))continue;const b=pop(z);opt.push([a,z,b]);best=Math.max(best,b);}
   if(best>=2){slack+=best-1;if(first<0){first=k;options=opt;}}
  }
  if(n>end-begin-cert.length+slack)return null;
  const R=U.filter(x=>h>>BigInt(x)&1n);
  const mat=Array(end).fill(-1);let cov=0;
  function aug(x,seen){
   for(let k of safe[x]){if(k>=end)break;if(k<begin||seen[k]||used[k])continue;seen[k]=true;
    if(mat[k]<0||aug(mat[k],seen)){mat[k]=x;return true;}}
   return false;
  }
  for(let x of R)if(aug(x,[]))cov++;
  if(cov===n)return cert.map(([k,a])=>[ps[k],a]).concat(mat.flatMap((x,k)=>x<0?[]:[[ps[k],x%ps[k]]]));
  if(first<0||cov+slack<n)return null;
  options.sort((a,b)=>b[2]-a[2]);used[first]=true;
  for(let [a,v] of options){let w=go(h&~v,first+1,used,[...cert,[first,a]]);if(halted||w)return w;}
  used[first]=false;
  return go(h,first+1,used,cert);
 }
 for(const {mask,cert} of early){const ans=go(mask,begin,[],[]);if(ans)return {cap,nodes,ans:cert.concat(ans)};if(halted)break;}
 return {cap,nodes,halted};
}
const lower=solve(137,40000);
if(lower.nodes!==26611||lower.halted||lower.ans)throw Error(JSON.stringify(lower));
```
