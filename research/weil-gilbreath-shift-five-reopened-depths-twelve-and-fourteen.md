# Shift five reopens at depths 12 and 14, but not 13

The [corrected double-seam result](https://github.com/eliottcassidy2000/math/blob/81411756328ebc28eafb08341d11621058fc508c/research/gilbreath-row-zero-cold-shift-five-double-seam-cutoff.md) withdraws the cap-free claim that counts above depth five vanish. Here are explicit admissible obstructions to that conclusion, and a genuine hole at depth 13. We count row zero, use half-gaps of consecutive odd primes, mark columns 0 and 5, and call a value hot when it exceeds one. A word's span is twice the sum of its half-gaps.

At **depth 12**, the exact minimum admissible span is **120** and there are four minimizing words, all with first-hot heights (2,3):
```
1 2 3 3 6 1 2 3 4 3 2 4 5 4 2 3 1 11
1 2 3 3 6 1 2 3 4 3 2 4 5 6 3 1 2 9
1 2 3 3 6 1 2 3 4 5 4 2 3 4 2 3 1 11
1 2 3 3 6 1 2 3 4 5 4 2 3 6 3 1 2 9
```
At **depth 14**, the exact minimum admissible span is **140**, with one minimizing word, hitting (2,2):
```
1 2 3 3 6 1 2 3 4 6 3 2 3 7 2 12 4 2 3 1
```
Its two left boundaries, including row zero, are
```
1 1 0 1 1 0 0 1 1 1 1 0 0 0 2
1 1 0 0 1 0 0 0 0 0 1 1 0 0 2
```
For the first depth-12 word an allowed start is 2584061 mod 9699690; for the depth-14 word one is 19751 mod 9699690. Both moduli include all primes that can be exhausted by their tuple sizes. For each omitted even offset, append a congruence at a different prime larger than the span, forcing that interloper composite without hitting a required offset. All odd offsets already give even interlopers. CRT then gives one simultaneous guarded progression for each word; that supplies an admissible instance of Dickson's conjecture, not an unconditional prime realization.

At **depth 13**, every cap-free prefix of fourteen half-gaps fails, already on the 3–5–7–11–13 wheel. The left mark would have to be hot at that last step; the right mark can see only through depth eight and must still be binary. This necessary test rules out actual starts above 13. Direct small starts 3, 5, 7, 11, 13 have no common first hit at 13. The hole does not imply extinction at any later depth: the depth-14 word traverses depth 13 with both marks still cold.

## Exact enumeration

When appending a half-gap x, start a right-boundary list with x and successively append the absolute difference of its last entry from the corresponding entry of the previous list. Its final entry is the next left-wall value. Maintain this list separately for each of the two marked cones; each one starts when its input address is reached. Enforce binary at every prior depth and hot at the target depth. Under a proposed span ceiling each unknown positive half-gap is at most the remaining half-span minus one for every later input.

For the depth-13 exclusion no span ceiling is needed. If a left wall is cold through depth j, the input j places to its right is at most 2^j. Indeed the entries in column i at depths where the needed left wall exists are bounded by 2^i, by induction using the sum of the previous column's two needed heights. At j=13 the right mark is required cold to depth eight, which still bounds the last inspected input by 2^8. This argument bounds every seen input individually. The replay's limit of 10^6 on the sum is redundant in this prefix case. The two minimum-span searches include all words whose span could beat the displayed witness, so they are sharp over arbitrarily large allowable gaps.

Archive mechanisms: [local update versus global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) keeps the signed-input constraint and actual integer differences separate; [same address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) remembers whether a read is a first crossing or a later return; [shared-witness probes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) keeps one admissible translation class for both marks. These are local results, not the anchored prime-2 wall.

## Runnable replay

```js
function census(r,budget,prefix){
const n=prefix?r+1:r+6,P=[3,5,7,11,13,17,19].filter(p=>p<=n+1),w=[];
let best=budget,ans=[];
function update(E,x){const F=[x];for(const u of E){x=Math.abs(u-x);F.push(x);}return F;}
function pre(E){
 let A=[0,1];
 for(let j=E.length-1;j>=0;j--){
   const S=new Set();for(const a of A){S.add(E[j]+a);if(a<=E[j])S.add(E[j]-a);}
   A=[...S];
 }
 return A;
}
function go(s,M,L,R){
 const j=w.length;
 if(j===n){if(s>best)return;if(s<best){best=s;ans=[];}ans.push([w.slice(),L.at(-1),R.at(-1)]);return;}
 const cap=best-s-n+j+1;
 const opts=j===0||j===5?[1]:j<r?pre(L):j<n-1||prefix?pre(R):Array.from({length:Math.max(0,cap)},(_,i)=>i+1);
 for(const x of opts){if(x<1||x>best-s-n+j+1)continue;
   const u=s+x,H=M.map((m,i)=>m|(1<<(u%P[i])));if(H.some((m,i)=>m===2**P[i]-1))continue;
   const F=j<=r?update(L,x):L;if(j<=r&&(j<r?F.at(-1)>1:F.at(-1)<2))continue;
   const G=j>=5?update(R,x):R;if(j>=5&&(j===n-1&&!prefix?G.at(-1)<2:G.at(-1)>1))continue;
   w.push(x);go(u,H,F,G);w.pop();
 }
}
go(0,P.map(()=>1),[],[]);return {best,ans};
}
const a=census(12,60,false),b=census(14,70,false),c=census(13,1e6,true);
if(a.best!==60||a.ans.length!==4||a.ans.some(x=>x[1]!==2||x[2]!==3))throw Error("depth 12");
if(b.best!==70||b.ans.length!==1||b.ans[0][1]!==2||b.ans[0][2]!==2)throw Error("depth 14");
if(c.ans.length)throw Error("depth 13");
function prime(x){for(let d=2;d*d<=x;d++)if(x%d===0)return false;return x>1;}
const Psmall=Array.from({length:250},(_,i)=>i+3).filter(prime);
const g=Psmall.slice(1).map((p,i)=>(p-Psmall[i])/2);
for(let i=0;Psmall[i]<=19;i++){
 const A=[];
 for(const q of [0,5]){
   let a=g.slice(i+q,i+q+15),just=[];
   while(a.length){just.push(a[0]);a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));}
   A.push(just.findIndex(x=>x>1));
 }
 if(A[0]===A[1]&&[12,13,14].includes(A[0]))throw Error("small primes");
}

```

## Finite prime exclusion at the minimum spans

None of the five minimum-span words is realized by consecutive primes with final prime at most **10^14**. For starts above 199, a CRT lift through 31 and the remaining sieve primes through 199 leave, in displayed word order, 6380, 6665, 4028, 3676, and 549 starts. Each has a required site with a base-two strong compositeness witness. This part does not need to enforce consecutiveness. At small starts, the only all-required-prime start is 11 for each depth-12 word. In every case it skips 19 between required sites 17 and 23. The depth-14 word has no all-required-prime small start. Larger spans or larger starts are not excluded.

```js
function sieve(w,X){
 const O=[0];for(const x of w)O.push(O.at(-1)+2*x);
 const pr=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
 const ps=Array.from({length:198},(_,i)=>2+i).filter(pr),G=ps.map(p=>{const D=new Uint8Array(p).fill(1);for(const a of O)D[(p-a%p)%p]=0;return [p,D];});
 const active=G.filter(x=>x[0]<=31),H=G.filter(x=>x[0]>31);let M=1,V=[0],pass=0;
 for(const [p,D] of active){const U=[];for(const v of V)for(let j=0;j<p;j++){const z=v+j*M;if(D[z%p]&&z+O.at(-1)<=X)U.push(z);}V=U;M*=p;}
 function mr(N){let d=N-1n,j=0,a=2n,b=1n;while(!(d&1n)){d>>=1n;j++;}for(;d;d>>=1n,a=a*a%N)if(d&1n)b=b*a%N;if(b===1n||b===N-1n)return true;while(--j){b=b*b%N;if(b===N-1n)return true;}return false;}
 const probable=[],small=[];
 for(let z=3;z<=199;z+=2)if(O.every(o=>pr(z+o)))small.push(z);
 for(const v of V)for(let z=v;z+O.at(-1)<=X;z+=M){
   if(z<=199||!H.every(([p,D])=>D[z%p]))continue;
   pass++;if(O.every(o=>mr(BigInt(z+o))))probable.push(z);
 }
 return {M,v:V.length,pass,probable,small};
}
const words=[[1,2,3,3,6,1,2,3,4,3,2,4,5,4,2,3,1,11],[1,2,3,3,6,1,2,3,4,3,2,4,5,6,3,1,2,9],[1,2,3,3,6,1,2,3,4,5,4,2,3,4,2,3,1,11],[1,2,3,3,6,1,2,3,4,5,4,2,3,6,3,1,2,9],[1,2,3,3,6,1,2,3,4,6,3,2,3,7,2,12,4,2,3,1]];
const counts=[6380,6665,4028,3676,549];
for(let j=0;j<words.length;j++){
 const r=sieve(words[j],1e14);
 if(r.pass!==counts[j]||r.probable.length||String(r.small)!==(j<4?"11":""))throw Error("sieve");
}
```
