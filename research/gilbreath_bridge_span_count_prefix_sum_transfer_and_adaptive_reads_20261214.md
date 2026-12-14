# Exact span fibers and a five-read lower bound for a marked bridge

Start with [the marked bridge ideal lattice](https://github.com/eliottcassidy2000/math/blob/e05fb4a8b8f8a94a3cc2fb9e7cd1734657bd3b3c/research/gilbreath_marked_bridge_span_ideal_lattice_20261214.md). Its ideals describe the complete span spectrum. We give a path transfer for the coefficient at a prescribed span and check what the resulting fiber forgets. This is the same distinction as [keeping the marked path before taking a jet](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-path-jet-comparison/README.md): a scalar span can leave an entire configuration undetermined. Classical rectangle/Young ideal coefficients occur for some monotone capped words, but the transfer also handles turns, uneven caps and pinned coordinates.

## One prefix sum for each measured half-span

Use positive half-gaps with prescribed residues modulo M (a multiple of 3), and require consecutive absolute differences to be 1 mod 3. The residues determine the comparison direction, or forbid the edge. For a prescribed total half-span S, write F_i(s,v) for the number of partial lifts through site i with running half-span s and last half-gap v. If v is allowed at site i+1, then:
```
F_(i+1)(s+v,v) = sum_(u<v) F_i(s,u)    if the edge increases,
                  sum_(u>v) F_i(s,u)    if the edge decreases.
```
All old values already obey their marked residue, so the strict inequality itself is sufficient. Compute each sum from the prefix table of F_i(s,·). All v,s lie from 0 to S. The resulting count costs O(n S²) integer operations and O(S²) storage, rather than explicitly enumerating the ideals. Pins simply omit disallowed v. A prescribed absolute endpoint distance at an intermediate site can be imposed by zeroing all but its allowed running sum before the next step. The claim is exact in the residue-and-span lift model, not a primality test.

## A real measured strip with a 339-element lift fiber

Below prime 200,000, among width-nine consecutive-prime strips whose first three half-gaps are a possible height-five birth (including reflections) and whose actual row-one differences are all 1 mod 3, the largest measured-span fiber had size 339. Its ten primes are
```
117307,117319,117329,117331,117353,117361,117371,117373,117389,117413.
```
The actual half-gaps are (6,5,1,11,4,5,1,8,12). Read the mod-6 prime labels, pin (6,5,1), and mark the measured half-span 53. Precisely 339 positive integer lifts satisfy these observations and the local comparisons. Alternate lifts are not asserted to have prime interior points. The experiment isolates the uncertainty left by this particular observed palette.

**Exact extra read count: five of the six unpinned gaps, even adaptively in the worst case.** Five determine the remaining gap by summation. For the lower bound take the valid alternative lift c=(6,5,1,5,4,8,4,8,12). For every pair of unpinned sites there exists another lift differing from c only at those two sites (checked for all 15 pairs by exact enumeration below). In any adaptive read protocol, follow its transcript on c. If it stops with four or fewer reads, there is such an unread pair, and the associated alternative gives exactly the same transcript. The lower bound uses one shared ambiguity witness rather than an adversary that changes answers during the protocol. This argument applies to any span fiber with a lift having a compensating transfer on every pair of free coordinates.

For scale: at width four there were 206 qualifying strips and each lift was unique (only one free site). At width five only 58 of 109 were unique. The width-nine example therefore shows the count can become genuinely large even with a birth pin and both endpoints, not merely fail uniqueness by a sign.

## Exact replay (JavaScript)

```js
console.log((() => {
function census(a,M,fixed,S){
 const n=a.length, mod=(x,m)=>(x%m+m)%m;
 let prev=Array.from({length:S+1},()=>Array(S+1).fill(0n));
 for(let v=a[0];v<=S;v+=M)if(fixed[0]===undefined||v===fixed[0])prev[v][v]=1n;
 for(let i=1;i<n;i++){
 const dir=mod(a[i]-a[i-1],3);if(!dir)return 0n;
 const next=Array.from({length:S+1},()=>Array(S+1).fill(0n));
 for(let s=0;s<=S;s++){
 const pref=Array(S+2).fill(0n);for(let h=0;h<=S;h++)pref[h+1]=pref[h]+prev[s][h];
 for(let v=a[i];v+s<=S;v+=M)if(fixed[i]===undefined||v===fixed[i]){
 next[s+v][v]=dir===1?pref[v]:pref[S+1]-pref[v+1];}
 }
 prev=next;
 }
 return prev[S].reduce((c,x)=>c+x,0n);
}
const N=200_000,z=new Uint8Array(N+1),p=[];for(let i=3;i*i<=N;i+=2)if(!z[i])for(let j=i*i;j<=N;j+=2*i)z[j]=1;
for(let i=3;i<=N;i+=2)if(!z[i])p.push(i);
const g=p.slice(1).map((p1,i)=>(p1-p[i])/2);const a=x=>x.map(g=>(g-1)%3+1);
const births=new Set(["4,5,1","6,5,1","5,1,2","1,5,4","1,5,6","2,1,5"]);
const stats=[];
for(let w=4;w<=10;w++){const hist={};let example,best={v:0};
for(let i=0;i+w<=g.length;i++){const x=g.slice(i,i+w);
 if(!births.has(x.slice(0,3).join(","))||!x.slice(1).every((v,j)=>Math.abs(v-x[j])%3===1))continue;
 const S=x.reduce((a,b)=>a+b),fixed={0:x[0],1:x[1],2:x[2]},v=Number(census(a(x),3,fixed,S));
 if(!Number.isSafeInteger(v))throw Error('census too large');hist[v]=(hist[v]??0)+1;if(v>1&&!example)example={p:p.slice(i,i+w+1),x,v,S};if(v>best.v)best={p:p.slice(i,i+w+1),x,v,S};
}
stats.push({w,hist,example,best});}
return stats;
})());
console.log((() => {
const x=[6,5,1,11,4,5,1,8,12],n=x.length,S=53;
const a=x.map(g=>(g-1)%3+1),R=[],y=[];
function go(i,s){if(i===n){if(s===S)R.push(y.slice());return;}
 for(let v=a[i];v+s<=S;v+=3){if(i<3&&v!==x[i])continue;if(i&&Math.abs(v-y[i-1])%3!==1)continue;y[i]=v;go(i+1,s+v);}
}
go(0,0);
let min=100,pairs=[],best=[],sig=[];for(let mask=0;mask<64;mask++){let a=[];for(let i=0;i<6;i++)if(mask>>i&1)a.push(i+3);const n=new Set(R.map(x=>a.map(i=>x[i]).join(','))).size;sig.push(n);
 if(n===R.length){if(a.length<min){min=a.length;best=[];}if(a.length===min)best.push(a);}}
for(let i=3;i<n;i++)for(let j=i+1;j<n;j++){const mask=63^(1<<(i-3))^(1<<(j-3));pairs.push([i,j,sig[mask]]);}
const center=R.find(x=>pairs.every(([i,j])=>R.some(y=>y[i]!==x[i]&&x.every((v,k)=>k===i||k===j||y[k]===v))));return {n:R.length,min,best,pairs,center};
})());
```
