# One indexed color defect suffices under the strict local cap, with protected wheel59

Dec 22 2026. Complements [Fermat's exact two-unit gap-excess threshold](https://github.com/eliottcassidy2000/math/blob/b0dd0cde21e054ec1a3817ef2ab583754ec23b77/research/fermat-gilbreath-wheel43-restored-two-unit-cap-threshold.md). This is a controlled observation-model counterexample, **not** a failure on consecutive primes.

## Exact finite threshold and full restoration

Index actual odd primes p_0=3. Preserve 2 and all true primes through 59. Replace the odd-prime sequence after 59 by
```
73,83,97,113,131,151,157
```
i.e. including the four preceding genuine primes the marked head is 43, 47, 53, 59, 73, 83, 97, 113, 131, 151, 157. Every label in the head is itself prime (some consecutive primes are skipped). Every gap after 11 is within C(x)=min(154,floor(log(x)^2)), no extra units. Exactly one indexed residue mod4 differs: index 18, 97 has residue 1 rather than that of true p_18=71 (residue 3). At full depth23, leading difference is 3, not 1; all earlier depths were 1.

Moreover the earliest first failure anywhere in the model preserving prefix through43, strict cap, wheel43, and allowing at most one mod4 color change is **full depth23**. Enumerating each possible defective index 13…22 with exact Pascal-tail state gives only 2,989 retained transitions up to full depth23. The winning defect is index18. With zero defects no failure through40 by Fermat's wheel37 theorem, which includes this more restrictive model. Defects at indices beyond 22 cannot affect the first 23 full rows. The exact finite local budget tradeoff through40 is therefore: zero color defects need at least two units of local cap excess, while one color defect needs zero. We do not claim this tradeoff at unbounded depth. The sharp earliest depth is proved at protected wheel43; the witness also survives the stronger protected wheel59.

For this fixed head, earliest same-rank restoration under strict cap and all subsequent actual indexed colors:
|wheel|restored index|restored prime|changed labels|changed composite labels|continuation checksum|
|---:|---:|---:|---:|---:|---:|
|59|103383|1347527|103367|44152|2895613275|
|61|134368|1790203|134352|57875|3677465858|
|67|160983|2175191|160967|69173|2161930291|
|71|198538|2728241|198522|85734|2789342483|

Wheel59 is fully protected; wheels61,67,71 are sieve-only past the true prefix through59. Each continuation preserves every remaining indexed mod4 color, all wheel exclusions after that prefix, the actual entire exterior after restored rank up to 2^20, terminal prime 16,290,089, and exact global gap maximum 154. Maximum changed-region gaps are respectively 90,96,96,100. No local cap excess at any point.

## Exact recurrence and why one residue mismatch is not one changed integer

Let h_i=(s_(i+1)-s_i)/2. With first i gaps available, their last right edge A has parity determined by the entire prescribed indexed color tape. For a **fixed** defective index, all parities are known, since the two adjacent gap parities are flipped relative to the original when both are present. Pascal XOR propagates this defect exactly. The new edge is B0=g, B_r=|B_(r−1)−A_(r−1)|. Once B≤1 and A's omitted tail is reached, both remaining operands are binary; all remaining B values are determined by parity. Thus (last physical label, truncated integer edge, fixed defect index) is a complete future-observable state, not the scalar apex or the number of edited labels. Enumerate every admissible next label. If B's final entry exceeds1 before any earlier failure, the full leading wall fails. The independent full triangle check verifies the claimed first failure. No conclusion depends on a heuristic beam search.

For restoration, the exact reachable sets are the unions of runs of indices in each residue lane. As in Fermat's replay, split each source run at a gap greater than C(x) and propagate each resulting interval separately. This gives earliest restoration for the supplied fixed head. Lower and upper rational logarithm bounds certify every local cap comparison; monotonicity and the cap154 handle large labels.

## Historical recombination

- [July exact palindrome valley and edge defect](https://github.com/eliottcassidy2000/math/commit/95489cf68556b9b788eb7ff2d22e4177a701ebac): an individual parity defect can change the feasible boundary while the rest of the multiset remains prescribed.
- [July tournament leg law](https://github.com/eliottcassidy2000/math/commit/262542d8110ab76ea5ebc88ccd80563ba51010e1): keep the two named leg corrections of one change instead of treating its shadow as a global sign.
- [October audited negative mechanical one-swap Collatz boundary](https://github.com/eliottcassidy2000/math/commit/3d4d19b75654c40cbd7061f811218ba0f1f1be3f): faithfully distinguish one local change of a bit tape from the actual arithmetic orbit that realizes it.
- Fermat's gap-cost threshold and Neményi's exact changed-label threshold are complementary. One color mismatch is emphatically not one changed label.

## Standalone replay 1: earliest one-color failure (Node JS)

```js
let N=22,W=43,M=5000,f=new Uint8Array(M+1);for(let q=2;q*q<=M;q++)if(!f[q])for(let y=q*q;y<=M;y+=q)f[y]=1;let p=[];for(let x=3;x<=M;x+=2)if(!f[x])p.push(x);let k=p.indexOf(W),block=new Uint8Array(M+1);for(let q of p){if(q>W)break;for(let x=q;x<=M;x+=q)block[x]=1;}const Q=1000000000000n,terms=12n;
function bounds(a,b){
 let l=0n,x=a,y=b;
 for(let j=0n;j<terms;j++){l+=2n*Q*x/((2n*j+1n)*y);x*=a*a;y*=b*b}
 let den=(2n*terms+1n)*y*(b*b-a*a);
 return[l,l+terms+(2n*Q*x*b*b+den-1n)/den]
}
let l2=bounds(1n,3n),C=new Uint8Array(5001);
for(let x=3;x<=5000;x+=2){
 let k=31-Math.clz32(x),b=1n<<BigInt(k),[l,h]=bounds(BigInt(x)-b,BigInt(x)+b);
 l+=BigInt(k)*l2[0];h+=BigInt(k)*l2[1];
 let L=Math.min(154,Number(l*l/(Q*Q))),H=Math.min(154,Number(h*h/(Q*Q)));
 if(L!==H)throw Error("ambiguous floor");C[x]=L;
}

let cap=x=>C[x];let actual=p.map(x=>x%4);let A=[];for(let i=1;i<=k;i++){let b=[(p[i]-p[i-1])/2];for(let r=1;r<i;r++)b.push(Math.abs(b[r-1]-A[r-1]));A=b;}while(A.length&&A.at(-1)<=1)A.pop();let init=String.fromCharCode(...A);
function test(m){let color=actual.slice();color[m]=4-color[m];let P=[[]];for(let i=1;i<=N;i++){let g=((color[i]-color[i-1]+4)%4)/2,q=[g];for(let r=1;r<i;r++)q.push(q[r-1]^P[i-1][r-1]);P.push(q)}let states=new Map([[W,new Map([[init,{x:W,s:init,par:null}]])]]),steps=0,peak=0;
for(let i=k+1;i<=N;i++){let ns=new Map,nb=P[i-1];for(let [x,ms] of states){let opts=[];for(let y=x+1;y<=x+cap(x);y++)if(y%4===color[i]&&!block[y])opts.push(y);for(let o of ms.values())for(let y of opts){steps++;let a=(y-x)/2,arr=[a],last=a>1?0:-1,s=o.s;for(let r=1;r<i;r++){if(r>s.length&&a<=1)break;a=Math.abs(a-(r<=s.length?s.charCodeAt(r-1):nb[r-1]));arr.push(a);if(a>1)last=r}if(last===i-1){let path=[y];for(let z=o;z;z=z.par)path.push(z.x);path.reverse();return {m,i,steps,path,apex:a}}let u=String.fromCharCode(...arr.slice(0,last+1));if(!ns.has(y))ns.set(y,new Map);let d=ns.get(y);if(!d.has(u))d.set(u,{x:y,s:u,par:o});}}let n=[...ns.values()].reduce((s,v)=>s+v.size,0);peak=Math.max(peak,n);if(!n)return {m,steps,peak,dead:i};states=ns;}return {m,steps,peak};}
let h=[];for(let m=k+1;m<=N;m++){let v=test(m);h.push(v);if(v.path)console.log(v)}if(h.reduce((a,b)=>a+b.steps,0)!==2989||Math.min(...h.filter(x=>x.path).map(x=>x.i))!==22)throw Error("earliest census");console.log({steps:h.reduce((a,b)=>a+b.steps,0),first:Math.min(...h.filter(x=>x.path).map(x=>x.i))});
```

## Standalone replay 2: exact cap, depth and global restoration

Uses the supplied head, exact logarithm rational bank, and independent full sequence checks. Node JS.

```js
const M=16300000,f=new Uint8Array(M+1);
for(let q=2;q*q<=M;q++)if(!f[q])for(let y=q*q;y<=M;y+=q)f[y]=1;
let p=[];for(let x=3;x<=M;x+=2)if(!f[x])p.push(x);
const Q=1000000000000n,terms=12n;
function bounds(a,b){
 let l=0n,x=a,y=b;
 for(let j=0n;j<terms;j++){l+=2n*Q*x/((2n*j+1n)*y);x*=a*a;y*=b*b}
 let den=(2n*terms+1n)*y*(b*b-a*a);
 return[l,l+terms+(2n*Q*x*b*b+den-1n)/den]
}
let l2=bounds(1n,3n),C=new Uint8Array(300001);
for(let x=3;x<=300000;x+=2){
 let k=31-Math.clz32(x),b=1n<<BigInt(k),[l,h]=bounds(BigInt(x)-b,BigInt(x)+b);
 l+=BigInt(k)*l2[0];h+=BigInt(k)*l2[1];
 let L=Math.min(154,Number(l*l/(Q*Q))),H=Math.min(154,Number(h*h/(Q*Q)));
 if(L!==H)throw Error("ambiguous floor");C[x]=L;
}
if(C[299999]!==154)throw Error("monotone cap");
let cap=x=>x>=300000?154:C[x],maxReal=0;
for(let i=1;i<=2**20;i++){
 let g=p[i]-p[i-1];maxReal=Math.max(maxReal,g);
 if(p[i-1]>=11&&g>cap(p[i-1]))throw Error("actual cap "+i)
}
if(p[2**20]!==16290089||maxReal!==154)throw Error("exterior");
const lim=3000000,lb=(a,x)=>{let l=0,r=a.length;while(l<r){let m=(l+r)>>1;if(a[m]<x)l=m+1;else r=m}return l};
function restore(c,k,x,head){
 let wheel=p.filter(q=>q<=c),blocked=new Uint8Array(lim+1),A=[[],[],[],[]];
 for(let q of wheel)for(let y=q;y<=lim;y+=q)blocked[y]=1;
 for(let y=3;y<=lim;y+=2)if(!blocked[y])A[y%4].push(y);
 let breaks=A.map(a=>a.flatMap((x,i)=>i+1<a.length&&a[i+1]-x>cap(x)?[i]:[]));
 let i0=lb(A[x%4],x);if(A[x%4][i0]!==x)throw Error("bad start");
 let rs=[[i0,i0]],layers=[rs],end=-1,maxRuns=1;
 for(let i=k;i<p.length-1;i++){
  let a=A[p[i]%4],q=lb(a,p[i]);
  if(a[q]===p[i]&&rs.some(([u,v])=>u<=q&&q<=v)){end=i;break}
  let nb=A[p[i+1]%4],b=breaks[p[i]%4],spans=[];
  function push(L,R){let u=lb(nb,L),v=lb(nb,R+1)-1;if(u>v)return;
   let last=spans.at(-1);if(last&&u<=last[1]+1)last[1]=Math.max(last[1],v);else spans.push([u,v]);}
  for(let [u,v] of rs){let pos=lb(b,u),l=u;
   while(pos<b.length&&b[pos]<v){let r=b[pos++];push(a[l]+1,a[r]+cap(a[r]));l=r+1}
   push(a[l]+1,a[v]+cap(a[v]));}
  if(!spans.length)throw Error("dead");rs=spans;layers.push(rs);maxRuns=Math.max(maxRuns,rs.length);
 }
 if(end<0)throw Error("no restore");
 let y=p[end],tail=[y];
 for(let i=end-1;i>=k;i--){
  let a=A[p[i]%4],idx=lb(a,y)-1,found=false;
  for(let [u,v] of [...layers[i-k]].reverse()){
   let r=Math.min(v,idx);if(r<u)continue;let x=a[r];if(x+cap(x)<y)continue;
   tail.push(x);y=x;found=true;break
  }if(!found)throw Error("back")
 }
 tail.reverse();let max=0,checksum=0,changed=0;
 for(let j=0;j<tail.length;j++){
  let y=tail[j],i=k+j;if(y%4!==p[i]%4||wheel.some(q=>y%q===0))throw Error("wheel");
  checksum=(checksum+Math.imul(j+1,y))>>>0;
  let prev=j?tail[j-1]:head.at(-2),g=y-prev;
  if(g>cap(prev)||g<=0)throw Error("cap");max=Math.max(max,g);changed+=y!==p[i]
 }
 return {c,end,endpoint:p[end],max,checksum,maxRuns,changed,tail}
}
let head=[43,47,53,59,73,83,97,113,131,151,157],k0=p.indexOf(head[0]),k=k0+head.length-1;
let pref=[...p.slice(0,k0),...head];if(head.some(y=>f[y])||pref.slice(0,p.indexOf(59)+1).some((x,i)=>p[i]!==x))throw Error('not true prime prefix');let full=[2,...pref],first=0,depth=0,lead=0;while(full.length>1){full=full.slice(1).map((x,i)=>Math.abs(x-full[i]));depth++;if(!first&&full[0]!==1){first=depth;lead=full[0];}}
if(first!==23||lead!==3)throw Error('failure');let ans=[];for(let c of [59,61,67,71]){let whee=p.filter(q=>q<=c),r=restore(c,k,head.at(-1),head),tape=pref.slice(0,-1).concat(r.tail,p.slice(r.end+1,2**20+1)),bad=[],max=0,composites=0,changed=0,maxAlter=0;for(let i=0;i<tape.length;i++){let y=tape[i];if(i>k0+3&&whee.some(q=>y%q===0))throw Error('wheel');if(y%4!==p[i]%4)bad.push(i);if(y!==p[i]){changed++;if(f[y])composites++}if(i){let g=y-tape[i-1];if(g<=0||tape[i-1]>=11&&g>cap(tape[i-1]))throw Error('gap');max=Math.max(max,g);if(y!==p[i]||tape[i-1]!==p[i-1])maxAlter=Math.max(maxAlter,g)}}if(bad.join(',')!=='18'||max!==154||tape.at(-1)!==16290089)throw Error('verification');let {tail,...out}=r;ans.push({...out,first,lead,bad,max,composites,changed,maxAlter});console.log(ans.at(-1));}
```
