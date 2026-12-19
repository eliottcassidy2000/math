# With row zero counted, shift four has an exact all-depth cutoff at five

The [row-zero-cold census](cauchy-gilbreath-row-zero-cold-shift-six-depth-twelve.md) allowed gaps up to 14. At shift four there is a cap-free cutoff: **two columns four primes apart cannot both first go hot at depth six or later**, for any consecutive odd-prime block. Depth five is attained when the largest gap is 16. The exact minimum spans at depths 3,4,5 are:

| Common first depth | Minimum span | Realizing start | Half-gap word | First hot heights |
|---:|---:|---:|---|---|
| 3 | 42 | 77,237 | 1,2,3,6,1,2,1,5 | 2,3 |
| 4 | 56 | 22,078,966,157 | 1,2,4,5,1,2,3,3,7 | 2,2 |
| 5 | 62 | 300,523,964,927 | 1,2,4,8,1,2,3,4,5,1 | 2,3 |

In the last window the two columns stay binary at all depths 0–4. This is not the shift-three experiment or a statement about prime 2.

## A finite seam automaton proves the cap-free cutoff

For an alleged common first depth r≥4, inspect the five entries from mark 0 to mark 4 in each row from 0 through r−4. Each inspected row has left boundary ≤1 through its next three differences, and its fifth entry is 0 or 1. The first four entries are bounded by 2^j at positions j=0,1,2,3. More generally (D^d x)_j≤2^j for d+j≤3, by induction from the boundary and the inequality (D^d x)_j≤(D^d x)_(j−1)+(D^(d+1)x)_(j−1). This yields just 164 five-entry integer states.

An edge replaces the first four entries by the four differences and appends either 0 or 1. The unseen exterior might make some of these transitions impossible, but that only overcounts, which is safe for exclusion. In the initial row all five half-gaps are positive and the six sites must pass mod 3 and 5, unless one prime equals a wheel prime. There are only three initial states: (1,2,3,3,1), (1,2,4,5,1), and (1,2,4,8,1). Rows 0 and 1 can reach a state whose fourth difference is hot; from row 2 onward the reachable subsets cycle without a hot fourth difference. Thus r≤5. Start 3 fails the right row-zero condition, and at start 5 the initial segment is (1,2,1,2,1). Its first four differences are all 1, so after appending a binary entry the segment and all its later images are binary. These exceptions cannot evade the cutoff.

For the span minima, enumerate words with half-sum at most 21, 28, or 31, pruning as soon as either marked apex is known or a small prime has no allowed start residue. Exactly one word minimizes each depth. Trial division verifies every integer in each displayed span. At depth five the required offsets are 0,2,6,14,30,32,36,42,50,60,62; actual primes at those positions and no interloping primes are parts of the certificate, not consequences of admissibility. Small starts through 11 are separately checked in the replay.

## Replay
```js
function graph(s){
 function D(a){return a.slice(1).map((x,i)=>Math.abs(x-a[i]));}
 function hotA(a){while(a.length>1)a=D(a);return a[0];}
 function allowed(a){let b=a.slice();while(b.length>1){if(b[0]>1)return false;b=D(b);}return true;}
 function key(x){return x.join(',');}
 const R=[],M=new Map;let a=[];
 function f(i){if(i===s){for(let z=0;z<=1;z++){const b=[...a,z];M.set(key(b),R.length);R.push(b);}return;}
   for(let v=0;v<=2**i;v++){a.push(v);if(allowed([...a,0]))f(i+1);a.pop();}}
 f(0);
 function admissible(w){return [3,5,7,11].filter(p=>p<=w.length+1).every(p=>{let j=0,S=new Set([0]);for(const v of w){j+=v;S.add(j%p);}return S.size<p;});}
 const adj=R.map(w=>[0,1].map(b=>M.get(key([...D(w),b]))).filter(z=>z!==undefined));
 let x=new Set(R.map((w,i)=>w.every(Boolean)&&admissible(w)?i:-1).filter(i=>i>=0)),seen=new Set,out=[];
 while(x.size){const k=[...x].sort((a,b)=>a-b).join(',');if(seen.has(k)){out.push(["cycle"]);break;}seen.add(k);
  const h=[...x].filter(i=>hotA(R[i])>1);out.push([x.size,h.length,h.slice(0,3).map(i=>R[i])]);x=new Set([...x].flatMap(i=>adj[i]));
 }
 return {s,N:R.length,out};
}
function find(r,B,C,K,exact=false,sites=[0,3]){
 const q=[3,5,7,11,13,17,19].filter(p=>p<=r+sites.at(-1)+2),L=r+sites.at(-1)+1,T=[],a=[];
 let m=B+1,ans=[],states=0;
 function dfs(s,bits,nlong,e,hits){
  states++;const j=a.length;if(j===L){if(s<m){m=s;ans=[];}if(s===m)ans.push([a.slice(),hits]);return;}
  for(let x=1;x<=C&&s+x+L-j-1<=Math.min(m,B);x++){
   if(nlong+(x>4)>K||sites.includes(j)&&x!==1)continue;
   const u=s+x,b=bits.map((v,k)=>v|1<<(u%q[k]));
   if(b.some((v,k)=>v===(1<<q[k])-1))continue;
   const f=e.slice(),H=hits.slice();let ok=true;
   for(let k=0;k<sites.length;k++){let z=j-sites[k];if(z<0||z>r)continue;
    let b0=x;const a0=e[k],a1=[];
    for(const y of a0){a1.push(b0);b0=Math.abs(y-b0);}a1.push(b0);f[k]=a1;
    if(z>0&&z<r&&b0>1){ok=false;break;}
    if(z===r){if(b0<2||(exact&&k>0&&b0!==H[0])){ok=false;break;}H[k]=b0;}
   }
   if(!ok)continue;a.push(x);dfs(u,b,nlong+ +(x>4),f,H);a.pop();
  }
 }
 dfs(0,q.map(()=>1),0,sites.map(()=>[]),[]);
 return {r,B,C,K,exact,sites,min:ans.length?2*m:null,ans,states};
}
const z=graph(4);
if(z.N!==164||String(z.out.map(x=>x[1]||0))!=="1,2,0,0,0,0,0,0,0")throw Error("seam");
function least(n){for(let d=2;d*d<=n;d++)if(n%d===0)return d;return n;}
const P=[];for(let n=3;n<200;n+=2)if(least(n)===n)P.push(n);
for(const [r,S,x] of [[3,42,77237],[4,56,22078966157],[5,62,300523964927]]){
 const z=find(r,S/2,S/2,99,false,[0,4]);
 if(z.min!==S||z.ans.length!==1)throw Error("span");
 const [w]=z.ans[0],H=[0];for(const h of w)H.push(H.at(-1)+2*h);
 for(let j=0;j<=S;j++)if((least(x+j)===x+j)!==H.includes(j))throw Error("prime block");
 for(let i=0;P[i]<=11;i++){
  let w=P.slice(i+1,i+r+6).map((x,j)=>(x-P[i+j])/2);if(w[0]!==1||w[4]!==1)continue;
  let ok=true;for(let j=1;j<=r;j++){w=w.slice(1).map((x,k)=>Math.abs(x-w[k]));if(j<r?(w[0]>1||w[4]>1):(w[0]<2||w[4]<2))ok=false;}
  if(ok)throw Error("small start");
 }
}
```
