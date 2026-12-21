# Eight adaptive terminal-register reads suffice at every width n≥5

For the full integral four-coordinate Chan–Pak register, two erroneous integer reports need [at least eight adaptive probes](https://github.com/eliottcassidy2000/math/blob/93894a0d75e47abd7ae8b534d00e7cd5e4eb184d/research/euclid-chan-pak-terminal-register-exact-noisy-probe-budgets.md). The [balanced eight-probe decoder](https://github.com/eliottcassidy2000/math/blob/e32f3e3f916507bf8b257bb46d4d7515bca99cd3/research/heraclitus-chan-pak-two-wrong-terminal-counts-nine-adaptive.md#the-balanced-eight-read-decoder-works-by-width-44) applies at every n≥44. Here a finite exact verification covers **every width 5 through 43**, using just the first sixteen words B through B+15, B=2^(n−1). In particular width five already works, with opening words 19,…,24. For the leading-1 palette, width four is impossible even with feedback: it has only four probes of each parity, and two registers differing only in one parity constant can share a transcript after two errors each.

## An exact reduction of the infinite transcript space

Read B+3,…,B+8. Every four of the six opening forms are independent (also checked in the replay). Over the rationals, subtract the unique register matching the first four reported values; the normalized transcript is (0,0,0,0,s,t). This is a change of coordinates, not an assertion that those first four reports were truthful. It suffices to decode rational registers, a stronger demand than decoding integral ones.

Enumerate the fifteen candidates obtained by interpolation from the four-subsets. Every viable candidate is listed since it disagrees on at most two positions. For each candidate every probe value is a homogeneous rational form in (s,t). Changes in the following combinatorial data occur only on finitely many lines through (0,0):
- equality between two candidates' predictions at any of the sixteen possible words;
- agreement with any of the six opening reports.

We enumerate these lines using exact rational determinants, check one nonzero representative of each, and one representative off their union. All values of (s,t) in the same class give the same two-query game: a report either matches one listed value, or matches none. Distinct candidates are merged if their entire value vectors agree, which is safe because the first four opening forms are independent. The omitted origin has all reports zero and a unique viable normalized candidate, again by that independence.

## Certificate of the last two queries

For each transcript class try each unused next word. Branch over each candidate value and the possibility of an arbitrary other value, spending one lie from every candidate that disagrees. A branch with zero or one remaining candidate is safe. With multiple candidates one final report works exactly when they have no lies left and some unused word lists pairwise distinct values. If a candidate still has a lie it can emulate another candidate's truthful final report; if two honest predictions coincide, that query likewise cannot distinguish them.

The replay finds a seventh word with every branch safe in all transcript classes at each width 5,…,43. The class counts, including the generic class, are 129, 194, 213, 228 at the first four widths, and 233 thereafter. This closes the small-width gap for the full register, not for a model restricting the size of possible lies or assuming the terminal signature is realizable.

```js
const choose=(A,r)=>r===0?[[]]:A.flatMap((x,i)=>choose(A.slice(i+1),r-1).map(y=>[x,...y]));
function det(A){if(A.length===1)return A[0][0];return A[0].reduce((t,x,j)=>t+BigInt((-1)**j)*x*det(A.slice(1).map(r=>r.filter((_,i)=>i!==j))),0n);}
function height(n,w){let z=0n,v=BigInt(w);for(let j=n-1;j>=0;j--)if((v>>BigInt(j))&1n)for(let i=j-1;i>=0;i--)if(!((v>>BigInt(i))&1n))z+=1n<<BigInt(Math.max(0,j-i-2));return z;}
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b]; return a;}
function check(n,opening){
 const B=2**(n-1), W=Array.from({length:Math.min(B,16)},(_,i)=>B+i);
 const row=w=>[height(n,w),BigInt(Math.floor(w/2)),BigInt(1-(w&1)),BigInt(w&1)];
 const rest=W.filter(w=>!opening.includes(w)), C=[];
 for(const S of choose([0,1,2,3,4,5],4)){
  const A=S.map(i=>row(opening[i])), d=det(A);if(!d)return {bad:true};
  const v=[4,5].map(j=>[0,1,2,3].map(k=>det(A.map((r,i)=>r.map((x,t)=>k===t?BigInt(S[i]===j):x)))));
  C.push({d,v,read:W.map(w=>v.map(c=>row(w).reduce((s,x,i)=>s+x*c[i],0n)))});
 }
 const dirs=new Map();
 function add(a,b){
  if(!a&&!b)return;const g=gcd(a,b);a/=g;b/=g;if(a<0n||(!a&&b<0n)){a=-a;b=-b;}
  dirs.set([a,b].join(),[b,-a]);
 }
 for(let i=0;i<C.length;i++)for(let j=0;j<i;j++)for(let w=0;w<W.length;w++){
  const x=C[i],y=C[j];add(x.read[w][0]*y.d-y.read[w][0]*x.d,x.read[w][1]*y.d-y.read[w][1]*x.d);
 }
 for(const x of C)for(let i=0;i<6;i++){
  const f=x.read[opening[i]-B];add(f[0]-(i===4?x.d:0n),f[1]-(i===5?x.d:0n));
 }
 let p=0n;while([...dirs.values()].some(([s,t])=>s!==0n&&s*p===t))p++;
 dirs.set('generic',[1n,p]);
 let count=0;
 for(const [s,t] of dirs.values()){
  count++;
  const vals=C.map(x=>x.read.map(([a,b])=>{let v=a*s+b*t,d=x.d;if(d<0n){v=-v;d=-d;}const g=gcd(v,d);return (v/g)+"/"+(d/g)}));
  const obs=["0/1","0/1","0/1","0/1",s+"/1",t+"/1"], S=[], seen=new Set();
  for(let i=0;i<C.length;i++){
   const key=vals[i].join(), bad=opening.reduce((u,w,j)=>u+(vals[i][w-B]!==obs[j]?1:0),0);
   if(bad<=2&&!seen.has(key)){seen.add(key);S.push({i,e:2-bad});}
  }
  if(S.length<=1)continue;
  let win=false;
  for(const w of rest){
   const answers=[...new Set(S.map(x=>vals[x.i][w-B])),null];
   if(answers.every(ans=>{
    const Z=S.map(x=>({i:x.i,e:x.e-(vals[x.i][w-B]===ans?0:1)})).filter(x=>x.e>=0);
    return Z.length<=1||(Z.every(x=>x.e===0)&&rest.some(u=>u!==w&&new Set(Z.map(x=>vals[x.i][u-B])).size===Z.length));
   })){win=true;break;}
  }
  if(!win)return {n,opening,directions:dirs.size,checked:count,fail:[String(s),String(t)],survivors:S.length};
 }
 return {n,opening,directions:dirs.size,checked:count,win:true};
}
for(let n=5;n<44;n++){
 const B=2**(n-1), r=check(n,[3,4,5,6,7,8].map(x=>B+x));
 const want=[129,194,213,228][n-5]??233;
 if(!r.win||r.checked!==want)throw Error(JSON.stringify(r));
}
```
