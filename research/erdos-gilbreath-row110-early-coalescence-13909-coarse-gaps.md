# Row-110 Gilbreath seed from 13,909 coarsened raw gaps

On the 262,144 consecutive prime half-gaps beginning at 3 and ending at 3,681,151, **13,909 raw heights can be replaced by just their parity and four-integer bin** (1–4, 5–8, and so on). Fix the other 248,235 raw heights. All 2^13,909 independent completions give exactly the same row from depth six onward, preserve the leading wall to 128, and certify the binary odd lane and cap two at row 110. This is a finite robustness result, not an infinite renewal theorem. [Heraclitus's seed result](https://github.com/eliottcassidy2000/math/blob/8b2d7a1bd8cea9e1744d3b7b4ed0655457a0d5b7/research/heraclitus-gilbreath-backward-wall-quotas-optimal-sparse-reads.md) is the shared target. [Lagrange's paired sums](https://github.com/eliottcassidy2000/math/blob/56fb18fde0a701dc6d085b785e6b362d55e904e6/research/lagrange-gilbreath-row110-paired-sum-erasure-certificate.md) use a different observation model and separate whole seed cones; here candidate cones can overlap later, after the perturbations are already gone.

## Retire an uncertainty before it can meet another

A single changed raw index i can affect only the cells with raw input intervals containing i. Let tau(i) be the first depth where its alternate produces no change anywhere. The return is checked in the width-13 patch centered at i; only depths 1–6 are used. The explicit condition for simultaneous coarsening is that every selected pair i,j have |i−j| > min(tau(i),tau(j)). Indeed, on the update to depth t, if two different live changes could affect the two parents, their raw indices would be within t of one another and each would have tau ≥ t. This contradicts the condition. By induction, each cell therefore either agrees with the baseline or equals its output in the corresponding single-change replay. Once a single replay rejoins the baseline it has no effect in any future row. This is a sufficient pairwise noncollision condition, not a claim that all overlapping perturbations interact.

The smallest example is a gap whose two possible values are reflected across both fixed neighbors. Both first differences agree, so that uncertainty retires at depth 1, even though the seed uses 110 folds. The general rule is the same for the patches that first retire later.

We find a largest bank in this restricted search by a scan keeping only the last six inclusion bits. If adding i, forbid earlier i−d already chosen for which both return depths are at least d. Counts by return depth 1–6 are (3060,2569,974,2513,1700,3093). The first and last six raw sites are not candidates; in particular no release touches the leading wall before depth six.

## Verify without the missing heights

The census uses the actual prime tape to nominate candidate indices. Once the bank and coarse observations are supplied, the verification does not need the actual choices at released positions: it sets them all to the smaller legal value, rechecks single-change return times there, verifies the pair conditions, and evaluates the canonical seed and wall once. The row-110 odd lane and cap, and row-128 binary result, are checked explicitly. The selection is optimal only for the stated six-row noncollision model, not among all coarse certificates.

```js
const N=262144,L=4000000,F=new Uint8Array(L+1),p=[];
for(let i=2;i<=L&&p.length<N+2;i++)if(!F[i]){
 p.push(i);for(let j=i*i;j<=L;j+=i)F[j]=1;
}
const h=Int16Array.from({length:N},(_,i)=>(p[i+2]-p[i+1])/2);
const change=x=>4*Math.floor((x-1)/4)+1+((x+1)&1)+(((x-1)&2)?0:2);

const B=6,S=1<<B,mask=S-1;
const dead=new Uint8Array(N),hist=Array(B+1).fill(0);
for(let i=B;i<N-B;i++){
 let a=h.slice(i-B,i+B+1), b=a.slice();b[B]=change(b[B]);
 for(let t=1;t<=B;t++){
  let same=true;
  for(let j=0;j<a.length-t;j++){a[j]=Math.abs(a[j]-a[j+1]);b[j]=Math.abs(b[j]-b[j+1]);if(a[j]!==b[j])same=false;}
  if(same){dead[i]=t;break;}
 }
 hist[dead[i]]++;
}
const back=new Uint8Array((N+1)*S);let cur=new Int32Array(S),next=cur.slice();
cur.fill(-N);cur[0]=0;
for(let i=0;i<N;i++){
 let clash=0; for(let d=1;d<=dead[i];d++)if(dead[i-d]>=d)clash|=1<<(d-1);
 next.fill(-N);
 for(let s=0;s<S;s++)if(cur[s]>=0){
  const v=(s<<1)&mask,at=(i+1)*S;
  if(cur[s]>next[v]){next[v]=cur[s];back[at+v]=s;}
  if(dead[i]&&!(s&clash)&&cur[s]+1>next[v+1]){next[v+1]=cur[s]+1;back[at+v+1]=s;}
 }
 [cur,next]=[next,cur];
}
let s=cur.indexOf(Math.max(...cur)),sel=[],by=Array(B+1).fill(0);
for(let i=N-1;i>=0;i--){if(s&1){sel.push(i);by[dead[i]]++;}s=back[(i+1)*S+s];}
let a=h.slice(),b=h.slice();for(const i of sel)a[i]=change(a[i]);
for(let t=1;t<=B;t++){
 for(let j=0;j<N-t;j++){a[j]=Math.abs(a[j]-a[j+1]);b[j]=Math.abs(b[j]-b[j+1]);}
}
if(a.subarray(0,N-B).some((v,i)=>v!==b[i]))throw Error("sixfold");
let w=h.slice(),last=w.length;
for(let t=0;t<110;t++){if(w[0]>1)throw Error("pre-wall");for(let j=0;j+1<last;j++)w[j]=Math.abs(w[j]-w[j+1]);last--;}
const lane=w.subarray(0,last).some((x,i)=>!(i&1)&&x>1)?1:0;
if(w.subarray(0,last).some((x,i)=>x>((i&1)===lane?1:2)))throw Error("seed");

function verify(baseline, selected) {
 // baseline carries exact values at fixed sites and the smaller of two allowed values at others.
 const chosen=new Set(selected), t=new Uint8Array(N);
 if(chosen.size!==selected.length)throw Error("duplicate");
 for(const i of selected){
  if(i<B||i>=N-B||change(baseline[i])<=baseline[i])throw Error("noncanonical");
  let a=baseline.slice(i-B,i+B+1), b=a.slice();b[B]=change(b[B]);
  for(let k=1;k<=B;k++){
   let same=true;
   for(let j=0;j<a.length-k;j++){a[j]=Math.abs(a[j]-a[j+1]);b[j]=Math.abs(b[j]-b[j+1]);if(a[j]!==b[j])same=false;}
   if(same){t[i]=k;break;}
  }
  if(!t[i])throw Error("no local coalescence");
 }
 for(const i of selected)for(let d=1;d<=t[i];d++)if(t[i-d]>=d)throw Error("collision");
 let a=baseline.slice();
 for(let k=0;k<=128;k++){
  if(a[0]>1)throw Error("wall");
  if(k===110&&a.some((x,i)=>x>((i&1)?1:2)))throw Error("lane");
  if(k===128){if(a.some(x=>x>1))throw Error("final");break;}
  a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 }
}
const canonical=h.slice();for(const i of sel)canonical[i]=Math.min(h[i],change(h[i]));
verify(canonical,sel);
if(sel.length!==13909||lane!==1||p.at(-1)!==3681151)throw Error("counts");

```
