# The metric skip certifies the measured Gilbreath panel with 16 gap reads

On the 8,192 consecutive-prime half-gap panel from 3 to 84,053, the sign-safe metric skip certifies **all 8,191 later wall depths with 16 exact individual gaps, no prime anchors**, the supplied mod-eight triangle colors, and common source cap 36. The 16 zero-based gap positions are

    0, 1, 2, 7, 9, 14, 19, 22, 38, 51, 82, 101, 230, 460, 572, 1286.

The retained bank is inclusion-minimal for this specific observer: taking away any retained read makes the observer fail on a named wall depth. This is not a global lower bound over other banks and does not derive the colors from primes.

## Incremental deletion

Start with the [93-read bank](https://github.com/eliottcassidy2000/math/blob/ae3563fcd574f538beea2df0e22e50c390d9fd6b/research/littlewood-gilbreath-metric-skip-93-gap-only-certificate.md). Use exactly its one-row oriented bound and its two-row metric bound, with no peak refinement or assumed equality. A deletion replaces one exact source cap by the largest value in its residue class allowed by the common cap. Composing max, min, subtraction of fixed lower bounds, and rounding down gives a nondecreasing map of the incoming upper caps (the residue colors stay fixed). Thus a failed deletion cannot become possible after more deletions.

Try **every** current-bank source in reverse order of the original list, rather than stopping at the first failed deletion. For each attempt, update only the intervals touched by changes one row and two rows earlier. A change at position i can reach i and i−1 after one row, or i and i−2 by the metric skip after two rows. Two consecutive unchanged rows stop the update. If a wall cap exceeds one, log its depth and restore the old values; otherwise keep the deletion. The original 93-bank observer first reaches a fully binary row at depth 2,937. In the final 16-bank replay the first fully binary row is depth 4,376. Every wall depth before and after is checked, rather than using the reset to choose the reads.

## Replay

The script reconstructs the measured colors from the actual prime gaps, rebuilds the original ordered bank, runs the incremental deletions and then checks every cap against a full recurrence pass. The output lists the retained addresses with the first failing wall depth at the time each deletion was tried. Monotonicity preserves each of those failures in the final bank. The stored cap table uses bytes; initial caps are at most 36 and no individual bound can exceed the maximum source cap.
```js
const K=8192,p=[],is=new Uint8Array(85000);
for(let n=2;n<is.length&&p.length<K+2;n++)if(!is[n]){p.push(n);for(let j=n*n;j<is.length;j+=n)is[j]=1;}
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2)), H=Math.max(...a);
const ar=a.slice(), rows=[Uint8Array.from(a,x=>x&7)];
for(let t=1;t<K;t++){const row=new Uint8Array(K-t);for(let i=0;i<K-t;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);row[i]=ar[i]&7;}rows.push(row);}
const stats=[];
for(const M of [8]){
 const mask=M-1, A=new Int16Array(K).fill(30000);
 for(let t=K-1;t>=1;t--){
 const r=rows[t],s=rows[t-1]; A[0]=Math.min(A[0],Math.floor((1-(r[0]&mask))/M));let prev=30000;
 for(let i=0;i<r.length;i++){
 let aa=s[i]&mask,bb=s[i+1]&mask,c=r[i]&mask,b=A[i];
 A[i]=Math.min(prev,((aa-bb)&mask)===c?b+(c+bb-aa)/M:30000);
 prev=((bb-aa)&mask)===c?b+(c+aa-bb)/M:30000;
 } A[r.length]=prev;
 }
 const need=[],fail=[];for(let i=0;i<K;i++){
 if(Math.floor(a[i]/M)>A[i])fail.push(i);
 if(Math.floor((H-(a[i]&mask))/M)>A[i])need.push(i);
 }
 stats.push({need,A});
}

const {need,A}=stats[0], read=new Uint8Array(K);
const peel=need.slice().sort((i,j)=>(Math.floor(a[i]/8)-A[i])-(Math.floor(a[j]/8)-A[j])||i-j);

function at(t,i,U){
 const a=rows[t-1][i],b=rows[t-1][i+1],c=rows[t][i],P=U[t-1];
 let w=Math.max(((a-b)&7)===c?P[i]-b-(t===1&&!b?8:0):-1000,((b-a)&7)===c?P[i+1]-a-(t===1&&!a?8:0):-1000);
 if(t>1){
  const g=rows[t-2],Q=U[t-2],x=g[i],y=g[i+2];
  const z=Math.max(Q[i]-y-(t===2&&!y?8:0), Q[i+2]-x-(t===2&&!x?8:0));
  w=Math.min(w,z-((z-c)&7));
 }
 return w;
}
const bank=peel.slice(129), base=new Set(bank), blank=i=>H-((H-rows[0][i])&7);
const U=rows.map(r=>new Uint8Array(r.length));
for(let i=0;i<K;i++)U[0][i]=base.has(i)?a[i]:blank(i);
let initReset=0;
for(let t=1;t<K;t++){
 let cap=0;
 for(let i=0;i<K-t;i++){let z=at(t,i,U);if(z<rows[t][i])throw ["invalid",t,i,z];U[t][i]=z;cap=Math.max(cap,z);}
 if(U[t][0]>1)throw ["baseline fails",t];
 if(!initReset&&cap<=1)initReset=t;
 if(initReset){for(let k=t+1;k<K;k++)U[k].set(rows[k]);break;}
}
function attempt(j){
 let lo=j,hi=j, l2=K,h2=-1, failure=0, changes=0;
 const logs=[[0,j,U[0][j]]]; U[0][j]=blank(j);
 for(let t=1;t<K;t++){
  const x=Math.max(0,Math.min(lo-1,l2-2)),y=Math.min(K-t-1,Math.max(hi,h2));
  let m=K,n=-1;
  for(let i=x;i<=y;i++){
    const old=U[t][i],next=at(t,i,U);
    if(next<old)throw ["decrease",j,t,i];
    if(next===old)continue;
    if(i===0&&next>1){failure=t;break;}
    logs.push([t,i,old]);U[t][i]=next;m=Math.min(m,i);n=i;changes++;
  }
  if(failure)break;
  if(n<0&&hi<0)break;
  l2=lo;h2=hi;lo=m;hi=n;
 }
 if(failure)for(let k=logs.length-1;k>=0;k--){const [t,i,v]=logs[k];U[t][i]=v;}
 return {failure,changes};
}
const removed=[], pinned=[], work={cells:0};
for(const j of bank.slice().reverse()){
 const r=attempt(j);work.cells+=r.changes;
 if(!r.failure)removed.push(j);else pinned.push([j,r.failure]);
}
let lastHot=0;for(let t=1;t<8192;t++)if(U[t].some(x=>x>1))lastHot=t;
let check=0;
for(let t=1;t<K;t++){
 for(let i=0;i<K-t;i++)if(at(t,i,U)!==U[t][i])throw ['replay',t,i];
 if(U[t][0]>1)throw ['wall',t];
 check++;
}
console.log({initReset,finalReset:lastHot+1,have:pinned.length,removed,pinned,work,check});

```
