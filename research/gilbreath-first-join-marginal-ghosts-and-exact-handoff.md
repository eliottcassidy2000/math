# Gilbreath synchronization: pointwise bounds can lag by a factor of 100

The [exact 353917 experiment](https://github.com/eliottcassidy2000/math/blob/6122a6410e9be6044752aaaab741512ac00faac5/research/weil-gilbreath-first-touching-join-twenty-append-synchronization.md) fixes the parity and the full last-height skyline of the old right edge. Its 180000 integer lifts reach the same full right edge after **20** supplied consecutive-prime appends. The lifts are integer models; only the driver and the original edge are from primes.

**Independent coordinate domains still fail to certify the reset at append 2000.** A hybrid can replace the exact joint state with independent domains at append **17** and nevertheless certify the true reset at 20. Among handoffs that compute the joint state to a single checkpoint and then discard all correlations, 17 is the earliest checkpoint that proves the reset at 20.

## Propagation model

For an input coordinate with known parity, store its possible values as a step-two interval. Updating one grid cell merges a left domain \([a,b]_2\) and an upper domain \([c,d]_2\). Their independent differences give exactly \([L,U]_2=[a-d,b-c]_2\). If both endpoints are nonnegative, keep that interval; if both are nonpositive, reflect it. Otherwise the absolute values have interval \([L\bmod2,\max(-L,U)]_2\). In particular this is *exact set arithmetic for independent inputs*. Tracking complete one-site sets rather than endpoints does not repair anything: all the sets in the independent sweep are already full parity intervals. The overcount occurs because two parents can encode some of the same original unknown coordinates.

Use the literal next prime half-gap at every left edge. A prefix computation is exact for this abstract rule, because no cell depends on anything to its right.

| Appends | Prime | First ambiguous depth | Last in tested prefix | Number of ambiguous cells in prefix | Domain at first |
|---:|---:|---:|---:|---:|:---|
|20|354149|23|64|42|{1,3}|
|200|356453|351|414|64|{0,2}|
|500|360391|928|994|67|{0,2}|
|1000|366829|1964|2025|62|{0,2}|
|2000|379849|3942|4086|145|{0,2}|

At 20 the first abstract domain is \(\{1,3\}\), though the true joint model has one value. At 2000 it is \(\{0,2\}\). This obstructs this particular abstract certifier, not a bound on the true primes or the true integer dynamics. A singleton global abstract state would remain singleton under all later fixed inputs, so a nontrivial prefix at 2000 also excludes any earlier global abstract reset.

## The earliest exact-to-marginal checkpoint

For each checkpoint 0 through 20, replay the true lift family up to that checkpoint, then take each coordinate's exact parity hull and propagate just these hulls to time 20. The numbers of still-ambiguous cells at time 20 are:
\[
42,42,42,29,27,20,20,20,20,14,14,14,14,14,14,14,14,0,0,0,0.
\]
At checkpoint 17 the only uncertain cells are 19 in \(\{0,2\}\), 21 in \(\{0,2\}\), and 22 in \(\{1,3\}\). Their independent product is already strong enough. The projected uncertainty narrows to one cell at 23, then one at 24, then vanishes. This pinpoints where forgetting the joint state becomes safe for this input, without claiming that those three marginal domains can themselves be regenerated from the old cap or skyline.

The replay checks the exact horizon on the first 120 columns; it verifies that the far boundary is binary at every abstract stage. Beyond that boundary the old tail is binary and identical for every lift, and the known boundary parity fixes the continuation. Thus the positive conclusion is for the entire edge, not just the displayed prefix.

## Replay

~~~js

const T=2000,target=353917,N=380000,c=new Uint8Array(N+1),p=[];
for(let n=2;n<=N;n++)if(!c[n]){if(n>2)p.push(n);for(let j=n*n;j<=N;j+=n)c[j]=1;}
const k=p.indexOf(target);if(k<0||k+T>=p.length)throw Error('range');
const M=8192;let a=new Int16Array(M),b=new Int16Array(M);
for(let i=1;i<=k;i++){b[0]=(p[i]-p[i-1])/2;for(let j=1;j<Math.min(i,M);j++)b[j]=Math.abs(b[j-1]-a[j-1]);[a,b]=[b,a];}
const old=Array.from(a),gaps=p.slice(k+1,k+T+1).map((q,j)=>(q-p[k+j])/2);
const L=[];old.forEach((v,i)=>{for(let h=2;h<=v;h++)L[h]=i;});
if(L.slice(2).join()!=="13,11,10,7,6,6,6")throw Error('sky');
const D=old.slice(0,L[2]+1).map((v,i)=>Array.from({length:1+Math.max(1,...L.map((j,h)=>j>=i?h:0).filter(x=>x!==undefined))},(_,j)=>j).filter(w=>w%2===v%2&&L.every((j,h)=>((j!==i||w>=h)&&(j>=i||w<h)))));

function step(g, lo, hi) {
 const a=new Int16Array(lo.length), b=new Int16Array(lo.length);
 a[0]=b[0]=g;
 for(let j=1;j<a.length;j++){
   const l=a[j-1]-hi[j-1], u=b[j-1]-lo[j-1];
   if(l>=0){a[j]=l;b[j]=u;}
   else if(u<=0){a[j]=-u;b[j]=-l;}
   else{a[j]=l&1;b[j]=Math.max(-l,u);}
 }
 return [a,b];
}
const initial=[new Int16Array(old),new Int16Array(old)];
for(let j=0;j<D.length;j++){initial[0][j]=D[j][0];initial[1][j]=D[j].at(-1);}
const select=[20,200,500,1000,2000], long=[];
let state=initial;
for(let i=0;i<T;i++){
 state=step(gaps[i],...state);
 const [a,b]=state;
 const changed=Array.from(a).flatMap((v,j)=>v!==b[j]?[j]:[]);
 if(!changed.length)throw Error(["unexpected early interval collapse",i+1]);
 if(select.includes(i+1)){
  const f=changed[0];
  long.push([i+1,p[k+i+1],f,changed.at(-1),changed.length,[a[f],b[f]]]);
 }
}
if(JSON.stringify(long)!==JSON.stringify([[20,354149,23,64,42,[1,3]],[200,356453,351,414,64,[0,2]],[500,360391,928,994,67,[0,2]],[1000,366829,1964,2025,62,[0,2]],[2000,379849,3942,4086,145,[0,2]]]))throw Error("long audit");

const B=120, R=20;
const MIN=Array.from({length:R},()=>new Int16Array(B).fill(32767));
const MAX=Array.from({length:R},()=>new Int16Array(B));
const parity=[old.slice(0,B).map(x=>x&1)];
for(let i=0;i<R;i++){
 const q=[gaps[i]&1];
 for(let j=1;j<B;j++)q[j]=q[j-1]^parity[i][j-1];
 parity.push(q);
}
const inputs=old.slice(0,B),A=new Int16Array(B),C=new Int16Array(B);
let checked=0;
function exact(){
 checked++;
 let hot=D.length, a=A,b=C;
 for(let j=0;j<hot;j++)a[j]=inputs[j];
 for(let i=0;i<R;i++){
  let x=gaps[i], next=x>1?1:0;
  b[0]=x;
  for(let j=1;j<B&&(j<=hot||x>1);j++){
    x=Math.abs(x-(j-1<hot?a[j-1]:parity[i][j-1]));
    b[j]=x;
    if(x>1)next=j+1;
  }
  if(next>=B-1)throw Error(["open exact boundary",i]);
  for(let j=0;j<B;j++){
   const v=j<next?b[j]:parity[i+1][j];
   if(v<MIN[i][j])MIN[i][j]=v;
   if(v>MAX[i][j])MAX[i][j]=v;
  }
  [a,b]=[b,a];hot=next;
 }
}
function recurse(j){
 if(j===D.length){exact();return;}
 for(const x of D[j]){inputs[j]=x;recurse(j+1);}
}
recurse(0);
if(checked!==180000)throw Error("lift count");
const counts=[];
for(let cut=0;cut<=R;cut++){
 let s=cut?[MIN[cut-1],MAX[cut-1]]:initial.map(a=>a.slice(0,B));
 for(let i=cut;i<R;i++){
   s=step(gaps[i],...s);
   if(s[1].at(-1)>1)throw Error(["open interval boundary",cut,i+1]);
 }
 counts.push(Array.from(s[0]).filter((v,j)=>v!==s[1][j]).length);
}
if(counts.join()!=="42,42,42,29,27,20,20,20,20,14,14,14,14,14,14,14,14,0,0,0,0")throw Error(counts);
console.log(long,counts);

~~~
