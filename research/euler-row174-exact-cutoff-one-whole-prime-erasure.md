# The sharp whole-test-erasure ceiling at eight million is 6,943,751

The 8,388,608 half-gap bands, starting prime 3, and all odd prime tests through **6,943,751** suffice to certify the entire final row 174 when any one selected prime test is erased. No exact gap or endpoint is given. This ceiling is sharp even if the number of tests is unrestricted. It does not solve the smallest possible bank, or establish a zero-lookahead proof at this ceiling.

**Lower witness.** Change zero-based raw gaps 1319937–1319938 from (15,9) to (17,7), replacing 20,831,249 by 20,831,253 = 3 × 6,943,751. This preserves the bands and endpoint. A direct strip replay gives thirteen changed entries in row 174, including 0→8 at 1319773. If the largest selected prime is smaller, losing 3 (or omitting it from the start) lets the bad tape through.

**Upper replay.** The upper band sum caps all positions at 164,310,829, below C² with C=6,943,751. After losing q, a surviving composite is a pure q-power, or q^a times one prime greater than C; two such large prime factors do not fit. For q≥29 the mixed form does not fit either. The [mixed-base powers confluence](https://github.com/eliottcassidy2000/math/blob/a2ecf3e29b49a449abe66868f63c1d2c0041fb64/research/euler-row174-all-prime-powers-row51-confluence.md) handles all these q. For the eight odd primes 3 through 23, the replay below handles every final completion, with no open final excursions. It records 538,889 nonempty joint local options and maximum first agreement 172. It uses the [one-sided live-frontier grouping](https://github.com/eliottcassidy2000/math/blob/dedc6b432106886b5cd396e678736d968ec0ecdb/research/erdos-gilbreath-row110-zero-queries-all-wheel-excursions.md) to keep potentially interacting edits together until their rows agree.

At the sharp ceiling, **172** is the earliest common row under this full bank with one erasure; it need not yet be binary. Delete 3 and change raw gaps 6315056–6315057 from (6,3) to (4,5). This inserts the allowed composite 110,217,567 = 3 × 36,739,189. It makes cells 6315009 and 6315010 of row 171 change from 2 to 0 and rejoins at 172. Direct full-cone replays verify both named lower witnesses, not just their factorization.

```js
function run(){

const N=8388608,E=148948157,D=174,C=6943751,U=164310829,B=32768,Q=[3,5,7,11,13,17,19,23];
const S=new Uint8Array((U>>4)+1),P=new Int32Array(N+1),raw=new Uint8Array(N),sd=new Int8Array(N);S[0]=1;
for(let p=3;p*p<=U;p+=2)if(!(S[p>>4]&(1<<((p>>1)&7))))for(let q=p*p;q<=U;q+=2*p)S[q>>4]|=1<<((q>>1)&7);
const prime=x=>x>=3&&x<=U&&!(S[x>>4]&(1<<((x>>1)&7)));
let k=0;for(let p=3;p<=E;p+=2)if(prime(p))P[k++]=p;
if(k!==N+1||P[N]!==E||!prime(C))throw Error("fixture");
let ub=E;for(let i=0;i<N;i++){const g=raw[i]=(P[i+1]-P[i])/2;if(g>=3)sd[i]=((g-3)&2)?-2:2;if(sd[i]>0)ub+=4;}
if(ub!==U||61*C<=U)throw Error("bound");
function generate(q){
 const powers=new Set();for(let x=q*q;x<=U;x*=q)powers.add(x);
 function ok(x){if(prime(x)||powers.has(x))return true;if(x%q)return false;do{x/=q;}while(x%q===0);return x>C&&prime(x);}
 let active=[],pieces=[],peak=0;
 for(let i=0;i<N;i++){
  const s=sd[i]/2,v=P[i+1],next=[];
  for(const [h,ed] of active){
   if(ok(v+4*h))next.push([h,ed]);
   if(s){const z=h+s;if(!z)pieces.push([...ed,i]);else if(ok(v+4*z))next.push([z,[...ed,i]]);}
  }
  if(s&&ok(v+4*s))next.push([s,[i]]);
  active=next;peak=Math.max(peak,active.length);
 }
 pieces.push(...active.map(x=>x[1]));
 pieces.sort((a,b)=>a[0]-b[0]||a.at(-1)-b.at(-1));
 return {q,pieces,peak,active,k:0,opts:0,groups:0,life:0,w:null,max:0};
}
const families=Q.map(generate);
let base=-1,R=[];
function get(i){const b=i&~(B-1);if(b===base)return;base=b;R=[raw.subarray(b,Math.min(N,b+B+3*D+1))];}
function upto(t){
 while(R.length<=t){const A=R.at(-1),Z=new Uint8Array(A.length-1);for(let j=0;j<Z.length;j++)Z[j]=Math.abs(A[j]-A[j+1]);R.push(Z);}
}
const x=new Uint8Array(2*B),y=x.slice();
function replay(ed,F){
 let a=ed[0],b=ed.at(-1),right=b+2;
 get(Math.max(0,a-D));if(b>=base+R[0].length&&base+R[0].length<N)throw Error("wide edit "+b);
 x.set(raw.subarray(a,b+1));for(const j of ed)x[j-a]+=sd[j];
 for(let t=1;t<=D;t++){
  upto(t);const L=Math.max(0,a-1),U=Math.min(b,N-t-1),A=R[t-1],K=R[t];
  let l=U+1,r=L-1;
  for(let j=L;j<=U;j++){
   const z=Math.abs((j>=a?x[j-a]:A[j-base])-(j<b?x[j+1-a]:A[j+1-base]));y[j-L]=z;
   if(z!==K[j-base]){if(l>U)l=j;r=j;if(j===0&&z>1)throw Error(JSON.stringify({ed,t,z}));}
  }
  if(r<l){if(t>F.life){F.life=t;F.w=ed;}return right;}
  right=Math.max(right,r+t+2);x.set(y.subarray(l-L,r-L+1));a=l;b=r;
 }
 throw Error(JSON.stringify({q:F.q,ed,a,b,v:[...x.subarray(0,b-a+1)]}));
}
for(;;){
 let F=null,j0=Infinity;for(const q of families)if(q.k<q.pieces.length&&q.pieces[q.k][0]<j0){F=q;j0=q.pieces[q.k][0];}
 if(F===null)break;
 const P=F.pieces;let bar=j0+1,opts=[[]],j=F.k;
 for(;j<P.length&&P[j][0]<bar;j++){
  const w=P[j],n=opts.length;for(let i=0;i<n;i++){
   const a=opts[i];if(a.length&&a.at(-1)>=w[0])continue;const b=a.concat(w);
   bar=Math.max(bar,replay(b,F));opts.push(b);
  }
 }
 F.k=j;F.opts+=opts.length-1;F.groups++;F.max=Math.max(F.max,opts.length);
}
return families.map(({pieces,...x})=>x);

}
const a=run();if(a.some(x=>x.active.length)||a.reduce((s,x)=>s+x.opts,0)!==538889||Math.max(...a.map(x=>x.life))!==172)throw Error("census");
console.log(a);
```
