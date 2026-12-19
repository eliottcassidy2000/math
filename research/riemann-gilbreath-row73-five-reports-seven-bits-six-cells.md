# Row 73: five reports need seven digits, or six whole cells

On the fixed eight-row Gilbreath observation panel, [Noether's bank](https://github.com/eliottcassidy2000/math/blob/604322b8e8d4fb9d664da45f2e92d0bd2f26095e/research/gilbreath-row73-exact-five-report-reset.md) gives the clean XOR optimum of five reports. With five transmissions, **seven physical bit addresses are necessary and sufficient**, even if they can move anywhere in the finite off-wall array. If a physical read reveals an entire integer cell and a report may combine several digits from it, the exact cost is **six cells**.

Keep Noether's four late literal bits at (491,79), (4265,78), (4448,78), and (6858,73), all the 2's digit. Replace the early XOR with the 2's and 16's digits of (153,17), plus the 16's digit of (153,39). Three digit inputs lie in just two cells. The full-panel replay proves row 73 resets.

## Why a smaller support cannot work 

The four late splices from [Heraclitus's lower bound](https://github.com/eliottcassidy2000/math/blob/9e20032440601081e47b8d0e8b4f1cba0119ab27/research/heraclitus-gilbreath-row73-five-and-row72-seven-independent-splices.md) are disjoint. Their four output discrepancies must be independent in any successful five-report packet: otherwise a nonempty combination produces zero output and still has a nonbinary row-73 entry. This also forces one physical read in each late region.

Nine explicit additional bad tapes differ only in appends 101–224. Each can be combined with any subset of the four late splices. In the one-dimensional quotient of the five reports by the late output span, therefore, each of the nine early discrepancy vectors must map to 1. With only six digit addresses the quotient can use at most two early digits. The 40 observed digit signatures including zero contain no complementary pair, so this is impossible. Likewise, no one cell's digits span the all-one signature, excluding five whole-cell reads. All witnesses agree with the first 100 source values and the true integer array outside their respective append intervals, including the entire row 83 and therefore every subsequent row. Independent concatenation preserves all discrepancies via the exact diagonal states.

This is a finite measured-input result, not a proof of the infinite conjecture.

## Replay

```js
function panel(){
 const p=[], s=new Uint8Array(90000);
 for(let k=2;p.length<8194;k++)if(!s[k]){p.push(k);for(let i=k*k;i<s.length;i+=k)s[i]=1;}
 return p.slice(2).map((q,i)=>(q-p[i+1])/2);
}
const A=panel();const depth=83;
const di=(v,u)=>{let d=[u];for(let i=0;i<Math.min(v.length,depth);i++)d.push(Math.abs(d[i]-v[i]));return d;};
const T=[[]];for(const u of A)T.push(di(T.at(-1),u));
const code=d=>String.fromCharCode(...d);



function scan(C,early,late){
 const E=new Map();for(const [n,j,b] of early){if(!E.has(n))E.set(n,[]);E.get(n).push([j,b]);}
 const L=new Map();for(const [n,j,b] of late){if(!L.has(n))L.set(n,[]);L.get(n).push([j,b]);}
 const end=Math.max(0,...E.keys());let S=[{d:[],p:0,h:0}],seen=0;
 for(let n=1;n<=8192;n++){
   const a=T[n],Q=new Map();
   for(const s of S)for(let u=a[0]%8||8;u<=36;u+=8){
     const f=di(s.d,u);
     if(f.some((z,j)=>j>0&&j<=C&&j!==n-1&&((z^a[j])&7)))continue;
     if((L.get(n)??[]).some(([j,b])=>(f[j]^a[j])&(1<<b)))continue;
     let p=s.p;for(const [j,b] of E.get(n)??[])p^=((f[j]^a[j])>>b)&1;
     if(n===end&&p)continue;
     let h=s.h;
     for(let r=73;r<=76;r++)if(r<n-1&&f[r]>1)h|=1<<(r-73);
     const k=code(f)+"|"+p,o=Q.get(k);if(o)o.h|=h;else Q.set(k,{d:f,p,h});
     seen|=h;
   }
   S=[...Q.values()];if(!S.length)throw Error("actual tape lost");
 }
 const decode=h=>[73,74,75,76].filter((r,i)=>h&(1<<i));
 return {seen:decode(seen),alive:decode(S.reduce((q,s)=>q|s.h,0))};
}

const E=[[[152,34],[203,1],[204,9],[205,10],[206,11],[207,9],[208,11],[209,10],[210,9],[211,10]],[[112,30],[113,29],[203,1],[204,9],[205,10],[206,11],[207,9],[208,11],[209,10],[210,9],[211,10]],[[112,14],[113,13],[152,34],[203,1],[204,9],[205,10],[206,11],[207,9],[208,11],[209,10],[210,9],[211,10]],[[112,22],[113,21],[152,34],[203,1],[204,9],[205,10],[206,11],[207,9],[208,11],[209,10],[210,9],[211,10]],[[112,30],[113,29],[152,18],[203,1],[204,9],[205,10],[206,11],[207,9],[208,11],[209,10],[210,9],[211,10]],[[112,30],[113,29],[152,34],[203,1],[204,9],[205,10],[206,11],[207,9],[208,11],[209,10],[210,9],[211,10]],[[112,30],[113,29],[135,15],[136,13],[137,14],[139,13],[143,13],[144,15],[148,15],[152,18],[203,1],[204,9],[205,10],[206,11],[207,9],[208,11],[209,10],[210,9],[211,10]],[[135,15],[136,13],[137,14],[139,13],[143,13],[144,15],[148,15],[152,34],[203,1],[204,9],[205,10],[206,11],[207,9],[208,11],[209,10],[210,9],[211,10]],[[112,30],[113,29],[135,15],[136,13],[137,14],[139,13],[143,13],[144,15],[148,15],[152,34],[203,1],[204,9],[205,10],[206,11],[207,9],[208,11],[209,10],[210,9],[211,10]]], L=[[[485,35],[486,12],[487,14],[490,17],[491,18],[492,27],[493,9],[494,19],[495,21],[496,9],[497,30],[498,21],[500,13],[501,15],[504,11],[505,12]],[[4258,35]],[[4433,36]],[[6759,12],[6760,13],[6761,21],[6764,11],[6765,10],[6766,23],[6767,18],[6768,19],[6769,22],[6770,20],[6771,19],[6772,31],[6773,25],[6774,22],[6775,19],[6776,22],[6777,24],[6778,22],[6779,22],[6780,17],[6781,30],[6782,19],[6783,15],[6784,13],[6785,34]]];
function literal(C){
 const edits=new Map(C);
 let a=A.slice(),b=A.map((v,i)=>edits.get(i)??v),lo=Infinity,hi=0,hot=false;
 const dif=new Map();
 for(let r=0;r<=83;r++){
  for(let i=0;i<a.length;i++){
   const n=i+r+1,z=a[i]^b[i];
   if(z){
    if((r===0&&(b[i]<1||b[i]>36))||r===83||(r<=8&&(i||!r)&&(z&7)))throw Error("held inputs");
    lo=Math.min(lo,n);hi=Math.max(hi,n);
    if(r&&i)dif.set(n*84+r,z);
   }
   if(r===73&&i>0&&b[i]>1)hot=true;
  }
  a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));b=b.slice(1).map((v,i)=>Math.abs(v-b[i]));
 }
 if(!hot)throw Error("splice has no hot row-73 entry");
 return {lo,hi,dif};
}
const early=E.map(literal),late=L.map(literal);
if(early.some(x=>x.lo<101||x.hi>224)||
   late.map(x=>[x.lo,x.hi].join(":")).join()!=="486:508,4259:4288,4434:4490,6760:6858")
 throw Error("splice regions overlap");
const full=(1<<early.length)-1,columns=new Map();
early.forEach(({dif},k)=>{for(const [a,z] of dif){
 if(!columns.has(a))columns.set(a,new Uint16Array(6));
 for(let j=1;j<=5;j++)if(z>>j&1)columns.get(a)[j]|=1<<k;
}});
const signs=new Set([0]);for(const x of columns.values()){
 let span=new Set([0]);for(const v of x){signs.add(v);span=new Set([...span,...[...span].map(y=>y^v)]);}
 if(span.has(full))throw Error("single integer cell can separate");
}
if(signs.size!==40||[...signs].some(v=>signs.has(v^full)))throw Error("a two-digit XOR survives");
const checked=scan(8,[[153,17,1],[153,17,4],[153,39,4]],[[491,79,1],[4265,78,1],[4448,78,1],[6858,73,1]]);
if(checked.alive.includes(73))throw Error("six-cell upper packet fails");
```
