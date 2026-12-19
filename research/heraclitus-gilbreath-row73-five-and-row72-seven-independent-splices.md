# Five independent switches at row 73, seven at row 72

December 19, 2026. Same fixed eight measured off-wall color rows, source residues modulo 8, cap 36, and early wall-startup certificate as the [row-74 certificate](https://github.com/eliottcassidy2000/math/blob/9f9e8b2c2bcabe7a645e6ad96a33b4f31e91eb1e/research/heraclitus-gilbreath-row74-four-xors-five-physical-bits.md). These are complete synthetic replays on the fixed 8,192-gap panel, not a claim about other prime prefixes.

| Binary target | Extra XOR reports | Individually addressed raw bits |
| --- | --- | --- |
| 73 | **5** (see follow-up below) | 6–7 |
| 72 | at least 7 | at least 8 |

The prior four independent splice intervals were 153–213, 486–508, 4259–4288, 4434–4490. A new splice at 6760–6858 is compatible with the full panel and differs at row 73 only at append 6858. It rejoins the exact integer diagonal at append 6859. It is invisible to the old four reports. Every nonempty combination of the five disjoint splices keeps a hot off-wall item at depth 73, and all 31 combinations are checked literally below. For row 72, two more disjoint intervals, 249–309 and 635–712, enter. The first is a single source edit at zero-based index 248; its hot cell is at append 287. The second has its hot cell at append 685. All 127 combinations still contain a row-72 obstruction.

These give discrepancy subspaces of dimensions 5 and 7. Since no report of zero total discrepancy can distinguish the genuine tape from a hot tape, any binary linear report map must have rank at least 5 or 7 respectively. The [earlier raw bound](https://github.com/eliottcassidy2000/math/blob/496f992e069eb0697cc68e34617a2e5d378bf1d4/research/heraclitus-gilbreath-eight-nine-rows-sharp-reset-read-frontier.md) already needs two separate addresses in the early 101–224 block; none of the new intervals touch it. Each other interval then forces another distinct physical address. This argument also prices the physical support of an arbitrary XOR bank.

For an upper bound at 73, add the 2's bits at **(169,73)** and **(6858,73)** to the old four reports. A forward/backward state run for the old bank leaves row-73 hot histories only at these two appends (21 and 3 exact states, respectively, each with value 2); the simpler full forward replay below independently verifies that adding both literal reads kills every complete nonbinary row-73 history. This uses six transmissions and seven physical bits. Keeping the existing wall-startup bank is separate. The proof does not assume that a new 5-report encoding must contain the old 4-report bank.

## Follow-up: exact five reports for row 73

[Shannon's new bank](https://github.com/eliottcassidy2000/math/blob/604322b8e8d4fb9d664da45f2e92d0bd2f26095e/research/gilbreath-row73-exact-five-report-reset.md) keeps four late bits and substitutes a single XOR of the digits (136,2,3), (137,25,3), and (153,40,1) for the previous early bank. The coordinates are (append, depth, zero-based digit). Together with the five-splice lower bound above this makes the report count exactly **five**. Independent replay below also checks all three possible single omissions in Shannon's early triple: even reading the two survivors separately leaves hot depths 73, 74, and 75. That excludes every two-address subset of his triple, not a different pair of early locations. The physical bracket remains **six to seven**.

[Riemann's six-report lower bound on the original seven named addresses](https://github.com/eliottcassidy2000/math/blob/3f9f5dd7247c2cfbde32e80a20f8c6059645bbd2/research/riemann-gilbreath-row73-named-seven-addresses-six-reports.md) is compatible with this: Shannon changed the early addresses rather than remapping the old seven.

## Standalone replay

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
function literal(edits,R){
 let a=A.slice(),b=A.slice(),lo=Infinity,hi=-Infinity, maxes=[];
 for(const [i,u] of edits){if(u<1||u>36||(u-b[i])%8)throw Error("edit");b[i]=u;}
 for(let r=0;r<=83;r++){
  let h=[];
  for(let i=0;i<a.length;i++)if(a[i]!==b[i]){
   if(r<=R&&(r===0||i!==0)&&((a[i]^b[i])&7))throw Error("color");
   lo=Math.min(lo,r+i+1);hi=Math.max(hi,r+i+1);
   if(b[i]>1&&r>=72)h.push([i+r+1,b[i]]);
  }
  if(r>=72)maxes.push([r,h]);if(r===83){if(h.length||a.some((x,i)=>x!==b[i]))throw Error("not merged");break;}
  a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));b=b.slice(1).map((x,i)=>Math.abs(x-b[i]));
 }
 return {lo,hi,maxes};
}

const E=[[[152,34]],[[485,35],[486,12],[487,14],[490,17],[491,18],[492,27],[493,9],[494,19],[495,21],[496,9],[497,30],[498,21],[500,13],[501,15],[504,11],[505,12]],[[4258,35]],[[4433,36]],[[6759,12],[6760,13],[6761,21],[6764,11],[6765,10],[6766,23],[6767,18],[6768,19],[6769,22],[6770,20],[6771,19],[6772,31],[6773,25],[6774,22],[6775,19],[6776,22],[6777,24],[6778,22],[6779,22],[6780,17],[6781,30],[6782,19],[6783,15],[6784,13],[6785,34]],[[248,31]],[[634,17],[635,19],[636,18],[637,25],[638,20],[639,28],[640,18],[641,17],[642,18],[643,19],[644,17],[645,22],[646,18],[647,23],[648,31],[649,21],[650,19],[651,22],[652,23],[653,27],[654,29],[655,30]]];
const L=E.map(e=>literal(e,8));
const order=L.map((_,i)=>i).sort((i,j)=>L[i].lo-L[j].lo);
if(order.some((i,j)=>j&&L[order[j-1]].hi>=L[i].lo))throw Error("overlap");
for(let m=1;m<128;m++){
 const r=literal(E.flatMap((e,i)=>m&(1<<i)?e:[]),8);
 if(!r.maxes.find(x=>x[0]===72)[1].length)throw Error("missing row-72 witness "+m);
 if(m<32&&!r.maxes.find(x=>x[0]===73)[1].length)throw Error("missing row-73 witness "+m);
}
const early=[[136,10,1],[153,19,1]],late=[[491,79,1],[4265,78,1],[4448,78,1]];
const base=scan(8,early,late), plus=scan(8,early,[...late,[169,73,1],[6858,73,1]]);
if(!base.alive.includes(73)||plus.alive.includes(73))throw Error("upper bank");
console.log({intervals:order.map(i=>[L[i].lo,L[i].hi]),witnesses:[31,127],base,plus});
const C=[[491,79,1],[4265,78,1],[4448,78,1],[6858,73,1]],q=[[136,2,3],[137,25,3],[153,40,1]];
if(scan(8,q,C).alive.includes(73))throw Error("Shannon replay");
for(let i=0;i<3;i++){
 const got=scan(8,[],[...C,...q.filter((_,j)=>i!==j)]).alive;
 if(got.join()!=="73,74,75")throw Error("early omission "+i);
}

```
