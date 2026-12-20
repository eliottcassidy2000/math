# Cheapest fixed-start periods with two erased reporters and one waived hole

For six actual consecutive-prime windows, one can allow one skipped odd address to remain unresolved after two prime reports are lost, and minimize the product of the chosen primes exactly. The minimum-period and minimum-cutoff objectives now differ in three windows. At **4,771,759,919**, the cheapest period uses **35 reports** through **1,590,586,663**, whereas the smallest cutoff **954,351,991** has a minimum-period bank of **45 reports**. The cheaper-product bank makes +84 its sole singly certified hole, reported by 2687.

## Exact optimizer

For each hole keep the set of selected prime reports. Two erased primes can conceal at most one hole if and only if the following conditions hold.

* With one hole initially unreported, every other hole requires at least three reports. There cannot be two initially unreported holes.
* With all holes initially reported, at most one hole can have a singleton report, because two singletons (even if distinct) can always be jointly erased. If that singleton is prime p, no doublet may include p. Every remaining unordered doublet must occur on at most one hole.

Necessity follows by erasing the singleton(s) and the pair in question. Sufficiency follows by sorting all holes by report-set size: a pair erasure never destroys a set of size at least three.

For the product objective enumerate selections S of *shared primes*: primes that divide more than one skipped integer. Other primes hit just one hole. In the first branch, enumerate the initially unreported hole, then supply every other hole with the cheapest private reports needed for triple coverage. In the second, enumerate the singleton hole or choose none. That fixes its unique reporter (if it is private, choose the cheapest); any other hole whose shared set contains the singleton prime demands triple coverage. For a hole with two shared reports and neither equal to that prime, it may stay as a doublet or purchase its cheapest private backup. In each bucket of identical shared doublets, omit one backup on the most expensive or impossible choice. All other holes buy just enough private primes to reach two reports. Any report set containing a private reporter is unique to its hole, so there are no other duplicated doublets. Also, making the singleton private cannot interfere with any other hole. These decisions minimize the product for each fixed shared choice and marked exception, hence exactly globally.

This extends the [direct two-erasure edge ledger](https://github.com/eliottcassidy2000/math/blob/52224a717d918b9cae744a9906c495d09de8c153/research/weil-gilbreath-two-erasure-fixed-start-edge-frontiers.md) from a cutoff decision to an optimized partial bank. The [atlas repeated-edge budget](https://github.com/eliottcassidy2000/math/blob/ef1b627513fbd9228a67a4105f2ef86400e165f2/research/erdos600-order62-size31-closed-reference-shape-and-matching-cap.md) supplies the idea of counting each named pair rather than pooled doublet totals. The [one-erasure waiver sort](https://github.com/eliottcassidy2000/math/blob/be5cdbf726823f82c0b0a61caf452c5cd33f1905/research/weil-gilbreath-guard-periods-arbitrary-one-erasure-waivers.md) was rank one; here a shared singleton removes a whole star of available doublets. These are divisor certificates at known starts, not frequencies or a bound on prime gaps.

| Start | Cheapest period: reports | Its cutoff | Singleton offset / prime | Reports at cheapest period subject to min cutoff | Min cutoff |
|---:|---:|---:|---:|---:|---:|
| 456792191 | 35 | 152264093 | 62 / 29 | 35 | 152264093 |
| 4771759919 | 35 | 1590586663 | 84 / 2687 | 45 | 954351991 |
| 591027781433 | 42 | 84432540217 | 20 / 11027 | 42 | 84432540217 |
| 1311466727 | 31 | 145718527 | 2 / 269 | 42 | 62450797 |
| 5658477233 | 25 | 1131695447 | 48 / 41 | 30 | 808353899 |
| 4034348767 | 25 | 1344782927 | 36 / 577 | 25 | 1344782927 |

The replay checks all marked primes and skipped addresses, recomputes the whole objective and directly tries all erased pairs on every improving witness. It also checks 80 small random incidence boards against exhaustive report subsets.

```js
const period=B=>B.reduce((v,x)=>v*BigInt(x),2n);
function opt(Q,H,cut=Infinity){
 Q=Q.map(L=>L.filter(p=>p<=cut));
 const P=[...new Set(Q.flat())].sort((a,b)=>a-b),S=P.filter(p=>Q.filter(L=>L.includes(p)).length>1);
 const A=Q.map(L=>L.filter(p=>!S.includes(p)));
 let top=null;
 function test(curr,waived,singleton){
  const v=period(curr);if(top&&v>=top.v)return;
  const R=Q.map(L=>L.filter(p=>curr.includes(p)));
  const T=[...curr,0,-1];let max=0;
  for(let i=0;i<T.length;i++)for(let j=i+1;j<T.length;j++)max=Math.max(max,R.filter(L=>L.every(p=>p===T[i]||p===T[j])).length);
  if(max>1||R.filter(L=>!L.length).length!==+(waived>=0)||R.filter(L=>L.length===1).length!==+(singleton>=0))throw Error("bank");
  top={v,curr:[...curr].sort((a,b)=>a-b),waived:waived>=0?H[waived]:null,singleton:singleton>=0?[H[singleton],R[singleton][0]]:null,max};
 }
 for(let mask=0;mask<2**S.length;mask++){
  const bank=S.filter((_,i)=>mask>>i&1),I=Q.map(L=>L.filter(p=>bank.includes(p)));
  // No initial waiver; at most one singleton.
  for(let t=-1;t<H.length;t++){
   if(t>=0&&(I[t].length>1||I[t].length+A[t].length<1))continue;
   const q=t<0?null:I[t][0]??A[t][0],C=[...bank],bin=new Map();let ok=true;
   for(let j=0;j<H.length;j++){
    const W=I[j],k=W.length,N=A[j];
    if(j===t){if(!k)C.push(q);continue;}
    const need=W.includes(q)?3:2;
    if(k+N.length<need){ok=false;break}
    if(k===2&&need===2){const key=W.join();if(!bin.has(key))bin.set(key,[]);bin.get(key).push(N[0]??Infinity);}
    else C.push(...N.slice(0,Math.max(0,need-k)));
   }
   if(!ok)continue;
   for(const L of bin.values()){L.sort((a,b)=>a-b);L.pop();if(L.includes(Infinity)){ok=false;break}C.push(...L);}
   if(ok)test(C,-1,t);
  }
  // One initial waiver: every other hole needs three reports.
  const need=I.flatMap((L,i)=>L.length+A[i].length<3?[i]:[]);
  if(need.length>1)continue;
  for(let t=0;t<H.length;t++)if(!I[t].length&&(!need.length||need[0]===t)){
   const C=[...bank];for(let j=0;j<H.length;j++)if(j!==t)C.push(...A[j].slice(0,Math.max(0,3-I[j].length)));
   test(C,t,-1);
  }
 }
 return top&&{...top,v:String(top.v),size:top.curr.length,cut:top.curr.at(-1)||1};
}
const A=[[456792191,"45154515673"],[4771759919,"64272427246"],[591027781433,"765154515673"],[1311466727,"373215181518"],[5658477233,"345154515"],[4034348767,"515451545"]];
function frontier(n,w){
 const Z=[0];for(let x of w)Z.push(Z.at(-1)+2*+x);const H=Array.from({length:Z.at(-1)/2-1},(_,i)=>2*i+2).filter(x=>!Z.includes(x));
 const f=v=>{const F=[];for(let d=3;d*d<=v;d+=2)if(v%d===0){F.push(d);do v/=d;while(v%d===0);}if(v>1)F.push(v);return F;};
 if(Z.some(h=>f(n+h).join()!=String(n+h)))throw Error("marked composite");
 const Q=H.map(h=>f(n+h));if(Q.some((L,i)=>L.includes(n+H[i])))throw Error("unmarked prime");
 return {n,H,Q};
}
const W=A.map(x=>frontier(...x));
const expected=[[35,152264093,62,29,35,152264093],[35,1590586663,84,2687,45,954351991],[42,84432540217,20,11027,42,84432540217],[31,145718527,2,269,42,62450797],[25,1131695447,48,41,30,808353899],[25,1344782927,36,577,25,1344782927]];
for(let i=0;i<W.length;i++){
 const {H,Q}=W[i], e=expected[i], a=opt(Q,H), b=opt(Q,H,e[5]);
 if(String([a.size,a.cut,...a.singleton,b.size,e[5]])!==String(e)||
    opt(Q,H,e[5]-1)!==null||opt(Q,H,e[5]).cut!==e[5])throw Error("frontier");
 console.log(W[i].n,a,b);
}
let seed=27;
const rand=()=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return seed>>>16};
for(let i=0;i<80;i++){
 const P=[3,5,7,11,13,17,19],H=[0,1,2,3,4],Q=H.map(()=>P.filter(()=>rand()%2===0));
 let b=null;
 for(let mask=0;mask<128;mask++){
  const B=P.filter((_,j)=>mask>>j&1),K=Q.map(L=>L.filter(x=>B.includes(x))),X=[...B,0,-1];
  if(!X.some((p,i)=>X.slice(i+1).some(q=>K.filter(L=>L.every(d=>d===p||d===q)).length>1))){
    const v=period(B);if(b==null||v<b)b=v;
  }
 }
 if((opt(Q,H)?.v??null)!==(b==null?null:String(b)))throw Error("toy");
}
```

## Complete cutoff-versus-product frontiers

The three two-point tradeoffs in the table hide **no intermediate Pareto point**. For each window, between its first viable cutoff and the cutoff of the globally least-period bank, there are only the following actual factor primes:

- 456792191: 152264093 (35 reports)
- 4771759919: 954351991 (45 reports) → 1590586663 (35 reports)
- 591027781433: 84432540217 (42 reports)
- 1311466727: 62450797 (42 reports) → 145718527 (31 reports)
- 5658477233: 808353899 (30 reports) → 1131695447 (25 reports)
- 4034348767: 1344782927 (25 reports)

Every displayed point changes the period strictly, and no cutoff between them adds a report. Larger cutoffs cannot improve upon the global optimum. Append this to the replay above to check the complete lists of factor primes and strict improvements:

```js
const front=[[152264093],[954351991,1590586663],[84432540217],[62450797,145718527],[808353899,1131695447],[1344782927]];
for(let i=0;i<W.length;i++){
 const {Q,H}=W[i], lo=expected[i][5],a=opt(Q,H);
 const P=[...new Set(Q.flat())].filter(p=>p>=lo&&p<=a.cut).sort((x,y)=>x-y);
 if(String(P)!==String(front[i]))throw Error("cutoff list");
 let last=null;
 for(const p of P){const t=BigInt(opt(Q,H,p).v);if(last!=null&&t>=last)throw Error("not a strict improvement");last=t;}
}
```
