# One existing color column replaces the extra row-81 bit; two bits are sharp at rows 78–80

December 19, 2026. On the 8,192-gap Gilbreath panel, **row 81 is already binary with no extra reset bit**. The only nonbinary candidates at that row cannot continue one append under the *already supplied* colors. Also, **two additional raw off-wall bits are necessary and sufficient for each of rows 78, 79 and 80**. One fixed pair works for all three. These statements hold either with thirteen supplied off-wall mod-8 rows or with twelve rows and the [one startup bit at depth 13, append 29](https://github.com/eliottcassidy2000/abstract-structures/blob/922f84582a713795b392ac46e2cfabfaae7423d2/abstract-concepts/gilbreath-nine-wheel-predicates-thirteen-rows-full-binary-reset.md#addendum-one-bit-replaces-the-thirteenth-row). The eight early wheel predicates are still used to certify the wall through depth 83, as in the [reference startup](https://github.com/eliottcassidy2000/math/blob/15dc311a5ebd07b4bc7f461fe4be66e0eea3ce17/research/riemann-gilbreath-eight-wheel-thirteen-rows-full-reset.md). No wheel tests are needed for either of the off-wall scans below.

## Why the prefix obstruction disappears

Littlewood's [one-bit forward certificate](https://github.com/eliottcassidy2000/math/blob/a3ad5400ce392156306b5e56c8ab00b44860a0e8/research/littlewood-gilbreath-eight-wheel-tests-at-fifteen-rows.md#one-later-bit-advances-the-first-certified-full-row-reset) correctly finds a height-2 candidate at append 1105. Retaining the entire right diagonal through depth 83 gives just one state with a height above one anywhere at depths 80–82 at that append. At append 1106, the source residue allows 3, 11, 19, 27, 35. All fail the previously supplied off-wall colors: for instance depth 7 rejects 3, depth 4 rejects 11,19,27, and depth 1 rejects 35. Hence the candidate is valid as a forward prefix but cannot occur in a consistent whole panel. No additional data were read to eliminate it. Appends 486 and 490 (depth 78), and append 491 (depth 79), are killed in the same way by looking no farther than append 492.

## Exact two-bit budget for depth 78, 79 and 80

Measure the 2's bits at **depth 78, append 4265** and **depth 78, append 4448**. Equivalently their zero-based columns are **4186** and **4369**. The exact scan plus the short continuation checks then clears every off-wall value at depths 78–80. Together with the existing wall check this certifies a full binary row and its subsequent XOR tail.

The lower bound is global rather than a statement about forward states. There are two full alternative input tapes, both equal to the actual tape except for one entry:

| Zero-based source index | Original → replacement | All changed addresses lie at these appends | Witnessed hot rows |
|---:|---:|---:|---|
| 4258 | 27 → 35 | 4259–4288 | 78, 79, 80 |
| 4433 | 12 → 36 | 4434–4490 | 78, 79, 80 |

Both satisfy the same source and off-wall residues, cap, startup bit, and eight wheel predicates; their edits occur long after the wheel. Both have exactly the actual row 83, so all deeper rows also agree. Through row 83 the verifier compares actual integer values, not merely residues. Since the two altered regions have disjoint append intervals, **any one raw cell read, even an entire integer cell rather than one of its bits, leaves at least one witness**. This does not lower-bound a joint query combining cells from different append intervals. Zero reads are therefore impossible at row 80, and hence also at any earlier row (an earlier binary row would force row 80 to be binary). The minimum here is for reset bits over either fixed startup/color input; it does not optimize the earlier measurements or claim an infinite-prime result.

## Exact JavaScript replay of the new part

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


const bank=[[4265,78,1],[4448,78,1]]; // append, depth, base-2 digit index
function scan(extra,thin) {
 const filters=new Map(extra.map(([n,r,b])=>[n,[r,b]])), observed=thin?12:13;
 function successors(n,d){
   const a=T[n],out=[];
   for(let u=a[0]%8||8;u<=36;u+=8){
     const f=di(d,u);
     if(thin&&n===29&&((f[13]^a[13])&2))continue;
     if(filters.has(n)){const [r,b]=filters.get(n);if((f[r]^a[r])&(1<<b))continue;}
     if(f.some((z,j)=>j&&j<=observed&&n!==j+1&&((z-a[j])&7)))continue;
     out.push(f);
   }
   return out;
 }
 function advance(n,live){
   const next=new Map();
   for(const d of live)for(const f of successors(n,d))next.set(code(f),f);
   return [...next.values()];
 }
 const hot=Array.from({length:84},()=>[]), traces=[];
 let live=[[]];
 for(let n=1;n<=8192;n++){
   live=advance(n,live);if(!live.length)throw Error("true tape lost");
   for(let r=78;r<=83&&r<n-1;r++){
     const hotStates=live.filter(d=>d[r]>1);
     if(!hotStates.length)continue;
     hot[r].push(n);
     if(n===486||n===490||n===491||n===1105){
       let x=hotStates;const counts=[x.length];
       for(let j=n+1;j<=n+8&&x.length;j++){x=advance(j,x);counts.push(x.length);}
       if(x.length)throw Error("hot state did not die: "+[r,n]);
       traces.push([r,n,n+counts.length-1,counts]);
     }
   }
 }
 return {hot:hot.slice(78),traces};
}
function witness(index,u,targets){
 let x=A.slice(), y=A.slice(), lo=Infinity,hi=-Infinity;
 const got=[];y[index]=u;
 if(u<1||u>36||(u-x[index])%8)throw Error("bad edit");
 for(let r=0;r<=83;r++){
  for(let i=0;i<x.length;i++)if(x[i]!==y[i]){
   if(r<=13&&i>0&&((x[i]^y[i])&7))throw Error("measured color conflict");
   lo=Math.min(lo,r+i+1);hi=Math.max(hi,r+i+1);
  }
  for(const [j,n] of targets)if(j===r)got.push(y[n-r-1]);
  if(r===83){if(x.some((v,i)=>v!==y[i]))throw Error("later disagreement");break;}
  x=x.slice(1).map((v,i)=>Math.abs(v-x[i])); y=y.slice(1).map((v,i)=>Math.abs(v-y[i]));
 }
 if(got.length!==targets.length||got.some(v=>v!==2))throw Error("bad target");
 return {index,original:A[index],replacement:u,lo,hi};
}
function run(){
 const logs=[];
 for(const thin of [false,true]){
  const a=scan([],thin), b=scan(bank,thin);
  const expected0=[[486,490,1105,4265,4448,4458],[491,1105,4266,4449,4459],[1105,4267,4450,4460],[1105],[1105],[]];
  const expected2=[[486,490,1105],[491,1105],[1105],[1105],[1105],[]];
  if(JSON.stringify(a.hot)!==JSON.stringify(expected0)||JSON.stringify(b.hot)!==JSON.stringify(expected2))
     throw Error("hot list mismatch "+thin+" "+JSON.stringify({a,b}));
  logs.push({thin,a,b});
 }
 const a=witness(4258,35,[[78,4265],[79,4266],[80,4267]]);
 const b=witness(4433,36,[[78,4448],[78,4458],[79,4449],[79,4459],[80,4450],[80,4460]]);
 if(a.hi>=b.lo)throw Error("witness supports overlap");
 return {logs,a,b};
}

console.log(run());
```
