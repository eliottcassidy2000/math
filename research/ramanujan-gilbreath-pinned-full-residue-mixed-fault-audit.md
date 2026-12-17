# Pinned mod-eight wall: one raw bit, or five mixed reads with one error

The [virtual-wall mod-eight sign audit](https://github.com/eliottcassidy2000/abstract-structures/blob/7b156b735fbe5d8b2ecfbe94ead3222897816b2e/research/gilbreath-depth-eight-mod-eight-sharp-sign-bank-and-real-prime-pairs.md) found eleven fixed comparisons and a one-erasure obstruction. In the **different, prime-2-pinned model**, pin the exact depth-eight endpoint and certify seven earlier wall ones. Give the entire residue triangle as a trusted public report. Individual added reads may be any strict comparison in the cone or a bit at input sites 5, 6, 7 (zero indexing). Grades 2–5 suffice for the bit menu: lower digits are already in the residue report and all prefixes are less than 64. Earlier sites are already forced, and the last site is given exactly.

| Public triangle report | Additional alphabet | Fixed: clean / erasure / wrong | Public-report-specific: clean / erasure / wrong |
|---|---|---|---|
| mod 4 | Comparisons only | 5 / impossible / impossible | 2 / impossible / impossible |
| mod 4 | Comparisons or prime bits | 5 / 8 / 13 | 2 / 4 / 7 |
| mod 8 | Comparisons only | 2 / impossible / impossible | 1 / impossible / impossible |
| mod 8 | Comparisons or prime bits | **1 / 3 / 5** | **1 / 2 / 3** |
| mod 16 | Either | 0 / 0 / 0 | 0 / 0 / 0 |

Here a public-report-specific bank can depend on the known endpoint and trusted residue array but is still fixed before its additional answers arrive. Faults affect only the added physical reads; reports may not be repeated. These are **prime subsequences**, not claims of actual consecutive-prime aliases. The [paid direction audit](https://github.com/eliottcassidy2000/math/blob/9b84d1821c2ca3c5c8cafa3322590302e1e96f4a/research/ramanujan-gilbreath-pinned-depth-eight-paid-direction-mixed-audit.md) does not give the residue triangle for free and is a different budget.

## The four mod-eight pairs and a short proof

Write Cij for comparison of sites j and j+1 in row i, and Bij for bit j of prime input at i. The four genuinely ambiguous records each contain just two tapes. Their full disagreement sets in the proved observer are:
```
endpoint   additional reads separating the pair
71         C14 B63 B74 B75
97         C14 C52 B63 B74
103        C24 C25 C34 C42 C52 B74
127        C24 C42 C52 B74
```
All four contain B74, so **bit 4 of the penultimate input** is uniquely sufficient in one mixed read. The subsets for 71 and 127 intersect only at that bit. Requiring each pair to differ in at least k selected reads therefore costs at least 2k−1 fixed requests. For k=2, an attaining bank is {B74,C14,C24}; for k=3 use {B74,C14,C24,C42,B63}. Within a known ambiguous public record, select k reads from its difference set. For comparison-only audit, the 71 pair differs only at C14, whereas the 127 pair does not differ there at all. Hence two comparisons are necessary cleanly, but the 71 pair cannot tolerate even a marked erasure. Prime-bit-only redundant audit is also impossible because the 103 and 127 pairs differ in just B74 among the bits.

## Completeness

Use the [right-edge inversion card](https://github.com/eliottcassidy2000/abstract-structures/blob/d20bf88a32eeb9a0a3332743aaf28699d310ed0c/abstract-concepts/fold-right-edge-preimages-and-addressed-bit-audits.md) to construct every increasing prime tape that can be a clean witness without an arbitrary prime cutoff. Exactly 28 earlier prefixes and 24 possible endpoints suffice; an endpoint absent from the clean set cannot be ambiguous. Within each public record hit every discordant pair's difference set once, twice, or thrice, by the usual minimum-distance rule. The [Mondrian cut-code fault audit](https://github.com/eliottcassidy2000/abstract-structures/blob/bea9cc2df7627ae6e3741734fe3fecfb6259ad2d/abstract-concepts/axis-aware-lie-audit-on-paired-cut-codes.md) uses that same rule with cut supports; here supports are exact logical inequalities or binary source bits. The one added bit is a finite property of this model, not a universal proof of the unit wall.

## Replay

```js
const D=a=>{let R=[];for(let b=a;b.length;b=b.slice(1).map((x,j)=>Math.abs(x-b[j])))R.push(b);return R;};
const prime=n=>{if(n<2)return false;for(let x=2;x*x<=n;x++)if(n%x===0)return false;return true;};
function next(a,t){
 let s=new Set([t]);
 for(const x of D(a).map(r=>r.at(-1)).reverse()){
  const q=new Set;for(const y of s){q.add(x+y);if(x>=y)q.add(x-y);}s=q;
 }return [...s].filter(p=>p>a.at(-1)&&prime(p));
}
let pre=[[2]],sizes=[];
for(let n=1;n<=7;n++){pre=pre.flatMap(a=>next(a,1).map(x=>a.concat(x)));sizes.push(pre.length);}
const U=pre.flatMap(a=>next(a,1).map(p=>[a,p])),end=[...new Set(U.map(u=>u[1]))].sort((a,b)=>a-b);
if(String(sizes)!=="1,1,1,1,3,8,28"||U.length!==150||end.length!==24)throw Error("prefix census");
const bits=a=>[5,6,7].reduce((m,i,j)=>m|((a[i]>>1&15)<<(4*j)),0);

function solve(clauses,k){
 const u=[...new Set(clauses)].sort((a,b)=>pc(a)-pc(b));if(u.some(x=>pc(x)<k))return null;
 let best=37, sols=new Set();
 const rec=s=>{const n=pc(s);if(n>best)return;const c=u.find(x=>pc(x&s)<k);if(c===undefined){if(n<best){best=n;sols=new Set();}sols.add(s);return;}if(n===best)return;let m=c&~s;for(let v=m;v;v&=v-1n)rec(s|(v&-v));};
 rec(0n);return {N:best,count:sols.size,sols:[...sols].map(fmt)};
}
const pc=x=>x.toString(2).replaceAll("0","").length;
const A=[];for(let t=0;t<8;t++)for(let j=0;j<8-t;j++)A.push([t,j]);
const fmt=x=>A.filter((_,i)=>(x>>BigInt(i))&1n);
const E=end.flatMap(p=>pre.filter(a=>a.at(-1)<p).map(a=>{const b=a.concat(p),R=D(b);return {p,b,R,h:R[8][0],s:A.reduce((m,[i,j],k)=>m|((R[i][j+1]<R[i][j]?1n:0n)<<BigInt(k)),0n)};}));

const keys=[5,6,7].flatMap(j=>[2,3,4,5].map(k=>[j,k]));
const fm0=fmt;
const ext=e=>e.s|keys.reduce((m,[j,k],i)=>m|((BigInt(e.b[j]>>k&1))<<BigInt(36+i)),0n);
const out={};
for(const md of [4,8]){
 const groups=new Map;for(const e of E){let k=[e.p,...e.R.flat().map(x=>x%md)].join(),a=groups.get(k)??[];a.push(e);groups.set(k,a);}
 const clauses=[],g=[];
 for(const L of groups.values()){
  if(L.every(e=>(e.h===1)===(L[0].h===1)))continue;
  const local=L.flatMap((u,i)=>L.slice(i+1).filter(v=>(u.h===1)!==(v.h===1)).map(v=>ext(u)^ext(v)));
  clauses.push(...local);g.push(local);
 }
 const fmtE=x=>[...fm0(x),...keys.flatMap((a,i)=>(x>>BigInt(36+i)&1n)?[["bit",...a]]:[])];
 function run(clauses,k){
 const u=[...new Set(clauses)].sort((a,b)=>pc(a)-pc(b));if(u.some(x=>pc(x)<k))return null;
 let best=50, sols=new Set();
 const rec=s=>{const n=pc(s);if(n>best)return;const c=u.find(x=>pc(x&s)<k);if(c===undefined){if(n<best){best=n;sols=new Set();}sols.add(s);return;}if(n===best)return;let m=c&~s;for(let v=m;v;v&=v-1n)rec(s|(v&-v));};
 rec(0n);return {N:best,count:sols.size,example:fmtE([...sols][0])};
 }
 out[md]={global:[1,2,3].map(k=>run(clauses,k)),loc:[1,2,3].map(k=>Math.max(0,...g.map(q=>run(q,k)?.N??99))),min:Math.min(...clauses.map(pc))};
}
if(JSON.stringify(out[4].global.map(x=>[x.N,x.count]))!=="[[5,59],[8,35],[13,4]]"||
 JSON.stringify(out[8].global.map(x=>[x.N,x.count]))!=="[[1,1],[3,7],[5,7]]"||
 String(out[4].loc)!=="2,4,7"||String(out[8].loc)!=="1,2,3")throw Error("mixed census");

```
