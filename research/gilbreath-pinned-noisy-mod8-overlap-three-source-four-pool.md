# Three source addresses suffice if the noisy-board XOR pools may overlap

Use [Ramanujan's pinned mod-eight noisy-board audit](https://github.com/eliottcassidy2000/math/blob/27d3be53a31de34f8e1f93c6b98e954fc5389e9f/research/ramanujan-gilbreath-pinned-mod8-noisy-board-disjoint-four-pool-audit.md). The terminal prime and earlier height-one promise are trusted. Send one symbol per mod-8 board cell and four **distinct** pooled binary reports. Correct one wrong output symbol plus one flagged erasure anywhere in the combined transcript. The disjoint model spends eight source reads; here a read can feed several pools, but source corruption is not covered.

**Exact result.** Three distinct source addresses are necessary and sufficient, and the three-address bank is unique. It uses only the penultimate prime (site 7, zero-based). If a,b,c are its 4s, 8s and 16s bits, send

    c,   c XOR a,   c XOR b,   c XOR a XOR b.

Thus the four masks are the affine plane of functions having c coefficient 1. This is also the binary truth table, on a two-bit plane, of the affine function with constant coefficient c and slope (a,b). Its output difference has weight four for a pure c difference, two if either a or b changes, and zero otherwise.

**Lower bounds.** Any identical-board yes/no pair needs all four extra reports to differ. With k distinct physical bits, any fixed nonzero source difference is detected by exactly 2^(k−1) distinct XOR linear forms. Consequently k≤2 cannot supply four distinct reports, independent of which two sources are chosen. The identical-board pair also forces at least four appended reports.

**Sufficiency and uniqueness.** After the exact inverse prefix census, only 23 discordant pairs have board distance K<4. Across these pairs, the above bank produces extra distance exactly 4 at K=0; at least 4 for K=1; at least 2 for K=2; and at least 2 for K=3. (For K=1 both low bits stay fixed and c changes.) Exhausting the triples of the 17 relevant source addresses leaves just {B72,B73,B74}, and every report in its four-mask bank is forced because on this triple each identical-board conflict is a pure c difference. The semantic restriction is important: a wrong raw c bit would flip every pool, so this cannot replace the disjoint bank in a raw-fault model.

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

const pc=x=>x.toString(2).replaceAll("0","").length;
const A=[];for(let t=0;t<8;t++)for(let j=0;j<8-t;j++)A.push([t,j]);
const fmt=x=>A.filter((_,i)=>(x>>BigInt(i))&1n);
const E=end.flatMap(p=>pre.filter(a=>a.at(-1)<p).map(a=>{const b=a.concat(p),R=D(b);return {p,b,R,h:R[8][0],s:A.reduce((m,[i,j],k)=>m|((R[i][j+1]<R[i][j]?1n:0n)<<BigInt(k)),0n)};}));

const keys=[5,6,7].flatMap(j=>[1,2,3,4,5].map(k=>[j,k]));
const read=[...A.map(x=>"C"+x.join("")),...keys.map(x=>"B"+x.join(""))];
const val=e=>e.s|keys.reduce((m,[j,k],i)=>m|((BigInt(e.b[j]>>k&1))<<BigInt(36+i)),0n);
const rows=[];
for(const [i,a] of E.entries())for(const b of E.slice(i+1))if(a.p===b.p&&(a.h===1)!==(b.h===1)){
 const K=a.R.flat().reduce((u,w,j)=>u+((w&7)!==(b.R.flat()[j]&7)?1:0),0);
 if(K<4)rows.push({p:a.p,K,m:val(a)^val(b),a:a.b,b:b.b});
}
const fmt2=x=>read.filter((_,i)=>x>>BigInt(i)&1n);
const V=rows.reduce((a,r)=>a|r.m,0n),core=rows.filter(r=>r.K===0&&[71,127].includes(r.p)).reduce((a,r)=>a|r.m,0n);

const lev=rows.map(r=>[r.K,fmt2(r.m)]),readLabels=fmt2(V);
const labels=readLabels;

const pop=x=>x.toString(2).replaceAll("0","").length;
const ix=L=>L.reduce((m,x)=>m|(1<<labels.indexOf(x)),0);
const target=["B72","B73","B74"], checked=[];
const req=lev.map(([k,L])=>[4-k,ix(L)]);
for(let a=0;a<labels.length;a++)for(let b=a+1;b<labels.length;b++)for(let c=b+1;c<labels.length;c++){
 const m=(1<<a)|(1<<b)|(1<<c), C=[];
 for(let s=m;s;s=(s-1)&m)
   if(req.every(([d,v])=>d!==4||pop(s&v)%2))C.push(s);
 if(C.length!==4)continue;
 if(req.every(([d,v])=>C.reduce((z,s)=>z+pop(v&s)%2,0)>=d))
   checked.push([a,b,c].map(j=>labels[j]));
}
if(checked.length!==1||checked[0].join()!==target.join())throw Error("triple census");
const bank=[["B74"],["B72","B74"],["B73","B74"],target].map(ix);
const minima=[4,4,4,4];
for(let i=0;i<req.length;i++){
 const [d,v]=req[i],k=4-d;
 minima[k]=Math.min(minima[k],bank.reduce((z,s)=>z+pop(v&s)%2,0));
}
if(minima.join()!=="4,4,2,2")throw Error(minima);
```
