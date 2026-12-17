# Four disjoint pools still suffice if the pinned residue board can lie

Take the [prime-2-pinned depth-eight audit](https://github.com/eliottcassidy2000/math/blob/10dfacf7b76cd0f47f369c30c452f24082551670/research/ramanujan-gilbreath-pinned-full-residue-mixed-fault-audit.md), with exact terminal prime and seven earlier wall heights one. Transmit the entire mod-eight triangle, **one symbol per cell**, together with additional binary reports. One arbitrary wrong report and one flagged erasure can now occur **anywhere in the combined transcript**, including the previously trusted residue board. The endpoint and the promise are trusted. The extra XOR pools are disjoint at the physical-bit level. This models faults in reported cells or pool outputs, not a corrupted upstream source that recomputes several board cells and pools together.

The simultaneous sharp minima are **four extra transmitted reports** and **eight added physical reads**. The unique optimal raw eight-read set is
```
C14 C15 C24 C42 C52 B63 B74 B75.
```
Exactly two disjoint four-pool banks use eight reads:
```
B74;  C14 XOR C24;  B63 XOR C42;  B75 XOR C52 XOR C15
```
or interchange C24 and C42. Here Cij compares neighboring sites j,j+1 in row i and reports a strict descent; Bij is bit j of source site i, all indices zero-based. Relative to [Gauss's trusted-board four-pool bank](https://github.com/eliottcassidy2000/math/blob/239dd33059fbb5c60144d01bb77e430d3b343a21/research/gilbreath-pinned-mod8-disjoint-xor-matching-law.md), the sole upgrade is C15 in the three-input pool.

## Physical and transmitted lower bounds

Ask for Hamming distance at least four between any yes/no transcripts with the same trusted endpoint. This is equivalent to correcting one wrong report and one flagged erasure, even when a public coordinate takes one of eight residue values. After the missing symbol is deleted, a wrong symbol can move a received word at most one position.

At endpoints 71 and 127, the known pairs still have identical whole boards and their difference supports meet only at B74. Four pooled reports are unavoidable, and at least seven physical reads are necessary to attain distance four on those two records. Equality in the physical bound forces exactly their union of seven. But the pair at **43** differs in two public cells, and among those forced seven reads its only discriminator is C24. It therefore has total distance at most three under *any* disjoint use of the seven reads, even if allowed more than four output rows. An eighth read is necessary. The pair at 89 separately differs in only one public symbol and two of the old output pools, so the obstruction is genuinely cross-board.

For four outputs the two identical-board lower bounds force every pool to contain exactly one read from each of the 71 and 127 support lists, counting B74 for both. Thus start with B74 and a bijection of the other three labels on each side. Append one outsider in any pool. Only two such banks pass the 23 discordant pairs with public distance less than four. All others are already safe even with no added reports. The proof uses the [exact inverse census](https://github.com/eliottcassidy2000/math/blob/fd2d45f6b9b759686e4c3c499c0b6dc42587ab3a/research/ramanujan-gilbreath-depth-eight-sharp-bit-audit-and-mod-eight-lift.md), not a bound on candidate prime heights. It is an analogue of the [Ferrers contact outer checks](https://github.com/eliottcassidy2000/math/blob/0ff151575fd535e0ea363eeec10c9364fb383af5/research/mondrian-ferrers-contact-outer-one-error-checks.md), with a nonconstant already-transmitted distance budget per conflict.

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
const support=lev.map(([k,L])=>[4-k,L.reduce((x,r)=>x|(1<<labels.indexOf(r)),0)]);
const pcount=n=>n.toString(2).replace(/0/g,"").length;
let best=99,banks=[];
for(let m=0;m<(1<<labels.length);m++){
 let n=pcount(m);if(n>best||support.some(([k,t])=>pcount(m&t)<k))continue;
 if(n<best){best=n;banks=[];}banks.push(labels.filter((_,i)=>m>>i&1));
}
if(rows.length!==23||best!==8||banks.length!==1||
 banks[0].join()!=="C14,C15,C24,C42,C52,B63,B74,B75")throw Error("raw");
const sig=x=>lev.reduce((m,r,i)=>m|(+r[1].includes(x)<<i),0);
const l=["C14","B63","B75"],r=["C24","C42","C52"],extras=fmt2(V&~core);
const test=bank=>{
 const H=bank.map(P=>P.reduce((s,x)=>s^sig(x),0));
 return lev.every(([k],i)=>k+H.reduce((s,y)=>s+(y>>i&1),0)>=4);
};
let sol=[];
for(const x of r)for(const y of r)if(x!==y){
 const z=r.find(t=>t!==x&&t!==y), bank=[["B74"],[l[0],x],[l[1],y],[l[2],z]];
 if(test(bank))throw Error("seven-source bank");
 for(const w of extras)for(let j=0;j<4;j++){
  bank[j].push(w);if(test(bank))sol.push(bank.map(P=>P.slice()));bank[j].pop();
 }
}
if(sol.length!==2||sol.some(B=> B[3].join()!=="B75,C52,C15"))throw Error("eight-source classification");

```
