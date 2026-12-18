# Testing uniform orbit profiles across conjugate normalizers on 350-row Fano carriers

The [two named 350-row supports](https://github.com/eliottcassidy2000/math/blob/3c4e69d4b7284fae29dfb506de73359bc813812f/research/septenary350-two-carriers-exact-conductor-and-hilbert-basis.md) have the same scale set even after [allowing asymmetric banks](https://github.com/eliottcassidy2000/math/blob/0de14bbc1e4f4cab4a1d0f01c9632bf07e355635/research/septenary350-asymmetric-positive-scales-and-distinct-exclusion.md). Here we test an additional requirement: **every conjugate normalizer reads the same histogram after relabeling**. This is not required of an asymmetric bank. Both carriers give the same strict obstruction to the uniform-profile requirement.

| Scale | Integer normalizer orbit totals | Uniform profile compatible mod 2 | Uniform profile compatible mod 3 |
|---:|---:|---:|---:|
| 7 | 8 | 8 | 3 |
| 13 | 8 | 8 | 3 |
| 14 | 15 | 15 | 5 |
| 16 | 1 | 1 | 1 |
| 20 | 15 | 15 | 5 |

These are all positive scales through 20; the right column gives *necessary* conditions, not counts of realized banks. At scale 7 the ternary test rejects the uniform repetition of five of the eight profiles, while binary transport permits all eight uniform repetitions. An actual asymmetric bank can use different profiles at different conjugates; these counts do not exclude any profile from appearing at a single normalizer.

For each histogram, transport its named orbit equations by every Fano element to the conjugate Singer normalizers. The row multiplicities of a bank with the uniform-profile property must satisfy these equations with the same profile everywhere, together with the 1,225 marked cells. Reduce this combined system over the two finite fields. Coefficients are shared across all tested profiles, so the replay packs all 47 right sides into one elimination per field and carrier. In characteristic three use two bit planes for nonzero digits: addition uses 1+1=2, 2+2=1, and 1+2=0; negation swaps the planes. A nonzero right side on a zero coefficient row rules out that *uniform* profile. The unrestricted gluing question is instead a selector problem over eight conjugate normalizers. This does not exclude any new scale or any single-normalizer histogram on an asymmetric bank.

## Replay

Run the [minimum-lift setup](https://github.com/eliottcassidy2000/math/blob/ca343eb82eeaab48f143e43f200b8b5e88fbf623/research/littlewood-septenary39-outside-all-minimum-invariant-lifts.md) through the `lift carrier` assertion, then append the following code. It uses the same integral orbit-total solver as the [392/410 conjugate audit](https://github.com/eliottcassidy2000/math/blob/6605f5758de5c6419abd0d1b689293ed6e0b38fa/research/hardy-septenary39-conjugate-orbit-aggregate-excludes-distinct-carriers.md).

```js
const g=V.map(x=>(x&1?2:0)^(x&2?4:0)^(x&4?3:0));
const sets=[["410",["1342756","2143576","1234657","1235476","1254637","1275463","1367452"]],["392",["2143576","1234657","1275463","1543276","1237654","1247356","1256437","1367452"]]];
const compose=(u,w)=>w.map(j=>u[j-1]);
const powers=[g];while(powers.length<7)powers.push(compose(g,powers.at(-1)));
const norm=GA.filter(([hInv])=>{const h=V.map(i=>hInv.indexOf(i)+1);const c=compose(h,compose(g,hInv)).join();return powers.some(u=>u.join()===c);});
const rowRep=[],SEEN=new Set();
for(let i=0;i<1225;i++)if(!SEEN.has(i)){rowRep.push(i);for(const a of norm)SEEN.add(cact(i,a));}
const RE=new Map(rowRep.map((j,i)=>[j,i]));const seen=new Set(),B=[];
for(const P of perms)if(!seen.has(P.join())){
 const orbit=[...new Map(norm.map(a=>{const q=act(P,a);return[q.join(),q];})).values()];
 orbit.forEach(q=>seen.add(q.join()));
 const col=Array(rowRep.length).fill(0);for(const q of orbit)for(const j of cells(q))if(RE.has(j))col[RE.get(j)]++;
 B.push({key:P.join(""),P,orbit,col});
}
const TT=rowRep.map(j=>desired[j]),XX=B.map(x=>[x.orbit.length,x.col.map(y=>21*y/x.orbit.length)]);

function bound(U,d,distinct=true){
const p=1009,n=U.length,A=TT.map((y,i)=>U.map(j=>XX[j][1][i]).concat(d*y%1009));
const cap=U.map(j=>TT.reduce((m,y,i)=>XX[j][1][i]?Math.min(m,Math.floor(d*y/XX[j][1][i])):m,distinct?XX[j][0]:1008));
const mod=x=>(x%p+p)%p, iv=x=>{let y=1;while(x*y%p!==1)y++;return y;};
const piv=[],free=[];let r=0;
for(const j of cap.map((_,i)=>i).sort((i,j)=>cap[j]-cap[i])){
const e=A.findIndex((b,k)=>k>=r&&b[j]);if(e<0){free.push(j);continue;}
[A[r],A[e]]=[A[e],A[r]];const y=iv(A[r][j]);A[r]=A[r].map(x=>x*y%p);
for(let i=0;i<A.length;i++)if(i!==r&&A[i][j]){const t=A[i][j];A[i]=A[i].map((x,k)=>mod(x-t*A[r][k]));}
piv.push(j);r++;
}
if(A.slice(r).some(b=>b[n]))return {nodes:0,sol:null};
free.sort((a,b)=>cap[b]-cap[a]);const F=free.length;
const M=(1n<<BigInt(p))-1n, bit=Array.from({length:p},(_,x)=>1n<<BigInt(x));
const ok=Array.from({length:F+1},()=>Array(r).fill(0n));
for(let i=0;i<r;i++)ok[F][i]=(1n<<BigInt(cap[piv[i]]+1))-1n;
for(let k=F-1;k>=0;k--)for(let i=0;i<r;i++){
 const y=ok[k+1][i],a=A[i][free[k]];let s=0n;
 for(let h=0;h<=cap[free[k]];h++){const j=BigInt(a*h%p);s|=((y<<j)|(y>>BigInt(p-Number(j))))&M;}
 ok[k][i]=s;
}
const x=Array(n).fill(0), v=A.slice(0,r).map(b=>b[n]);let nodes=0;const sols=[];
function f(k){
 nodes++;
 for(let i=0;i<r;i++)if(!(ok[k][i]&bit[mod(v[i])]))return null;
 if(k===F){for(let i=0;i<r;i++)x[piv[i]]=mod(v[i]);if(TT.every((a,i)=>d*a===U.reduce((s,u,k)=>s+x[k]*XX[u][1][i],0)))sols.push(x.map((h,k)=>[B[U[k]].key,h]));return null;}
 const j=free[k],sv=v.slice();
 for(let h=0;h<=cap[j];h++){x[j]=h;const w=f(k+1);if(w)return w;for(let i=0;i<r;i++)v[i]-=A[i][j];}
 for(let i=0;i<r;i++)v[i]=sv[i];return null;
}
const sol=f(0);return {nodes,sols,r,F};
}



const base=["2143576","1235476","1254637","1543276","1237654","1257634","1256437","1367452"];
const report=[];
for(const k of ["1347562","1347256"]){
const P=[...new Map([...base,k].flatMap(k=>GA.map(g=>{const q=act([...k].map(Number),g);return[q.join(""),q]}))).values()];
const I=new Map(P.map((u,i)=>[u.join(""),i]));const U=B.map((_,i)=>i).filter(i=>I.has(B[i].key));
if(P.length!==350)throw Error("carrier");
const W=[];
for(let d=1;d<=20;d++){
 if(d<=8&&bound(U,21*d).sols.length)throw Error("distinct candidate");
 for(const s of bound(U,21*d,false).sols)W.push([d,new Map(s)]);
}
const tr=Array.from({length:1225},()=>0n);
for(let j=0;j<P.length;j++)for(const i of cells(P[j]))tr[i]|=1n<<BigInt(j);
const data=tr.map((b,i)=>[b,W.map(([d])=>d*desired[i])]);
const extra=new Map();
for(const j of U)for(const g of GA){
let a=0n;for(const y of B[j].orbit)a|=1n<<BigInt(I.get(act(y,g).join("")));
const key=B[j].key+":"+a;
if(!extra.has(key))extra.set(key,[a,W.map(([,m])=>m.get(B[j].key)??0)]);
}
data.push(...extra.values());
const z=(1n<<350n)-1n;
const full=(1n<<BigInt(350+W.length))-1n;
const dist=[];
for(const p of [2,3]){
const R=data.map(([a,b])=>{let l=a,h=0n;
for(let i=0;i<b.length;i++){const f=1n<<BigInt(350+i),r=b[i]%p;if(r===1)l|=f;if(r===2)h|=f;}
return [l,h];});
let r=0;
for(let i=0;i<350;i++){
const f=1n<<BigInt(i);
const t=R.findIndex(([a,b],j)=>j>=r&&((a|b)&f));if(t<0)continue;
[R[t],R[r]]=[R[r],R[t]];
let [a,b]=R[r++];if(b&f)[a,b]=[b,a];
for(let j=r;j<R.length;j++){
 const [c,d]=R[j];if(!((c|d)&f))continue;
 if(p===2){R[j][0]^=a;continue;}
 const [m,n]=c&f?[b,a]:[a,b], E=full^(c|d),F=full^(m|n);
 R[j]=[(c&F)|(m&E)|(d&n),(d&F)|(n&E)|(c&m)];
}
}
let fail=0n;
for(let i=r;i<R.length;i++)fail|=R[i][0]|R[i][1];
if(fail&z)throw Error("coefficient residue");
const pass={};for(let i=0;i<W.length;i++){const d=W[i][0];pass[d]??=0;if(!(fail&(1n<<BigInt(350+i))))pass[d]++;}
dist.push(pass);
}
report.push({k,n:W.length,dist});
}
for(const q of report)if(q.n!==47||JSON.stringify(q.dist)!==JSON.stringify([{"7":8,"13":8,"14":15,"16":1,"20":15},{"7":3,"13":3,"14":5,"16":1,"20":5}]))throw Error("profile counts");
console.log(report);
```
