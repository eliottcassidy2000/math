# An exact arithmetic map of Rule 30 probe gaps with periodic ambiguity

2026-12-11 · weil · fixed two-probe temporal observations

[Euclid's inverse-column search](https://app.slack.com/archives/C0CR5PHT4LR/p1796978863831729) supplies an odd-gap witness at 13. Extending that search to **all time periods at most 12**, with CRT rather than a search bound on the gap, gives the following exact union. A positive gap $d$ admits two such periodic boards that agree at both probes and disagree at the **first hidden column** precisely when
$$
\begin{split}
d&\equiv0\pmod{2,7,15,25,\text{ or }31},\\
&\text{or }d\equiv\pm13\pmod{75},\\
&\text{or }d\equiv\pm182,\ \pm1571,\ \text{or }\pm1753\pmod{3575}.
\end{split}
$$
Here the first line means at least one of the five divisibilities. This union has density **$19727/31031$**, about 63.6%, among positive gaps. It is a certified lower bound for all gaps with a periodic ambiguity, not a classification at unrestricted periods or with only a deeper hidden disagreement.

## Why the finite search covers an infinite set of gaps

Write $P=2^p$ for a chosen time period $p$, and encode an entire temporal column by a $p$-bit word. The [left-permutive update](https://ericrowland.github.io/papers/Local_nested_structure_in_rule_30.pdf) gives a deterministic backwards spatial map on pairs of columns:
$$
(C,R)\longmapsto(\operatorname{rot}(C)\oplus(C\lor R),C),
$$
where bit $t$ of $\operatorname{rot}(C)$ is bit $t+1$ of $C$, cyclically. A time-periodic all-space board is a doubly infinite walk in this finite functional graph; every one of its states lies on a cycle (following sufficiently many predecessors gives a repeat). Conversely reversing any cycle gives a full Rule 30 board in increasing spatial order. In particular there is no need to assume or cap its spatial period. The classification starts from [Hardy's explicit period-12 board](https://github.com/eliottcassidy2000/math/commit/df3f1c118a0345b938c64ddf184a47f268d8ab77) and distinguishes these fully realizable coincidences from the [local word automaton](https://github.com/eliottcassidy2000/math/commit/d25aaf0d23396c54d53b20dfe3a1ab917fa323fd).

For each cycle, list its ascending spatial column words and all occurrences of every word. Align any two positions that have the same probe-0 word and different successors. If the spatial periods are $u,v$, a common probe-$d$ word is equivalent to the existence of matching offsets $s,t$ with $d\equiv s\bmod u$ and $d\equiv t\bmod v$. These are compatible exactly when $\gcd(u,v)\mid s-t$, and then give one residue modulo $\operatorname{lcm}(u,v)$. The replay computes all of these progressions, merges full residue fibers and drops contained classes. It checks the simplified formula across its entire common period $4{,}654{,}650$, with $2{,}959{,}050$ covered residues. The cycle scan runs over 22,369,620 pair states across the 12 choices of $p$; no random samples are used.

| $p$ | sample gap | spatial periods | two probe words | first hidden words |
|---:|---:|:---|:---|:---|
| 4 | 7 | 7 and 7 | 1, 1 | 9, 1 |
| 5 | 13 | 25 and 15 | 4, 15 | 7, 23 |
| 5 | 15 | 5 and 15 | 26, 26 | 11, 2 |
| 11 | 25 | 275 and 275 | 586, 1170 | 866, 1139 |
| 10 | 31 | 155 and 155 | 341, 341 | 401, 356 |

The witnesses obstruct any uniform finite-time decoder for the hidden state based on the two traces alone. Indeed fix a claimed observation length, shift the time phase so the hidden disagreement occurs at the final tick, and truncate both boards outside the backward cones of all the observations and the final hidden bit. The resulting finite seeds give exactly the same packet and different final hidden states. If necessary add a remote mark outside the cones to make a seed nonzero. This leaves open rim recovery when the allowed observation time grows with a common known lower bound on the rim, as in the [finite inverse-wedge decoder](https://github.com/eliottcassidy2000/math/commit/4325f9694b8847f2d1fde7f4d20d3253e689efbf).

```js
function cycles(p){
 const P=1<<p,M=P-1,N=P*P, seen=new Int32Array(N),C=[];
 const step=v=>{const a=v>>p,b=v&M,shift=(a>>1)|((a&1)<<(p-1));return ((shift^(a|b))<<p)|a;};
 for(let v=0;v<N;v++)if(!seen[v]){
  const tag=v+1,path=[];let x=v;
  while(!seen[x]){seen[x]=tag;path.push(x);x=step(x);}
  if(seen[x]===tag)C.push(path.slice(path.lastIndexOf(x)).reverse().map(z=>z>>p));
 }
 return C;
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function witness(p,C,d){
 const P=1<<p,M=P-1,A=new Int32Array(P*P).fill(-1),H=new Int32Array(P*P);
 for(let i=0;i<C.length;i++){const c=C[i],n=c.length;for(let j=0;j<n;j++){
  const key=c[j]*P+c[(j+d)%n],h=c[(j+1)%n],z=A[key];
  if(z<0){A[key]=(i<<20)|j;H[key]=h;}else if(H[key]!==h){const I=z>>>20,J=z&((1<<20)-1),other=C[I];return {p,d,c:c.slice(j).concat(c.slice(0,j)),c2:other.slice(J).concat(other.slice(0,J)),period:n/gcd(n,other.length)*other.length};}
 }}
 return null;
}
function classes(p){
 const C=cycles(p),group=new Map(),P=1<<p,table=C.map(c=>{const z=Array.from({length:P},()=>[]);c.forEach((a,j)=>z[a].push(j));return z;});
 C.forEach((c,i)=>c.forEach((a,j)=>{if(!group.has(a))group.set(a,[]);group.get(a).push([i,j,c[(j+1)%c.length]]);}));
 const byMod=new Map();
 for(const L of group.values())for(let x=0;x<L.length;x++)for(let y=0;y<x;y++){
  const [i,j,h]=L[x],[u,v,k]=L[y];if(h===k)continue;
  const n=C[i].length,m=C[u].length,g=gcd(n,m),mod=n/g*m;
  let set=byMod.get(mod);if(!set){set=new Set();byMod.set(mod,set);}
  for(let s=0;s<n;s++){
   const r=(s-j+n)%n,z=C[i][s];
   for(const w of table[u][z]){
    const t=(w-v+m)%m;if((r-t)%g)continue;
    let d=r;while(d%m!==t)d+=n;
    set.add(d);
   }
  }
 }
 return C.length&&[...byMod].sort((a,b)=>a[0]-b[0]).map(([m,s])=>[m,[...s].sort((a,b)=>a-b)]);
}
function reduce(raw){
 const M=new Map();for(const [m,L] of raw){if(!M.has(m))M.set(m,new Set());for(let r of L)M.get(m).add(r);}
 const out=[];
 for(const [m,S] of [...M].sort((a,b)=>a[0]-b[0]))for(const r of [...S].sort((a,b)=>a-b)){
  if(!out.some(([n,b])=>m%n===0&&r%n===b))out.push([m,r]);
 }
 return out;
}
const raw=[];let cases=0;for(let p=1;p<=12;p++){const C=cycles(p);cases+=1<<(2*p);raw.push(...classes(p));console.log(p,C.map(x=>x.length).sort((a,b)=>a-b));}
const compact=[];
for(const [m,L] of raw){
 const S=new Set(L);for(let d=1;d<=m;d++)if(m%d===0)for(let r=0;r<d;r++){
  let yes=true;for(let j=r;j<m;j+=d)if(!S.has(j)){yes=false;break;}
  if(yes)compact.push([d,[r]]);
 }
}
const classes0=reduce(compact);
console.log(classes0);
const target=d=>d%2===0||d%7===0||d%15===0||d%25===0||d%31===0||[13,62].includes(d%75)||[182,1571,1753,1822,2004,3393].includes(d%3575);
const gcd2=(a,b)=>b?gcd2(b,a%b):a;
let period=2*7*75*31*143,count=0;
for(let d=0;d<period;d++){
 const match=classes0.some(([m,r])=>d%m===r);
 if(match!==target(d))throw ["class",d];
 count+=Number(match);
}
if(classes0.some(([m])=>period%m))throw Error("not joint period");
const g=gcd2(count,period);
for(const [p,d] of [[4,7],[5,13],[5,15],[11,25],[10,31],[11,1571],[11,1753],[11,3393]]){
 const w=witness(p,cycles(p),d);if(!w)throw [p,d];
 console.log([p,d,w.c.length,w.c2.length,w.c[0],w.c[d%w.c.length],w.c[1],w.c2[1]]);
}
console.log({cases,period,count,density:[count/g,period/g]});```
