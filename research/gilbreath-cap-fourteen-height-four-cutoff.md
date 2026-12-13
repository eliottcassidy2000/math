# At gap cap fourteen the four-height barrier falls at cut 51

**Proved by exact finite certification.** For any block of consecutive primes above **19** with all gaps at most **14**, the normalized row (g=\mathrm{gap}/2-1) is bounded by **3 by cut 51** wherever the cone exists. A **52-position admissible pattern of span 456** still attains height 4 at cut 50. It passes every prime wheel, so this cutoff is sharp for congruence-based upper bounds, and conditionally sharp for actual consecutive primes under Dickson. This does not remove heights 3 and 2 in this larger cap.

## The first two drops

The top alphabet is 0 through 6. Height 6 after one cut needs adjacent top labels 0 and 6, hence consecutive raw gaps 2 and 14. Both steps are 2 modulo 3, impossible for three primes exceeding 3. Thus the first difference row has maximum at most 5.

For height 5 at cut 3, the entire three-cell cut-one ancestor must lie in {0,5}. To have a nonzero 5, the four original normalized gaps must walk by steps 0 or ±5 in one of the two components {0,5},{1,6}. These become raw gaps {2,12} or {4,14}, respectively. Within each pair the raw steps are equal and nonzero modulo 5, so the five prime labels would hit every class. Therefore cut three has maximum 4. This use of extremal ancestors is the same reduction as [the cap-twelve drop](https://github.com/eliottcassidy2000/math/commit/d5072aa2c1f2974c65b5a160aa416be0b171bfd7), but with a different first-cut alphabet.

## Eliminate the next height on one residue trajectory

If the cut-51 apex were 4, its cut-three ancestor would be a length-49 {0,4} strip with odd Lucas XOR. The 30030-wheel state retains the unit residue *after* the three most recent gaps and their normalized labels. An extension appends a label x in 0..6 only if its next prime residue is a unit and the third difference on the resulting four-label window is 0 or 4. The graph has 77,543 states and 50,546 edges; it is acyclic, its longest path has 81 emitted cells, and its suffix path bounds are exact by topological recursion. Enumerate length-49 paths, keeping the Lucas parity of the height-four emissions at the selected offsets. Keep distinct label words, not counts of possible starting residues.

| Congruence constraints for cut 51 | Distinct hot words |
|---|---:|
| Through prime 13 | 7,156 |
| Through prime 17 | 16 |
| Through prime 19 | 0 |

The extra tests translate the *same* literal gap word modulo 17 and 19 using its cumulative offsets; it is legal exactly if the offset set omits a class at each. Thus the last line is an upper bound for actual primes above 19, not just a search within a selected cycle family. Once the strip height drops it cannot rise at later cuts.

The sharp normalized word is

    456101232165434565450105456543450543456543210165432

which has the stated 52 labels and span 456; direct integer differencing gives apex 4. Its offsets omit a class for every prime through 52, and larger primes cannot cover 52 offsets. The [same CRT/Dickson consecutive realization argument](https://github.com/eliottcassidy2000/math/commit/4b450d756d04e157ccdd85cde98afd227f72b594) applies. The qualification matters: the existence of an admissible wheel word is not an unconditional prime occurrence.

```js
function strip3(W,H=6,A=4){
 const gcd=(a,b)=>b?gcd(b,a%b):a,U=Uint8Array.from({length:W},(_,i)=>+(gcd(i,W)===1));
 const R=[],E=[], S=H+1,J=Array.from({length:S**3},(_,i)=>{const a=Math.floor(i/(S*S)),b=Math.floor(i/S)%S,c=i%S;
   return [a,b,c,Array.from({length:S},(_,x)=>{const y=Math.abs(Math.abs(b-a)-Math.abs(c-b)),z=Math.abs(Math.abs(c-b)-Math.abs(x-c));return [x,Math.abs(y-z)];}).filter(([x,y])=>y===0||y===A)];});
 const I=new Int32Array(W*S**3);I.fill(-1);
 for(let r=0;r<W;r++)if(U[r])for(let k=0;k<J.length;k++){const [a,b,c]=J[k],u=(r+W-2*(c+1))%W,v=(u+W-2*(b+1))%W,w=(v+W-2*(a+1))%W;
   if(U[u]&&U[v]&&U[w]){I[r*S**3+k]=R.length;R.push([r,k]);}}
 const deg=new Int8Array(R.length),len=new Int32Array(R.length),pr=new Int32Array(R.length);pr.fill(-1);
 for(const [r,k] of R){const e=[]; for(const [x,y] of J[k][3]){const t=(r+2*(x+1))%W;if(U[t]){
   const j=I[t*S**3+(k%S**2)*S+x];if(j<0)throw Error("state");
   e.push([j,x,y]);deg[j]++;}}E.push(e);}
 const Q=[];for(let i=0;i<R.length;i++)if(!deg[i])Q.push(i);
 for(const i of Q)for(const [j,x] of E[i]){if(len[i]+1>len[j]){len[j]=len[i]+1;pr[j]=i;}if(--deg[j]===0)Q.push(j);}
 let max=0,V=0;for(let i=0;i<R.length;i++)if(len[i]>max){max=len[i];V=i;}
 const chain=[];for(let i=V;i>=0;i=pr[i])chain.push([...R[i],...J[R[i][1]].slice(0,3)]);chain.reverse();
 return {n:R.length,edges:E.reduce((s,e)=>s+e.length,0),processed:Q.length,max,chain,rest:deg.reduce((s,d)=>s+(d>0),0),data:[R,E,deg,J]};
}
const Q=strip3(30030),[R,E,deg,J]=Q.data;
if(Q.rest||Q.n!==77543||Q.edges!==50546||Q.max!==81)throw Error("base graph");
const L=49, dp=new Int16Array(R.length).fill(-1);
function dep(i){if(dp[i]>=0)return dp[i];let x=0;for(const [j] of E[i])x=Math.max(x,1+dep(j));return dp[i]=x;}
for(let i=0;i<R.length;i++)dep(i);
const S=new Set();
function dfs(i,s,b,w){
 if(!s){if(b)S.add(w);return;}
 const k=L-s;
 for(const [j,x,y] of E[i])if(dp[j]>=s-1)dfs(j,s-1,b^+((k&(L-1))===k&&y===4),w+x);
}
for(let i=0;i<R.length;i++)if(dp[i]>=L)dfs(i,L,0,J[R[i][1]].slice(0,3).join(""));
const offsets=w=>{const a=[0];for(const x of w)a.push(a.at(-1)+2*(+x+1));return a;};
const omits=(u,p)=>new Set(u.map(x=>x%p)).size<p;
const C=[...S].filter(w=>omits(offsets(w),17));
if(S.size!==7156||C.length!==16||C.some(w=>omits(offsets(w),19)))throw Error("cut 51");
const raw="456101232165434565450105456543450543456543210165432", A=offsets(raw);
if(A.length!==52||A.at(-1)!==456)throw Error("span");
for(let p=2;p<=A.length;p++)if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d)&&!omits(A,p))throw Error("lower admissibility");
let aa=Array.from(raw,Number);while(aa.length>1)aa=aa.slice(1).map((y,i)=>Math.abs(y-aa[i]));
if(aa[0]!==4)throw Error("lower apex");
```
