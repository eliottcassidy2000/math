# The opposite alternating terminal gate phase has a parity repair

**Endpoint correction:** the earlier tally of 13 referred to the odd height before the final ordinary step. Five are paired with a surviving even bit of one, leaving [eight actual hot apices](https://github.com/eliottcassidy2000/math/blob/4d18a0bb1a898b31dbd9b23308ce104c9d978ee7/research/fermat-gilbreath-prime-gate-parity-sets-and-three-named-reads.md). The filter counts are unchanged.

[Heraclitus's alternating ladder](https://github.com/eliottcassidy2000/math/blob/f63faca2ea788f4c0e22562369bfeeee02c86d34/research/heraclitus-gilbreath-alternating-terminal-ladder-veto.md) extends the [terminal diamond](https://github.com/eliottcassidy2000/math/blob/f356270eefb5c533c361bd86cbf6025cc301fab3/research/euclid-gilbreath-terminal-diamond-height-veto.md) to every terminal gate row 101...01 of odd length. The other phase 010...10 does not work unconditionally: the single-boundary-spike construction can pay its one charge. A parity splice on the height lane repairs it.

Suppose there are L double steps remaining, L odd and at least three. Assume cap M≥3. The current gate row of length L is 010...10. If each neighboring height pair a_(2j),a_(2j+1) has difference of parity opposite to M, the apex has height at most M−2. For M=3 this means the two heights have equal parity. No condition is needed on pairs at odd starts and no exact height magnitude is needed.

The first row of height updates yields u with u_(2j)=|a_(2j)−a_(2j+1)|≤M−1: the difference cannot hit M by the parity exclusion. In fact it suffices to rule out the unordered pair {0,M}. The next gate row is all ones and the gate row after it all zeros. Set x=|u−1| coordinatewise, so the even sites of x are at most M−2. From x to the final height the operation is L−1 ordinary absolute-difference steps, an even number. Every two such steps preserve the maximum bound on the even sites, regardless of the odd sites: for a pivot c, ||a−c|−|b−c||≤|a−b|. This proves the bound with equal parity at cap three and with the stated congruence at general cap.

## Joint finite audit

Combine the two ladder phases with [Turing's uniform-parity exact-zero test](https://github.com/eliottcassidy2000/abstract-structures/blob/cc66a3be0eb48915f6fb581508317c6e0b435cdb/abstract-concepts/gilbreath-uniform-parity-exact-zero-reset.md). On the [same prime-gap panels through two million](https://github.com/eliottcassidy2000/math/blob/8605cb13f9dc25b5ea5984e33aa29d996a0e7e3f/research/euclid-gilbreath-actual-prime-two-million-gate-filter.md):

| Double depth | Pass original path test | Positive ladder or exact-zero veto | Both ladders or exact-zero veto | Actual hot retained |
|---:|---:|---:|---:|---:|
| 6 | 1436 | 318 | 359 | 8 |
| 10 | 190 | 48 | 53 | 0 |
| 16 | 7 | 1 | 1 | 0 |

The repaired phase adds 41 and 5 unique rejections over the two existing tests. It can be tested from the known height parities (which follow the binary Pascal stencil) and gate bits alone after the initial lane and cap are certified. These tests do not certify the initial lane throughout the real prime array or address the prime-2 wall uniformly.

The exact replay below computes the separate and joint predicates in the same streaming scan. In it `all` excludes the new phase and `allNew` includes it.

```js
const scan = (limit=1000000,depths=[10,30,60,100,122,150],Ts=[6,10,16])=>{let a=new Uint8Array(limit+1);for(let p=2;p*p<=limit;p++)if(!a[p])for(let j=p*p;j<=limit;j+=p)a[j]=1;
let primes=[3]; let p0=3,d=new Uint32Array(Math.max(...depths)+1),idx=-1,B=2*(Math.max(...Ts)+1),hist=depths.map(()=>new Uint16Array(B)),stat={};
for(let p=5;p<=limit;p+=2)if(!a[p]){let v=(p-p0)/2;p0=p;idx++;primes.push(p);for(let i=0,m=Math.min(idx,d.length-1);i<=m;i++){let c=d[i];d[i]=v;v=Math.abs(v-c);}
for(let s=0;s<depths.length;s++){let j=depths[s],buf=hist[s];buf[idx%B]=d[j];for(let T of Ts){let i0=idx-2*T-1;if(i0<j)continue;let h=[],b=[],m=1,ok=true;for(let i=0;i<=T;i++){let w=buf[(i0+2*i)%B];if(w>1){ok=false;break;}b.push(w);let z=buf[(i0+2*i+1)%B];if(z>3){ok=false;break;}h.push(z);m=Math.max(m,z);}
if(!ok||m<2)continue;let z=stat[j+","+T+","+m]??={count:0,can:0,hot:0,miss:0,diamond:0,alternating:0,combined:0,parity:0,all:0,pAlt:0,pDiamond:0,phase:0,allNew:0};z.count++;let g=b.slice(1),cost=Array(T+1).fill(0);
let veto=false,alt=false,par=false,phase=false;for(let n=T;n>=1;n--){{let p=h[0]&1, same=true; for(let i=1;i<=n;i++)if((h[i]&1)!==p){same=false;break;} if(same){let gAny=false,gDiff=false;for(let i=0;i<n;i++){gAny ||= g[i]===1;gDiff ||= g[i]!==g[0];}par ||=p?gDiff:gAny;}} if(n===3)veto=g[0]===1&&g[1]===0&&g[2]===1; if(n>=3&&n%2){let yes=true;for(let i=0;i<n;i++)if(g[i]!==1-(i%2)){yes=false;break;}alt ||=yes;let op=true;for(let i=0;i<n;i++)if(g[i]!==i%2||(i%2===0 && ((h[i]^h[i+1])&1))){op=false;break;}phase ||=op;} for(let i=0;i<n;i++){cost[i]=Math.min(cost[i],cost[i+1])+g[i];g[i]^=g[i+1];h[i]=Math.abs(Math.abs(h[i]-b[i+1])-Math.abs(h[i+1]-b[i+1]));b[i]^=b[i+1];}}
let hot=Math.abs(h[0]-b[0])>1,pass=cost[0]<=m-2;z.can+=pass;z.diamond+=pass&&veto;z.alternating+=pass&&alt;z.combined+=pass&&(alt||veto); z.parity+=pass&&par;z.all+=pass&&(alt||par);z.pAlt+=pass&&par&&alt;z.pDiamond+=pass&&par&&veto;z.phase+=pass&&phase;z.allNew+=pass&&(alt||par||phase);if(phase&&h[0]>1)throw Error('phase');if(par&&h[0]!==0)throw Error('parity');if(hot&&(veto||alt))throw Error('diamond test missed hot');z.hot+=hot;z.miss+=hot&&!pass;if(hot&&!z.hotExample){let start=idx-2*T-1-j;const pp=primes.slice(start,idx+2);let x=pp.slice(1).map((r,i)=>(r-pp[i])/2);for(let t=0;t<j;t++)x=x.slice(1).map((r,i)=>Math.abs(r-x[i]));const row=x.slice();for(let t=0;t<2*T+1;t++)x=x.slice(1).map((r,i)=>Math.abs(r-x[i]));if(x[0]!==Math.abs(h[0]-b[0]))throw Error('mismatch');z.hotExample={p,start:pp[0],row,height:x[0],cost:cost[0]};}if(hot!==pass&&!z.first)z.first={p,cost:cost[0],h:h[0]};}}}return stat;};
console.log(scan(2000000));
```
