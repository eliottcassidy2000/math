# The repaired row-174 seam is exactly one bit, with two different robust bank counts

[Euler's interval-bit repair](https://github.com/eliottcassidy2000/math/blob/4f64320a8b4fb9cd16aee0a882579ba97e33c307/research/euler-gilbreath-row174-local-seam-one-interval-bit.md) and the [5,000-gap open seam fold](https://github.com/eliottcassidy2000/math/blob/21a7fe6058565f14aa6b5ecd0a85df50aaf087/research/gilbreath-eight-million-row174-5897-local-seam-repair.md) identify a single offending candidate. The full decision diagram gives a sharper identification: **every baseline-linked completion produces the original row in the window iff the candidate at layer B=5,417,988 is unchanged**. This allows an exact classification of minimum-size noisy interval banks.

The relevant block is precisely [5417987,5417989), with lower-first path words (3,5) and (5,3). On these two ordered alternatives, the four live row cells give the pairs (5,1), (6,0), (8,0), (8,0). All other cells are fixed. All four functions reduce to this same variable, not merely to the same two-value range. Thus the alternate block is bad independently of every other live block. In units of four prime positions, its displacement at B is −1, and the actual displacement is zero.

## All minimum fixed reference-match banks

A report is one yes/no check of an interval subtotal against its actual residue modulo 3. Let \(D=2t+e+1\) for t wrong reports and e announced erasures. The actual tape and the pure bad tape with just the adjacent swap differ in an interval **only if one endpoint is B**. So a fixed D-query bank must use B every time. This also implies a lower bound of D for adaptive strategies, even with full exact sums: on that pair of tapes, erase e distinguishing queries and distribute the next 2t conflicting responses between the two tapes to obtain a common transcript. No branch of length at most D−1 can separate them.

For a partner cut u≠B, write U(u) for the reachable shifts in the seven-test window, in the same units. Endpoints have no additional checkpoint supplied, and the folded target concerns only the window. Both neighbors of B are forced, so every other partner shift is independent of the critical block. There are exactly **4,751** partners for which U(u) excludes −1 modulo 3, and **4,432** partners for which U(u) contains only zero modulo 3.

* To accept the **actual tape** and reject all wrong rows, leaving other correct-row tapes unconstrained, select any D of the 4,751 partners. Every corresponding check disagrees under every bad tape and agrees on the actual one. Conversely a single unsafe partner lets some bad tape agree at that coordinate, leaving distance at most D−1 from the true word. Thus precisely binom(4751,D) minimum banks work.
* To decide **actual-row equality on all legal tapes**, select any D of the 4,432 zero-residue partners. Conversely if a partner admits a nonzero residue, combine that option with the actual B choice to obtain a good tape that disagrees with reference on that check. The pure bad tape also disagrees there. The two therefore have distance at most D−1. Precisely binom(4432,D) minimum banks work.

These counts are for distinct intervals inside the fixed window with the yes/no reference-match format; the two-tape adaptive lower bound is not restricted to that output alphabet. The constructive bank saturates it wherever at least D qualifying partners exist. For either objective and D≤28, the first fourteen distance layers on both sides of B consist entirely of zero-residue partners. Therefore the minimum total rank span among D-query fixed banks is \(\lfloor (D+1)^2/4\rfloor\): buy \(B\pm1,B\pm2,\ldots\) in order of distance. The lower bound is the sum of the D shortest distinct intervals incident to B. At distance 15 a nonneutral and unsafe cut first appears.

For the replay, modify the local seam reader to inspect, rather than discard, the linked layers. Complete paths are factored at forced singleton positions. Comparing the full diagram roots verifies that the four changing cells all depend on the one block at B, in the indicated order.

```js
const audit = ()=>{
const max=93800000,P=[],comp=new Uint8Array((max>>1)+1);for(let q=3;q<max;q+=2)if(!comp[q>>1]){P.push(q);if(q*q<max)for(let j=q*q;j<max;j+=2*q)comp[j>>1]=1;}
const a=5415500,b=5420500,n=b-a,D=174;if(P.length<=b)throw Error('sieve');const raw=P.slice(a,b+1).slice(1).map((x,i)=>(x-P[a+i])/2);
const low=raw.map(x=>x<3?x:3+4*((x-3)>>2)+((x-3)&1)), high=low.map(x=>x<3?x:x+2);
function go(Q){
let A=[[0]];for(let i=0;i<n;i++){let w=[];for(const j of A[i])for(const t of new Set([low[i],high[i]])){const h=j+(t-raw[i])/2;if(Q.every(q=>(P[a+i+1]+4*h)%q)&&!w.includes(h))w.push(h);}A.push(w.sort((a,b)=>a-b));}
for(let i=n-1;i>=0;i--)A[i]=A[i].filter(v=>[low[i],high[i]].some(t=>A[i+1].includes(v+(t-raw[i])/2)));
const L=[],x=raw.slice();for(let j=0,i=1;i<=n;i++)if(i===n||A[i].length===1){let paths=[];function walk(k,v,w){if(k===i){paths.push(w);return;}for(const t of new Set([low[k],high[k]])){const h=v+(t-raw[k])/2;if(A[k+1].includes(h))walk(k+1,h,w.concat(t));}}walk(j,A[j][0],[]);L.push({j,i,paths});j=i;}
const dd=[],map=new Map(),memo=new Map();
function mk(v,c){if(c.every(x=>x===c[0]))return c[0];let s=v+":"+c.join();if(!map.has(s)){map.set(s,256+dd.length);dd.push([v,c,Math.max(...c.map(h=>h<256?h:dd[h-256][2]))]);}return map.get(s);}
function op(x,y){if(x===y)return 0;if(x>y)[x,y]=[y,x];if(y<256)return y-x;const key=x*4294967296+y;if(memo.has(key))return memo.get(key);const X=dd[x-256],Y=dd[y-256],v=Math.min(X?.[0]??Infinity,Y[0]);const z=mk(v,L[v].paths.map((_,p)=>op(X?.[0]===v?X[1][p]:x,Y[0]===v?Y[1][p]:y)));memo.set(key,z);return z;}
for(let v=0;v<L.length;v++){let z=L[v];for(let i=z.j;i<z.i;i++)x[i]=mk(v,z.paths.map(w=>w[i-z.j]));}
for(let t=1;t<=D;t++){memo.clear();for(let j=0;j<n-t;j++)x[j]=op(x[j],x[j+1]);}
let hot=[],non=[];for(let j=0;j<n-D;j++){const h=x[j]<256?x[j]:dd[x[j]-256][2];if(h>1)hot.push([a+j,h]);if(x[j]>=256)non.push(a+j);}
const id=L.findIndex(o=>a+o.j===5417987); const mini=(x)=>x<256?x:[L[dd[x-256][0]].j+a,dd[x-256][1].map(mini)];const target=5417988-a;const neutral=[],safe=[],both=[];for(let i=0;i<=n;i++)if(i!==target){const z=A[i];if(z.every(u=>u%3===0))neutral.push(a+i);if(z.every(u=>(u+1)%3!==0))safe.push(a+i);}return {Q,hot,non,named:L[id],probes:{safe:safe.length,neutral:neutral.length,minUnsafe:Math.min(...A.map((_,k)=>a+k===5417988||safe.includes(a+k)?Infinity:Math.abs(a+k-5417988))),minNonneutral:Math.min(...A.map((_,k)=>a+k===5417988||neutral.includes(a+k)?Infinity:Math.abs(a+k-5417988))),near:safe.sort((x,y)=>Math.abs(x-5417988)-Math.abs(y-5417988)||x-y).slice(0,16),nearNeutral:neutral.sort((x,y)=>Math.abs(x-5417988)-Math.abs(y-5417988)||x-y).slice(0,16),hotTree:hot.map(([i])=>mini(x[i-a]))},end:A[n],maxBlock:Math.max(...L.map(l=>l.paths.length)),variables:L.filter(l=>l.paths.length>1).length,nodes:dd.length};
}
const Q=[3,5,7,11,13,61,151];return {a,b,res:go(Q)};
};
const {res:r}=audit();const z=r.probes;
if(String(z.hotTree)!=='5417987,5,1,5417987,6,0,5417987,8,0,5417987,8,0'||z.safe!==4751||z.neutral!==4432||z.minUnsafe!==15||z.minNonneutral!==15)throw Error(JSON.stringify(r));
```

Archive parallels: [Golay centroid and projective collars](https://github.com/eliottcassidy2000/math/commit/fcb2395559fbe694e7295a2700a6a76f188f401f) distinguish a neutral reference from a moving phase; [ternary doubling](https://github.com/eliottcassidy2000/math/commit/1c30ce8fb435363836295b3fd1a3651fc34eef83) keeps the two signed alternatives alongside zero; and [rooted quartic circulants](https://github.com/eliottcassidy2000/math/commit/0938d0b769de9b230c2a98d1054c1881bb30e7a6) separate distinct physical reports from abstract distance. This does not claim a one-bit repair of the entire eight-million-gap row.
