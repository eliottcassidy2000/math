# Complete ten-guard odd-hole orbit, graph and coefficient-height census

22 December 2026. Extends [Hadamard's ten-guard global theorem](https://github.com/eliottcassidy2000/math/blob/666ea8b30f30f7a25f39f3fb3aeaea3c59b194ff/research/hadamard-ten-guard-global-odd-hole-and-minima.md): the least guard count of any complete, irredundant, distinct-prime, two-hit, nonbipartite arithmetic cover is ten and its period at that count must be 120. We use that independently audited lower bound to place all minimum covers in a single finite carrier, then independently enumerate the ACTUAL prime labels and phases. This is not the unrestricted smallest Sierpiński or Riesel multiplier theorem.

**Result:** 432 translation-normalized search leaves, 40,320 distinct order/phase banks (unordered equal-order slots), 42 affine orbits under x↦u*x+v modulo120 with u a unit. Restoring distinct prime labels gives 74,880 actual named prime/phase banks in 78 affine orbits. Every bank has the SAME four-element stabilizer, a Klein four group, and all overlap graphs fall into only nine isomorphism types. The least positive odd plus and minus coefficients admitting such a globally minimum-size *nonbipartite two-hit* cover are respectively 574530486103999 and 431734510458337.

## 1. Exact prime stock and search

The complete factorization of 2^120−1 has these distinct primes:
  3,5,7,11,13,17,31,41,61,151,241,331,1321,61681,4562284561.
The replay trial-divides each to its square root, removes all powers from 2^120−1, checks remainder 1, and computes every multiplicative order by successive doubling. The exact order stock is
  2:3; 3:7; 4:5; 5:31; 8:17; 10:11; 12:13; 15:151; 20:41; 24:241; 30:331; 40:61681; 60:61,1321; 120:4562284561.
In particular there is only ONE order-120 prime, whereas the unrestricted residual-size upper grant in the original global proof gave two. The resulting relaxed 672 leaves include 240 with unavailable duplicate-120 labels, not real arithmetic covers.

The independent period-120 search keeps sorted orders, a lifted period L dividing120, the once-covered and twice-covered masks and each previous guard's private mask. If the currently uncovered fraction is u, the smallest next order must be <= remaining_budget/u since remaining classes cover at most their reciprocal densities. Normalize the new phase to 0..gcd(L,d)−1 by translation through multiples of L, which fixes all earlier guards. Every actual cover has such a normalized branch, and all subprefixes preserve nonempty private witnesses because the final family is irredundant. Reject adds touching a double or erasing any previous private set. Any completed nonbipartite two-hit bank is kept. Exact search: 75,698 nodes, 432 leaves. This uses actual factorization, no prime-count overgrant, and no assumption that a maximum capacity is simultaneously attainable.

## 2. Affine symmetry and nine order profiles

A common translation and multiplication by a unit modulo120 preserve all congruence intersections and private witnesses, and preserve orders. Quotient only permutations of equal-order slots. Since every valid bank has period120, the translation action here is free (also checked directly). For each of the 432 leaves canonicalize the orbit by lexicographically minimizing the sorted array of (order,phase) under all 120*32 affine maps.

There are exactly 42 orbits, distributed as follows:

| order profile | affine orbits |
|---|---:|
| 2,3,4,12,15,20,24,30,40,60 | 6 |
| 2,3,4,12,15,20,24,30,40,120 | 6 |
| 2,3,4,12,15,20,24,30,60,120 | 6 |
| 2,3,4,12,15,20,24,40,60,60 | 3 |
| 2,3,4,12,15,20,24,40,60,120 | 6 |
| 2,3,4,12,15,20,24,60,60,120 | 3 |
| 2,3,4,12,20,24,30,40,60,60 | 3 |
| 2,3,4,12,20,24,30,40,60,120 | 6 |
| 2,3,4,12,20,24,30,60,60,120 | 3 |

For the listed representatives, every stabilizer is exactly
  x, 31x+30, 61x+60, 91x+90  (mod120).
The nonidentity elements square to identity and the product of the first two is the third. It is therefore V4, not a cyclic subgroup of order4. All order/phase banks have affine orbit size 3840/4=960, including those with repeated order60. Stabilizers for different representative choices are conjugate. Crucially the stabilizer fixes each named slot, not just the unordered pair of order60 classes. Thus 42*960=40320 order/phase banks, while six orbits have no order60 slot and the other 36 have exactly two possible prime assignments (one slot with two alternatives, or two slots in either order). This gives 78 named orbits and 74880 named phase systems. The named affine action is a bijection of covers, not an assertion that it fixes their least CRT coefficient.

## 3. Nine graph types

For each affine representative form adjacency by the exact CRT test r_i=r_j mod gcd(d_i,d_j). Classify by degree-preserving backtracking isomorphism, count induced pentagons by five-subsets inducing all degrees two, and count all proper 3-colorings with three named colors. The nine graph types have distinct degree multisets, so the degree multiset separates them within this narrowly defined class; it does not classify the finer phase orbits in general.

| affine orbit count (unnamed) | single-hit phases | induced C5 count | proper 3-colorings |
|---:|---:|---:|---:|
|6|72|3|360|
|6|73|3|540|
|6|74|3|720|
|3|74|2|504|
|6|75|2|756|
|3|76|2|1008|
|3|78|1|720|
|6|79|1|1080|
|3|80|1|1440|

All have an odd hole and admit 3-colorings, so none realizes the open four-layer question on three prime axes. There are 18 affine orbits with three pentagons, 12 with two, and 12 with one. Literal graph isomorphism, arithmetic phase equivalence, and actual prime naming are three different quotients.

## 4. Sharp height inside this minimum odd-hole class

For each of the 78 named affine representatives restore its entire affine orbit, deduplicating repeated affine presentations. Given actual named primes p_i and phases r_i, solve k=−2^(−r_i) mod p_i for the plus sign, and take its least positive odd representative modulo 2M, M=product p_i. The least positive odd representative for the minus sign is its reflection 2M−k. Any other positive odd representative is larger by multiples of 2M. Across all 74,880 named phase banks (13 distinct prime products), every least positive representative already exceeds the largest prime in its bank, so the equality-to-guard exception is absent.

Minimum plus k=574530486103999:
  primes [3,7,5,13,151,41,241,331,61681,61];
  phases [1,2,0,10,3,6,18,12,30,54];
  period of positive odd coefficient progression 5072823224646998730.

Minimum minus k=431734510458337:
  primes [3,7,5,13,151,41,241,61681,1321,61];
  phases [0,2,3,9,7,9,1,13,25,1];
  period of positive odd coefficient progression 20245315648817780430.

The result prices the coefficient height only WITH the minimum-size nonbipartite two-hit witness requirement. It says nothing about the much smaller bipartite minimum multipliers or about odd-hole covers with more than ten guards.

## Three archival routes

* [August affine Keller stabilizer gate](https://github.com/eliottcassidy2000/math/commit/a61d630917f0d6666e96533fc9874cf9a33fc047) distinguishes point stabilizers from the orbit group. Here a literal common affine V4 fixes every slot of the minimal cover; no Keller conclusion.
* [March Petersen chromatic P(3) census](https://github.com/eliottcassidy2000/math/commit/af55324467427cd5af5e63291532302030a4794e) motivates reading a pentagon graph by its named-color count, not just chromatic number; nine types here have distinct exact coloring and cycle profiles.
* [March eleven-view metagraph quotient analysis](https://github.com/eliottcassidy2000/math/commit/f96cca4733de3f6775545effd32804a40350f9dc) separates a group's stabilizer-weighted orbit quotient from the graph shape. Here the three levels 74880 named banks / 42 unnamed affine orbits / 9 graphs are exact rather than a numerical analogy.

## Standalone exact JavaScript replay

```js
const leaves=(()=>{const P=[3,5,7,11,13,17,31,41,61,151,241,331,1321,61681,4562284561],L0=120;
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
let nn=(1n<<120n)-1n,stock={};for(let p of P){let b=BigInt(p);for(let i=2n;i*i<=b;i++)if(b%i===0n)throw Error("composite");while(nn%b===0n)nn/=b;let v=1n,d=0;do{v=v*2n%b;d++}while(v!==1n);(stock[d]??=[]).push(p)}if(nn!==1n)throw Error('unfactored');
const ds=Object.keys(stock).map(Number).sort((a,b)=>a-b),taken={},leaves=[],bits=Array.from({length:L0},(_,i)=>1n<<BigInt(i));
function pop(b){let n=0;while(b){b&=b-1n;n++}return n}
const cache=new Map;function mask(L,d,r){let k=L+':'+d+':'+r;if(cache.has(k))return cache.get(k);let m=0n;for(let i=r;i<L;i+=d)m|=bits[i];cache.set(k,m);return m}
function lift(x,L,N){let y=0n;for(let t=0;t<N;t+=L)y|=x<<BigInt(t);return y}
let nodes=0;
function go(D,R,L,one,two,priv){
 nodes++;let U=((1n<<BigInt(L))-1n)^one;if(!U){if(L!==120||D.length!==10)return;let col=Array(10).fill(-1),bip=true,adj=Array.from({length:10},()=>[]);for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if((R[i]-R[j])%gcd(D[i],D[j])===0){adj[i].push(j);adj[j].push(i)}
 for(let i=0;i<10;i++)if(col[i]<0){col[i]=0;let q=[i];for(let j=0;j<q.length;j++)for(let v of adj[q[j]])if(col[v]<0){col[v]=1-col[q[j]];q.push(v)}else if(col[v]===col[q[j]])bip=false}if(!bip)leaves.push([D,R,L]);return}
 let rem=10-D.length;if(!rem)return;let H=Math.floor(rem*L/pop(U)),lo=D.at(-1)||2;
 for(let d of ds){if(d<lo)continue;if(d>H)break;if((taken[d]||0)>=stock[d].length)continue;let N=lcm(L,d);if(L0%N)continue;let O=lift(one,L,N),T=lift(two,L,N),privs=priv.map(x=>lift(x,L,N));
 taken[d]=(taken[d]||0)+1;for(let r=0;r<gcd(L,d);r++){let b=mask(N,d,r),fresh=b&~O;if(!fresh||b&T)continue;let Q=privs.map(x=>x&~b);if(Q.some(x=>!x))continue;go(D.concat(d),R.concat(r),N,O|b,T|(O&b),Q.concat(fresh))}taken[d]--;
 }
}
go([],[],1,0n,0n,[]);
console.log({nodes,leaves:leaves.length,stock});return leaves;})();
const classification=(leaves=>{const gcd=(a,b)=>b?gcd(b,a%b):a;const pstock={2:[3],3:[7],4:[5],5:[31],8:[17],10:[11],12:[13],15:[151],20:[41],24:[241],30:[331],40:[61681],60:[61,1321],120:[4562284561]};
const units=Array.from({length:120},(_,i)=>i).filter(x=>gcd(x,120)===1);
function key(D,R){let pairs=D.map((d,i)=>[d,R[i]]).sort((a,b)=>a[0]-b[0]||a[1]-b[1]);return pairs.map(x=>x.join(":")).join(",")}
function orbit(D,R,only=false){let s=new Set;for(let u of (only?[1]:units))for(let v=0;v<120;v++)s.add(key(D,R.map((r,i)=>(u*r+v)%D[i])));return s}
let types=new Map,invalid=0;
for(const [D,R,L] of leaves){if(D.some(d=>D.filter(x=>x===d).length>(pstock[d]?.length||0))){invalid++;continue}
 let O=orbit(D,R),canon=[...O].sort()[0];if(!types.has(canon))types.set(canon,{D,R,orbit:O.size,translation:orbit(D,R,true).size,raw:0});types.get(canon).raw++}
let res=[...types.entries()].map(([key,x])=>({key,...x}));return {invalid,valid:leaves.length-invalid,orbits:res.length,patterns:[...new Set(res.map(x=>x.D.join(",")))],types:res};
})(leaves);
const summary=(types=>{const gcd=(a,b)=>b?gcd(b,a%b):a;const units=Array.from({length:120},(_,i)=>i).filter(x=>gcd(x,120)===1);
function key(D,R){return D.map((d,i)=>[d,R[i]]).sort((a,b)=>a[0]-b[0]||a[1]-b[1]).map(x=>x.join(":")).join(",")}
function graph(D,R){let n=D.length,adj=Array.from({length:n},()=>Array(n).fill(false));for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if((R[i]-R[j])%gcd(D[i],D[j])===0)adj[i][j]=adj[j][i]=true;return adj}
function iso(A,B){let n=A.length,deg=A.map(r=>r.filter(Boolean).length),deg2=B.map(r=>r.filter(Boolean).length);if(deg.slice().sort().join()!=deg2.slice().sort().join())return false;
 let C=deg.map((d,i)=>deg2.flatMap((e,j)=>d===e?[j]:[])),ord=Array.from({length:n},(_,i)=>i).sort((i,j)=>C[i].length-C[j].length||deg[j]-deg[i]),map=Array(n).fill(-1),used=0;
 function f(k){if(k===n)return true;let i=ord[k];for(let j of C[i])if(!(used>>j&1)&&ord.slice(0,k).every(v=>A[i][v]===B[j][map[v]])){used|=1<<j;map[i]=j;if(f(k+1))return true;used^=1<<j;map[i]=-1}return false}return f(0)
}
function colorings(A){let n=A.length,c=Array(n).fill(-1),order=Array.from({length:n},(_,i)=>i).sort((i,j)=>A[j].filter(Boolean).length-A[i].filter(Boolean).length),cnt=0;
 function f(k){if(k===n){cnt++;return}let i=order[k];for(let j=0;j<3;j++)if(A[i].every((v,w)=>!v||c[w]!==j)){c[i]=j;f(k+1);c[i]=-1}}f(0);return cnt}
let groups=[],pat={},named=0,namedOrbit=0,stab={},singleHist={},pentHist={};
for(let {D,R,orbit} of types){let A=graph(D,R),has=D.filter(x=>x===60).length,st=[];
for(let u of units)for(let t=0;t<120;t++){let V=R.map((r,i)=>(u*r+t)%D[i]);if(key(D,V)===key(D,R))st.push({u,t,swap:V.some((x,i)=>x!==R[i])})}
let n=D.length,pent=0;for(let k=0;k<1<<n;k++){let V=Array.from({length:n},(_,i)=>i).filter(i=>k>>i&1);if(V.length===5&&V.every(i=>V.filter(j=>A[i][j]).length===2))pent++}
let singles=Array.from({length:120},(_,i)=>D.filter((d,j)=>i%d===R[j]).length).filter(x=>x===1).length;
let group=groups.find(g=>iso(g.A,A));if(!group){group={A,cnt:0,deg:A.map(r=>r.filter(Boolean).length).sort((a,b)=>a-b),pent,colorings:colorings(A),singles:[]};groups.push(group)}group.cnt++;group.singles.push(singles);
let assignments=has?2:1;named+=orbit*assignments;namedOrbit+=assignments/(st.some(x=>x.swap)?2:1);let pk=D.join(",");pat[pk]=(pat[pk]||0)+1;let sk=st.map(x=>x.u+":"+x.t).join(",");stab[sk]=(stab[sk]||0)+1;singleHist[singles]=(singleHist[singles]||0)+1;pentHist[pent]=(pentHist[pent]||0)+1;
}return {groups:groups.map(({A,...g})=>({...g,singles:[...new Set(g.singles)]})),pat,named,namedOrbit,stab,singleHist,pentHist}
})(classification.types);
if(leaves.length!==432||classification.orbits!==42||summary.named!==74880||summary.namedOrbit!==78||summary.groups.length!==9||Object.keys(summary.stab).join()!=="1:0,31:30,61:60,91:90")throw Error("census");
console.log({valid:classification.valid,orbits:classification.orbits,summary});
const heights=(types=>{const stock={2:[3],3:[7],4:[5],5:[31],8:[17],10:[11],12:[13],15:[151],20:[41],24:[241],30:[331],40:[61681],60:[61,1321],120:[4562284561]},gcd=(a,b)=>b?gcd(b,a%b):a;
function pow(a,n,p){let v=1n;while(n){if(n&1n)v=v*a%p;a=a*a%p;n>>=1n}return v}
const units=Array.from({length:120},(_,i)=>i).filter(x=>gcd(x,120)===1);
let min=[null,null],win=[],count=0,modHist={},adjustments=0;
for(let {D,R} of types){let maps=[[]];for(let d of D)maps=maps.flatMap(a=>stock[d].filter(p=>!a.includes(p)).map(p=>a.concat(p)));
 for(let P of maps){let B=P.map(BigInt),M=B.reduce((x,p)=>x*p,1n),U=B.map(p=>(M/p)*pow((M/p)%p,p-2n,p)),Q=B.map((p,i)=>Array.from({length:D[i]},(_,r)=>(p-pow(2n,BigInt((D[i]-r)%D[i]),p))%p*U[i]%M));
 let seen=new Set;for(let u of units)for(let v=0;v<120;v++){let phase=R.map((r,i)=>(u*r+v)%D[i]),key=phase.join(",");if(seen.has(key))continue;seen.add(key);let k=phase.reduce((s,r,i)=>s+Q[i][r],0n)%M;if(k%2n===0n)k+=M;let z=[k,2n*M-k];for(let sign=0;sign<2;sign++){let x=z[sign];if(x<=BigInt(Math.max(...P))){x+=2n*M;adjustments++;}if(min[sign]===null||x<min[sign]){min[sign]=x;win[sign]={D,P,phase,M:String(2n*M),x:String(x)}}}count++;}modHist[String(M)]=(modHist[String(M)]||0)+seen.size;
 }}
return {min:min.map(String),win,count,adjustments,moduli:Object.keys(modHist).length};})(classification.types);
if(heights.count!==74880||heights.adjustments||heights.min.join(',')!=='574530486103999,431734510458337')throw Error('height');console.log(heights);
```
