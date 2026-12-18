# Global joint-prime compatibility changes between one, two and three hub returns

For the fixed cap-291 hub in the five-prime base wheel, a prime is **individually permissive at depth m** if it admits some sequence of m complete 180-gap first returns at some starting phase. We then ask whether *the same sequence* survives a set of such primes, with separate phases combined by CRT. The [29–43 obstruction](https://github.com/eliottcassidy2000/math/blob/7b62f7e7a27ac7745905b6b7c22005accda913a5/research/gilbreath-cap291-29-43-joint-hub-obstruction.md) extends to a complete classification at depth one, but behaves differently at depth two:

- **One return:** among *all* individually permissive primes, a finite bank is inconsistent exactly when it contains **both 29 and 43**. There is no higher-order obstruction outside that pair. With every other nontrivial restriction present, omitting 29 leaves 30 physical words; omitting 43 leaves eight.
- **Two returns:** **32 ordered sequences** survive every individually permissive prime. The survivors form an actual rectangle of eight first words by four second words.
- **Three returns:** **14,444 ordered sequences** survive every individually permissive prime. A seven-prime sub-bank already cuts down to the exact full-bank answer.

The acceptable bank is selected separately at each depth. In particular 29 and 43 are not individually permissive at depth two, so the 32-pair result does not override the one-return obstruction. “Every prime” means word admissibility under separate residue phases; a simultaneous starting residue is claimed for each *finite* bank by CRT, not for an infinite bank, and no prime realization is asserted.

## The finite reduction and exact phase alignment

Use the [five-block basis and exact offset sets](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md). For an m-tuple of words w_j, its start set at prime p is
```
{r in F_p : r + 60060j + o ≠ 0 for every j and every offset o of w_j}.
```
A finite choice of primes admits that tuple exactly when each of these sets is nonempty. CRT only synchronizes residue representatives **after the tuple is held fixed**. Every prime p>180m+1 is automatic for every tuple, since it has at most 180m+1 distinct endpoints. Thus each stated global result is a finite exhaustive calculation, not an extrapolation from the sample through 103.

For m=1 only four primes cut out a nonempty proper subset of the 108 word labels:
```
p        29   43   61   67
words    12   72   56  105
```
Intersecting the projections excluding 29 and excluding 43 gives 30 and 8 respectively, and the pair (29,43) is already disjoint. No larger well-formed bank can cause any new obstruction.

For m=2 the only nontrivial individually permissive primes are 61,73,79,101,103,107,109. After intersecting their projected allowed tuples in that order the counts are 576,288,72,32,32,32,32. Number the choices within each successive block from 0. The exact rectangle is:
```
first word:   {1,2}×{1,2}×{0}×{1}×{0,2}
second word:  {2}×{1}×{0}×{0,1}×{1,2}.
```
For m=3, start with the smallest summed phase-box size, from p=107. The primes 107,163,127,151,131,167,137 leave successively 279,936; 85,536; 60,912; 24,624; 17,496; 15,144; 14,444 physical tuples. The other individually permissive primes through 541 do not shrink the resulting set (there are 73 in total through 541, including the seven). Calling the seven a sufficient bank is not calling it inclusion-minimal.

## Exact replay

Generate blocks by the linked five-block replay. Keep deterministic blocks inside each offset set. Start-phase vectors use BigInt bitsets, one bit per legal binomial rectangle of word choices, so the tuple must keep a coherent starting phase through all returns.
```js
let O=[[]];for(const B of blocks)O=O.flatMap(A=>B.map(Q=>[...A,...Q]));
O=O.map(w=>[...new Set(w)]);
const P=[];for(let p=17;p<=541;p++)if([2,3,5,7,11,13,...P].every(q=>p%q))P.push(p);
const FULL=(1n<<108n)-1n;
const bank=P.filter(p=>p<=181).map(p=>[p,O.reduce((n,w,i)=>new Set(w.map(x=>x%p)).size<p?n|(1n<<BigInt(i)):n,0n)]).filter(([,m])=>m&&m!==FULL);
const pop=x=>x.toString(2).split("1").length-1;
if(bank.map(([p,m])=>p+":"+pop(m)).join()!=="29:12,43:72,61:56,67:105")throw Error("one return bank");
if((bank[0][1]&bank[1][1])||pop(bank.slice(1).reduce((z,[p,m])=>z&m,FULL))!==30||pop(bank.filter(([p])=>p!==43).reduce((z,[p,m])=>z&m,FULL))!==8)throw Error("antichain");
const joint = function joint(m,cap=1000000){
 let all=[];for(const p of P.filter(p=>p<=180*m+1)){
  const R=Array.from({length:p},()=>[]);for(let i=0;i<108;i++){const bad=new Uint8Array(p);for(const o of O[i])bad[(p-o%p)%p]=1;for(let r=0;r<p;r++)if(!bad[r])R[r].push(i);}
  const L=R.map((_,r)=>Array.from({length:m},(_,j)=>R[(r+60060*j)%p])).filter(X=>X.every(q=>q.length));
  const n=L.reduce((s,R)=>s+R.reduce((s,L)=>s*L.length,1),0);
  if(n)all.push({p,H:L,upper:n});
 }
 all.sort((a,b)=>a.upper-b.upper||a.p-b.p);
 const one=all[0];if(!one||one.upper>cap)return {m,small:one?.p,upper:one?.upper};
 const U=new Set;
 function go(l,j,s){if(j===m){U.add(s);return;}for(const n of l[j])go(l,j+1,108*s+n);}
 for(const row of one.H)go(row,0,0);
 const keys=[...U],decode=k=>Array.from({length:m},(_,j)=>Math.floor(k/108**(m-1-j))%108);
 let left=keys.map(k=>[k,decode(k)]);
 const counts=[];
 for(const {p,H} of all){const bit=Array.from({length:m},(_,j)=>Array(108).fill(0n));for(let k=0;k<H.length;k++){const v=1n<<BigInt(k);for(let j=0;j<m;j++)for(const i of H[k][j])bit[j][i]|=v;}
   left=left.filter(([_,v])=>{let k=bit[0][v[0]];for(let j=1;j<m&&k;j++)k&=bit[j][v[j]];return !!k;});
   counts.push([p,left.length]);if(!left.length)break;
 }
 return {m,first:one.p,initial:U.size,left:left.length,firstWord:left[0]?.[1],counts,possible:all.length};
};
const a=joint(2),b=joint(3);
if(a.left!==32||b.left!==14444||b.possible!==73)throw Error("joint frontier");
const changing=b.counts.filter((x,i,A)=>!i||x[1]!==A[i-1][1]);
if(JSON.stringify(changing)!=="[[107,279936],[163,85536],[127,60912],[151,24624],[131,17496],[167,15144],[137,14444]]")throw Error("three bank");
const D=[3,3,2,2,3],prod=A=>A.reduce((a,b)=>a*b,1);
function mark(A){let W=[0];for(let j=0;j<5;j++)W=W.flatMap(w=>A[j].map(x=>D[j]*w+x));return W;}
const L=mark([[1,2],[1,2],[0],[1],[0,2]]),R=mark([[2],[1],[0],[0,1],[1,2]]);
for(const p of P.filter(p=>p<=361)){
 const ok=Array.from({length:p},()=>new Uint8Array(108));
 for(let i=0;i<108;i++){
  const bad=new Uint8Array(p);for(const o of O[i])bad[(p-o%p)%p]=1;
  for(let r=0;r<p;r++)ok[r][i]=1-bad[r];
 }
 const phases=ok.map((_,r)=>r).filter(r=>ok[r].some(Boolean)&&ok[(r+60060)%p].some(Boolean));
 if(!phases.length)continue;
 for(const u of L)for(const v of R)if(!phases.some(r=>ok[r][u]&&ok[(r+60060)%p][v]))throw Error("rectangle");
}
```

The [hidden sieve interaction card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/signed-sieve-bipartite-covers.md) motivates the move: project prime guards onto **the same** physical target before intersecting. The [coherence-versus-cost atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md) separates compatible phase labels from compatible choices. The [mandatory-offset clock](https://github.com/eliottcassidy2000/abstract-structures/blob/4e2f7bc32faef0426880620d5edabe4a5f6fa657/concepts/fixed-fiber-ledger/gilbreath-hub-mandatory-offset-clock.md) provides the equal-advance invariant making the phase transfer exact. None proves a prime-run or Gilbreath result.
