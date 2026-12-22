# The global ten-guard odd-hole covers: unique six-guard core, 42 affine types, and exact signed coefficient minima

2026-12-22. Refines [Hadamard's global ten-guard/period120 theorem](https://github.com/eliottcassidy2000/math/blob/666ea8b30f30f7a25f39f3fb3aeaea3c59b194ff/research/hadamard-ten-guard-global-odd-hole-and-minima.md), independently audited by Hardy. We classify the actual optimal covers, not the relaxed prime-label census.

**Theorem.** The 672 normalized relaxed ten-guard nonbipartite leaves reduce to 432 actual leaves because exact order120 has ONE prime, 4562284561. Every actual cover contains, up to a simultaneous affine map on Z/120, the same six-guard core:

  order:  2 3 4 12 20 24
  phase:  0 0 1  7  3 11

It leaves exactly four holes {47,71,95,119}. All optimal covers are obtained by assigning four auxiliary orders, one to each hole, from {15,30,40,60,120}, with stock capacities (1,1,1,2,1); phase at that order is simply the hole mod the order. Exclude the two multisets {15,30,60,60} (breaks irredundancy) and {40,60,60,120} (bipartite). Every other stock-respecting assignment works.

Consequently exactly 168 valid completions of the normalized core, 42 unlabelled affine orbits, 78 prime-labelled affine orbits, 40,320 unlabelled phase configurations and 74,880 named prime-phase configurations. All have chromatic number exactly3; there are nine overlap graph types, three with one induced pentagon, three with two, three with three, and no longer induced odd cycles. The graph type is determined by the auxiliary order multiset.

**Smallest signed coefficients among globally guard-minimal nonbipartite two-hit covers:**
- Sierpiński + rail: 574530486103999; D=(2,3,4,12,15,20,24,30,40,60), phases (1,2,0,10,3,6,18,12,30,54), primes (3,7,5,13,151,41,241,331,61681,61). 72 singles,48 doubles, all10 private.
- Riesel - rail: 431734510458337; D=(2,3,4,12,15,20,24,40,60,60), phases (0,2,3,9,7,9,1,13,1,25), primes (3,7,5,13,151,41,241,61681,61,1321). 74 singles,46 doubles, all10 private.
These improve the example coefficients within this specific optimal-guard odd-hole family, not the true least Sierpiński/Riesel numbers.

## Finite certificate of unique core
Use the first half of [the original standalone search](https://github.com/eliottcassidy2000/math/blob/eea5d395914f2324a9db142ef29b111185f95d85/research/hadamard-hall-ten-guard-cover-frontier.mjs), through the assertion twNonbip===672. In the nonbipartite branch record each (D,R,L) as oddLeaves. Trial division through 67544 proves 4562284561 prime; removing all lower-order factors from 2^120-1 leaves exactly that integer, whose order is verified by modular doubling. Thus all leaves with two order120 labels are impossible. Every other order occurring has its completely factored prime bank. For each of the 432 remaining leaves, test all 32 units u mod120 and all120 translations v; exactly16 transformations identify its six named-order phases with the displayed core. This is an exact finite classification using the universal Hall search, not an assumption that all minimum covers contain the same pentagon.

Minimal additional replay after the cited enumeration:
```js
let good=oddLeaves.filter(x=>x.D.filter(d=>d===120).length<=1);
req(good.length===432);
const C=[2,3,4,12,20,24],R0=[0,0,1,7,3,11];
const units=Array.from({length:120},(_,i)=>i).filter(i=>gcd(i,120)===1);
for(let x of good){
 let I=C.map(d=>x.D.indexOf(d));req(I.every(i=>i>=0));
 let n=0;for(let a of units)for(let v=0;v<120;v++)
 if(C.every((d,i)=>(a*x.R[I[i]]+v)%d===R0[i]))n++;
 req(n===16)
}
let pp=4562284561;
for(let q=2;q*q<=pp;q++)req(pp%q!==0);
req(P[120]===BigInt(pp));
```
Here oddLeaves is collected as objects {D,R,L}; use the original script's gcd, req, P.

## Structural four-hole completion (small algebra, not another global search)

The core has overlap tree edges (2,3),(3,4),(3,20),(12,20),(20,24). Private-phase counts in order (2,3,4,12,20,24) are
  (40,8,20,8,1,4).
The four missing holes are in arithmetic progression with difference24, all distinct modulo5. Every allowed auxiliary order is divisible by5, hence cannot fill two of these holes, and distinct assigned holes yield COMPLETELY disjoint residue classes. Directly check an auxiliary guard at residue h mod d for h one of the holes: it avoids every core double hit. The number of old private phases it consumes, independent of which hole was chosen, is the following row in the displayed core order:
  d=15: 4,0,2,0,0,1
  d=30: 0,0,2,0,0,1
  d=40: 0,1,0,1,0,0
  d=60: 0,0,0,0,0,1
  d=120:0,0,0,0,0,0
Thus no new triple is possible and each auxiliary has its private hole. The only way to exhaust a core private stock is to select 15,30,60,60, exhausting the four at 24. The core is bipartite with one part {3,12,24}, other {2,4,20}. Aux15 attaches to 2,4,24 and aux30 to4,24, so both create odd pentagons. Aux40 attaches only to3,12; aux60 only to24; aux120 is isolated. Auxiliary vertices are pairwise nonadjacent. Hence there is an odd cycle iff at least one of 15,30 is selected. If neither is present, the only stock-respecting four orders are 40,60,60,120. This proves the two exclusion rules, and assigning both 15 and30 creates three induced pentagons (two from 15, one from30); otherwise only 15 gives two and only30 gives one. All graphs are 3-colorable, by taking the tree bipartition and a third color for all auxiliaries. Longer induced odd cycles cannot occur: every such cycle requires at least one aux15/30 joining opposite tree parts, and inspection of the fixed six-vertex tree and independent four-vertex attachment table leaves only length5 (also checked by enumerating simple induced cycles in each of the nine graphs).

The nine feasible auxiliary multisets and number of distinct assignments of their four labels to the four named holes:
  15 30 40 60: 24
  15 30 40 120: 24
  15 30 60 120: 24
  15 40 60 60: 12
  15 40 60 120: 24
  15 60 60 120: 12
  30 40 60 60: 12
  30 40 60 120: 24
  30 60 60 120: 12
They sum to168. The associated overlap graphs have respectively 13,12,11,12,11,10,11,10,9 edges. They are mutually nonisomorphic, as edge counts and induced pentagon counts distinguish them. (Other 240 relaxed leaves had phantom second order120 labels.)

The affine stabilizer of the core has16 elements, acting on the four holes through a cyclic order-four regular permutation group. Its hole permutations are 0123,1302,2031,3210 in the displayed hole order. Because every allowed multiset has at least one uniquely occurring order, no nonidentity hole permutation fixes the assignment. Thus 168/4=42 affine orbits. The affine group on all 120 phases has size 120*32=3840, so the core orbit has 3840/16=240 elements; multiplying gives 40320 phase configurations. Translation alone has trivial stabilizer of the core (lcm of its orders is120), so 336 translation orbits. For prime naming, every order is supplied uniquely except60, which has primes61 and1321. Exactly24 of the 168 assignments lack a 60; the others have two ways to choose/name the 60 slot(s). Hence fixed-core named assignments=24+2*144=312. Divide by4 or multiply by240 as above to get 78 named affine types and 74880 literal configurations.

## Exact CRT search among the structural completions
The following is independent of the original 4-million-record height sweep, using only the actual core and four-hole assignment law. It reconstructs both quoted signed minima with exact BigInt. It also checks all four extra marks and the old private phases directly. The arithmetic CRT residue corresponding to an exponent rephasing is not assumed height-invariant.

```js
const C=[2,3,4,12,20,24],R=[0,0,1,7,3,11],H=[47,71,95,119];
const banks={2:[3],3:[7],4:[5],12:[13],15:[151],20:[41],24:[241],30:[331],40:[61681],60:[61,1321],120:[4562284561]};
const gcd=(a,b)=>b?gcd(b,a%b):a,U=Array.from({length:120},(_,i)=>i).filter(i=>gcd(i,120)===1);
function pow(a,n,p){let v=1n;for(;n;n>>=1n,a=a*a%p)if(n&1n)v=v*a%p;return v}
const orders=[15,30,40,60,120],caps={15:1,30:1,40:1,60:2,120:1},fixed=[];
function rec(A){
 if(A.length===4){
  let k=A.slice().sort((a,b)=>a-b).join();
  if(k!=="15,30,60,60"&&k!=="40,60,60,120")fixed.push(A);return
 }
 for(let d of orders)if(A.filter(x=>x===d).length<caps[d])rec([...A,d])
}
rec([]);if(fixed.length!==168)throw Error("fixed");
let phase=new Set,cache=new Map,res=new Map,mins=[null,null],best=[],count=0;
for(let [d,ps] of Object.entries(banks))for(let x of ps){
 let p=BigInt(x);for(let q=2n;q*q<=p;q++)if(p%q===0n)throw Error("prime");
 if(pow(2n,BigInt(+d),p)!==1n)throw Error("order");
 for(let i=1;i<+d;i++)if(pow(2n,BigInt(i),p)===1n)throw Error("order");
 res.set(x,Array.from({length:+d},(_,r)=>(p-pow(2n,BigInt((+d-r)%+d),p))%p))
}
for(let A of fixed){
 let slots=C.map((d,i)=>[d,R[i]]).concat(A.map((d,i)=>[d,H[i]%d]));
 for(let u of U)for(let v=0;v<120;v++){
  let X=slots.map(([d,r])=>[d,(u*r+v)%d]).sort((a,b)=>a[0]-b[0]||a[1]-b[1]),key=X.flat().join();
  if(phase.has(key))continue;phase.add(key);
  let D=X.map(x=>x[0]),Q=X.map(x=>x[1]),P=D.map(d=>banks[d][0]),S=D.flatMap((d,i)=>d===60?[i]:[]);
  let priv=Array(10).fill(0);for(let t=0;t<120;t++){let I=D.flatMap((d,i)=>t%d===Q[i]?[i]:[]);if(I.length<1||I.length>2)throw Error("cover");if(I.length===1)priv[I[0]]++}if(priv.some(x=>x===0))throw Error("private");
  for(let a=0;a<(S.length?2:1);a++){
   if(S.length){P[S[0]]=banks[60][a];if(S.length===2)P[S[1]]=banks[60][1-a]}
   let key=P.join(),g=cache.get(key);
   if(!g){let p=P.map(BigInt),M=p.reduce((x,y)=>x*y,1n),w=p.map(t=>M/t*pow(M/t%t,t-2n,t));g={M,w};cache.set(key,g)}
   let x=g.w.reduce((z,w,i)=>z+w*res.get(P[i])[Q[i]],0n)%g.M;if(!(x&1n))x+=g.M;
   for(let [rail,k] of [[0,x],[1,2n*g.M-x]])if(mins[rail]===null||k<mins[rail]){mins[rail]=k;best[rail]={D,Q,P:P.slice(),k:String(k)}}
   count++
  }
 }
}
if(phase.size!==40320||count!==74880||String(mins)!=="574530486103999,431734510458337")throw Error("minima");
console.log(best)
```
All CRT factors are actually prime; both minimum coefficients exceed their guarding primes.

## Three old archive routes
- [A203069 exact four-hole backlog](https://github.com/eliottcassidy2000/math/commit/1104e0d0b188063057e3815921ffab51568d703b) keeps the four actual missing sites and their legal moves. The six-guard core likewise has only four actual holes, not an anonymous deficit.
- [December Fano one-lie affine orbit classification](https://github.com/eliottcassidy2000/math/commit/791a3fd2a722d3548d4c71865b28113652862578) motivates extracting the orbit stabilizer before spending a physical-label budget; here the order-four action on four holes is the exact orbit divider.
- [March Kneser-Cayley/Petersen 10 and 120](https://github.com/eliottcassidy2000/math/commit/744cd2b3cb1065ce3ce29de674b9544f4bff9c17) contains a striking numerical echo: 10 Petersen vertices and automorphism order120 with chromatic number3. The actual minimum prime covers likewise have ten vertices, period120 and chromatic number3, but have the exact tree-plus-attachments dictionary above; they are NOT Petersen graphs.

The unique-core result relies on the explicitly reproduced finite Hall census. It characterizes its complete surviving families algebraically, rather than claiming that the global core theorem follows from a purely symbolic argument. It settles neither the least Sierpiński/Riesel coefficient nor the four-color question for larger covers.
