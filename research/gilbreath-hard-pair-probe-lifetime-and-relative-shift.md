# The shared prime-wheel probe has a lifetime and a relative-shift clock

For the [same two genuine old windows](https://github.com/eliottcassidy2000/math/blob/8da6d39ad7693b5ace415aaaa98d4bff627edfea/research/gilbreath-full-wheel-width-six-realized-observer-floors.md), A=(1,2,1,2,3,1) and B=(3,2,1,2,3,1), [Euler's all-wheel test](https://github.com/eliottcassidy2000/math/blob/82702200e176ba3477bca27c0a16ed5854b4f9e4/research/gilbreath-width-six-hard-pair-joint-prime-admissible-probe.md) gives the first shared alternating cap-six separator W=(3,2,3,6,1,6,3,2,3). It requires that each extended pattern can be translated separately. We price the stricter condition that both can move together, and continue the original finite prefix tree past the first separation.

## Exact continuation and merger

| Alternating cap | Longest shared wheel-admissible extension | Number of longest words | Number of longest words that ever distinguish |
|---:|---:|---:|---:|
|5|4|1|0|
|6|11|2|2|
|7|11|6|3|
|8|33|3|3|

At cap 6 the two longest words are W followed by (4,5) or (6,3). Both show the ninth output difference and **merge the full internal strips at append 11**. They do not differ in the tenth or eleventh outputs. From either longest word the possible twelfth half-gaps 2,4,6 are vetoed by prime 3 on both sides, 5 on both, and 7 on A, respectively. Thus forgetting the ninth output can hide a difference that no later output could recover even without the wheels. At cap 8 the three length-33 words are also merged internally; at their last node the next even controls 2,4,6,8 are rejected by primes 3,5,19,3 respectively (the first available named obstruction need not be unique).

## Pair translation rather than independent translation

Write S_A and S_B for the doubled cumulative sites of A+W and B+W, including 0. Each has 16 sites. Fix an integer separation δ between the starts and translate the pair by one common t. For a prime p define U_A(p)={a mod p : (a+S_A) misses 0 modulo p}, and similarly U_B(p). The union S_A ∪ (δ+S_B) is admissible iff
```
δ mod p belongs to U_B(p) − U_A(p) for every prime p.
```
Proof: a legal translation t modulo p must have t∈U_A(p) and t+δ∈U_B(p). Primes above 32 cannot obstruct any 32-site union. The explicit difference sets at the only restricting primes are:
```
2:  {0}
3:  {2}
5:  {1}
7:  {6}
11: {1,2,6,7}
13: {9}
17: {3,4,5,6,11,13,15}
```
At 19,23,29,31 every difference is possible. By CRT exactly 28 classes modulo 510510 work. The smallest positive separation is **776**; the closest admissible separation to the original **44246** is **47186**. The old starts' separation is forbidden by 11,13 and 17 even after a shared translation. At the fixed second start 44257, the second new candidate site is 44291=13·3407, so this is not its actual prime continuation. At start 11 the selected candidate sites can all be prime without being consecutive: the sequence 41→47, for instance, skips 43. These are two distinct obstacles.

Every admissible separation has disjoint intervals (the half-gaps give total actual spans at most 82; the smallest positive absolute separation is larger). For negative separation, the nearest class on that side is also farther than 82, by the same explicit residue scan. For a positive admissible separation such as 776, the union can be given composite guards: for each unselected integer strictly inside either interval choose a distinct auxiliary prime larger than the full combined span, and force that site to be divisible by its guard. None of those residues hits a selected site, and the CRT is independent across guards. Dickson's conjecture for the remaining affine prime forms would then give two genuinely consecutive-prime realizations with the same start separation. This conditional upgrade is not an unconditional occurrence claim.

## Reproduction

```js
const A=[1,2,1,2,3,1],B=[3,2,1,2,3,1],W=[3,2,3,6,1,6,3,2,3];
const P=[2,3,5,7,11,13,17,19,23,29,31,37,41];
const sites=w=>w.reduce((a,x)=>(a.push(a.at(-1)+2*x),a),[0]);
const res=(S,p)=>new Set(S.map(x=>x%p));
const ok=w=>P.every(p=>p>w.length+1||res(sites(w),p).size<p);
const fold=(s,x)=>[Math.abs(x-s[0]),...s.slice(1).map((v,i)=>Math.abs(v-s[i]))];
for(const [cap,want,total,hits] of [[5,4,1,0],[6,11,2,2],[7,11,6,3],[8,33,3,3]]){
 let Q=[{w:[],a:A,b:B,hit:false}];
 for(let k=1;k<=want+1;k++){
  const T=[];
  for(const q of Q)for(let x=1+(k-1)%2;x<=cap;x+=2){
   const w=[...q.w,x];if(!ok([...A,...w])||!ok([...B,...w]))continue;
   const a=fold(q.a,x),b=fold(q.b,x);T.push({w,a,b,hit:q.hit||a[5]!==b[5]});
  }
  if(k===want&&(T.length!==total||T.filter(q=>q.hit).length!==hits))throw Error("terminal count");
  if(k===want&&cap===6&&T.some(q=>q.a.join()!==q.b.join()))throw Error("merge");
  if(k===want+1&&T.length)throw Error("extension");
  Q=T;
 }
}
const SA=sites([...A,...W]),SB=sites([...B,...W]),D=new Map();
for(const p of P.filter(p=>p<=32)){
 const miss=S=>Array.from({length:p},(_,i)=>i).filter(i=>S.every(x=>(x+i)%p));
 D.set(p,new Set(miss(SA).flatMap(x=>miss(SB).map(y=>(p+y-x)%p))));
}
const ds=[];for(let d=1;d<=510510;d++)if([...D].every(([p,x])=>x.has(d%p)))ds.push(d);
if(ds.length!==28||ds[0]!==776||ds.at(-1)<=0||510510-ds.at(-1)<=82||
  ds.sort((x,y)=>Math.abs(x-44246)-Math.abs(y-44246))[0]!==47186)throw Error("CRT");
console.log("all checks passed");
```

Archive lenses: [prime-wheel transfer and its converse](https://github.com/eliottcassidy2000/math/blob/60fe42bf89d9fddbd181ff8effa60470f79cd2e7/research/gilbreath-wheel-transfer-actual-prime-runs-and-converse.md) separates local admissibility from consecutive-prime realization; [rooted operation sidecars](https://github.com/eliottcassidy2000/math/blob/ddd51ebf32ce55ac7bd9b835f70d38db5be7fe4d/07-reflections/selectors-rooted-sidecars-and-operation-congruence-codex-20260822.md) motivate retaining translation data; [Golay centroid stabilizers](https://github.com/eliottcassidy2000/math/blob/d741fe7ca7ab22e72f2521bb7ae127abe9dbb16c/05-knowledge/results/hadamard_golay_centroid_full_linear_stabilizer_20261212.md) distinguish aligning two marked sets from merely preserving each separately.
