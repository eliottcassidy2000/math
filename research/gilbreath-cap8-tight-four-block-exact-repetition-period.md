# The tight Gilbreath four-block has an exact repetition period

Use the four marked windows A′, A, C, C′ and offsets (0,32868646230,163542359400,1019146938810) from [Kaczynski's sharp four-start modular span](https://github.com/eliottcassidy2000/math/blob/a3910a518fa9b59f19fbc2a53020705832e8b810/research/gilbreath-cap8-fold39-four-window-trillion-span.md). Ask for a disjoint translated copy of the *whole fixed block*, with the same marked starts modulo the original wheel. The smallest period for two copies is
```
D = 2440459728912534083714319360
  = 18944 × 128824943460332246817690.
```
This yields eight modularly admissible windows with start span 2440459728912535102861258170. It is an exact optimum in the fixed-block repetition grammar, not a lower bound for arbitrary eight starts and not an assertion of actual prime realizations.

## Circular gap criterion

Let U be all the prime-required sites, measured from the first start. At prime p set S=U mod p. The case p|D leaves the admissible S unchanged. Otherwise scale by D⁻¹ in F_p; the union of R copies becomes D⁻¹ S + {0,…,R−1}. These one-sided intervals cover the circle if and only if every cyclic distance between successive marked sites is ≤R. Thus the maximal number of copies for that prime is its largest cyclic gap minus one. All p>R|U| are harmless by cardinality. In particular, if *every* multiplier gives maximal gap at most R, p must divide D. The converse in the full bank is exact by CRT; forced primes alone are generally insufficient. Reverse the shape to get the same answer, by circle reflection.

For two copies the mandatory primes are 2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,67. Their product is the large factor in D. For three copies the mandatory product rises to 354866548244654213445144243086310, with new mandatory primes 61,71,79,83,97. This last product is a lower bound on a three-copy period, not its attained value.

## Integer replay

```js
const words=["1212313212331333234231243242313321234321",
 "1212313212331333234233432423133212342121",
 "1233132123313332342312432423133212342121"];
const starts=[0,32868646230,163542359400,1019146938810];
const U=starts.flatMap((s,i)=>{
 let w=Array.from(words[[0,0,2,2][i]]); if(i===0||i===3)w.reverse();
 let x=s; return [x,...w.map(d=>x+=2*Number(d))];
});
const primes=[];
for(let p=2;p<=492;p++)if(!primes.some(a=>p%a===0))primes.push(p);
const bank=primes.map(p=>{
 const S=[...new Set(U.map(u=>u%p))];if(S.length===p)throw Error("base blocked");
 const gaps=[Infinity];
 for(let d=1;d<p;d++){
  let m=1;while(m*d%p!==1)m++;
  const T=S.map(u=>u*m%p).sort((a,b)=>a-b);
  gaps[d]=Math.max(T[0]+p-T.at(-1),...T.slice(1).map((v,i)=>v-T[i]));
 }
 return {p,s:S.length,gaps};
});
for(const R of [2,3]){
 const tests=bank.filter(({p,s})=>p<=R*s);
 const mandatory=tests.filter(({gaps})=>gaps.slice(1).every(g=>g<=R));
 const L=mandatory.reduce((a,{p})=>a*BigInt(p),1n);
 console.log(R,mandatory.map(({p})=>p),String(L));
 if(R===2)for(let k=1n;k<=18944n;k++){
  const D=k*L;
  if(tests.every(({p,gaps})=>gaps[Number(D%BigInt(p))]>2)){
   console.log(String(k),String(D));if(k!==18944n)throw Error("unexpected first period");break;
  }
 }
}
```

Lenses: [the rectangular sign fence](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rectangular-gap-fence-unique-negative-slope.md) similarly lifts a circular progression only after marking its slope; [overlap gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) says to keep the shared marked union rather than the separate counts; [convex quota parity charts](https://github.com/eliottcassidy2000/abstract-structures/blob/9b9e9fcadb567b3d0cdf963841850378d8f10966/abstract-concepts/effective-count-reflection-balancing-convex-parity-charts.md) split a global test into an exact local calculation and a remaining integer search. Here that remaining test is CRT admissibility only.
