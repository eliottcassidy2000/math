# The actual 66-span prime cube has a three-star fault law, even with every raw anchor

This is the [66-span actual reversed-star cube](https://github.com/eliottcassidy2000/math/blob/a828b4478343d17d70489c04d995d296b00498e2/research/euclid-gilbreath-66-span-prime-reversed-star-apex-phase-obstruction.md), tested in the larger observer model of [Riemann's all-anchor transport](https://github.com/eliottcassidy2000/math/blob/248b72e418c3ff9b37f08006e3d579242c5a9423/research/riemann-gilbreath-odd-prime-phase-cube-all-anchor-transport.md). It complements [Parmenides's start-phase/negative result](https://github.com/eliottcassidy2000/abstract-structures/blob/0b71bebe4d0f048f38d653e3531792543c931cee/abstract-concepts/gilbreath-66-span-untrusted-phase-query-budgets.md) and [Riemann's 52-span nested bank](https://github.com/eliottcassidy2000/math/blob/cc129fdd697c96eb4b111257b0eddf4f0cde04ab/research/riemann-gilbreath-52-span-nested-bank-three-cut-formula.md). Here raw residue reads at every named prime are permitted, not only the starting prime.

## Exact minimal disagreement supports

Number the six sites 0,...,5, offsets 0,12+12x,30,32+6y,50,62+4z. The 18 actual (tape,phase) states have opposite-apex disagreement sets in 21 observable coordinates: P_i=p_i mod35, D_ij=p_j−p_i for i<j. A fixed panel must intersect every opposite-apex disagreement set in at least h spots to guarantee h-distance (h=2t+e+1 for t arbitrary lies and e erased reports).

There are 15 distinct disagreement sets, only three inclusion-minimal ones. They are exactly the stars
    S1={P1,D01,D12,D13,D14,D15},
    S3={P3,D03,D13,D23,D34,D35},
    S5={P5,D05,D15,D25,D35,D45}.
Witness pairs share start phases 24 (x flip), 9 (y flip) and 31 (z flip). The exact test of all opposite-apex pairs below verifies no further set is inclusion-minimal. In particular the additional raw anchors cannot evade these three single-slot constraints.

All three pairwise shared comparisons D13,D15,D35 are distinct, and there is no triple intersection. Each star has four private members: its own raw residue and the three spans to fixed sites. Therefore exact fixed cost for 1≤h≤6 is

    max(ceil(3h/2),3h−3) = 2,3,6,9,12,15.

No h>6 is feasible even with the entire inventory. Lower bound counts every read at most twice, with only three double-counted reads. For h=1 choose one internal comparison and any read involving the other site; for h=2 all three shared comparisons suffice, and for h≥3 keep them and add h−2 own private reads at each variable.

## All equality banks, including nested choices

At h=1 there are 15 optimal two-read banks: three choose two internal comparisons, twelve combine an internal comparison with a private read of the remaining site. At h=2 there is one optimum (the whole internal triangle). At each h≥2 every optimum must contain all three shared comparisons and exactly h−2 private members per star, hence binom(4,h−2)^3 choices. Thus exact counts h=1,...,6 are 15,1,64,216,64,1.

There are exactly 3·(4!)³=41,472 nested optimal chains through all six required distances: choose any two of the internal comparisons at h=1, then choose an order on the four private reads independently for each variable. Only three of the fifteen clean optima can extend through the h=2 optimum; every optimum at h≥2 is on some full nested chain.

## Adaptive comparison

With arbitrary distinct queries chosen adaptively, one silent lie costs exactly 4 and one silent lie plus one announced erasure costs exactly 6, even allowing all six raw anchors (not just one). An exact 18-state candidate minimax verifies failure at 3 and 5 respectively. Thus enlarging the observer inventory over Parmenides's start phase does not save further queries in this fixture, unlike the independent mod105 cube.

The following self-contained code verifies the minimal disagreement sets and minimax. It builds all permitted phases, already realized as actual windows in the cited original note. C,D are clean and lie-spent candidate bitsets; an erased read consumes its physical query but leaves the state unchanged. All reports outside the query alphabet form one lie branch.

```js
const states=[];
for(let b=0;b<8;b++){
 let off=[0,12+12*(b&1),30,32+6*((b>>1)&1),50,62+4*((b>>2)&1)];
 let a=off.slice(1).map((x,i)=>(x-off[i])/2);
 while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 for(let ph=0;ph<35;ph++)if(off.every(x=>(x+ph)%5&&(x+ph)%7))
  states.push({off,ph,ap:a[0]});
}
let qs=[];
for(let i=0;i<6;i++)qs.push({n:"P"+i,f:s=>(s.ph+s.off[i])%35});
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)
 qs.push({n:"D"+i+j,f:s=>s.off[j]-s.off[i]});
let dif=new Set();
for(let i=0;i<states.length;i++)for(let j=i+1;j<states.length;j++)
 if(states[i].ap!==states[j].ap){
  let m=0;for(let k=0;k<qs.length;k++)
   if(qs[k].f(states[i])!==qs[k].f(states[j]))m|=1<<k;
  dif.add(m);
 }
let mins=[...dif].filter(m=>![...dif].some(n=>m!==n&&(m&n)===n));
console.log(dif.size,mins.map(m=>qs.filter((_,i)=>m>>i&1).map(q=>q.n)));
const n=states.length,ALL=(1<<n)-1;
const labs=[...new Set(states.map(s=>s.ap))].map(x=>states.reduce((m,s,i)=>m|(s.ap===x?1<<i:0),0));
const homo=x=>labs.some(m=>(x&~m)===0);
const Q=qs.map(q=>{let m=new Map();
 states.forEach((s,i)=>m.set(q.f(s),(m.get(q.f(s))??0)|1<<i));
 return [...m.values()]});
const memo=new Map();let calls=0;
function solve(C,D,used,e,k){
 if(homo(C|D))return true;
 if(!k||k<=e||(!homo(C)&&k<3+e)||(C&&k<2+e))return false;
 let key=BigInt(C)|(BigInt(D)<<18n)|(BigInt(used)<<36n)|
  (BigInt(e)<<57n)|(BigInt(k)<<59n);
 if(memo.has(key))return memo.get(key);calls++;
 for(let i=0;i<Q.length;i++)if(!(used>>i&1)){
  let u=used|1<<i;if(e&&!solve(C,D,u,e-1,k-1))continue;
  let valid=true;
  for(let a of [...Q[i],0]){
   let c=C&a,d=(D&a)|(C&~a);
   if((c|d)&&!solve(c,d,u,e,k-1)){valid=false;break}
  }
  if(valid){memo.set(key,true);return true}
 }
 memo.set(key,false);return false;
}
for(let e=0;e<=1;e++)for(let k=3+e;k<=7;k++){
 let ok=solve(ALL,0,0,e,k);
 console.log({e,k,ok,calls});if(ok)break;
}
```

Replay: e0,k3 false; k4 true; e1,k4 false; k5 false; k6 true. 41,877 cached nonterminal calls. The pruning uses the necessary separation cost of two clean different-apex candidates (2t+e+1) and one clean/one spent opposite-apex pair (1+1+e). For the latter, a clean tape can give one answer consistent with the rival; no single remaining unerased report can separate them.

## Archive connections

- [S216 unequal-deletion paired rays and conserved defect](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S216.md): physical comparison support can survive a change of chart while raw counts conceal it.
- [S224 first-birth converse-orbit failure](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S224.md): equality of clean outcomes need not preserve extension classes; only three of fifteen clean optima extend.
- [S241 sharp private-prime bank criterion](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S241.md): separate physical private resources from shared interfaces, here four petals per star and three shared comparisons.

These are opposite-apex read costs on an actual interior prime fixture. They are not an infinite leading-wall proof.
