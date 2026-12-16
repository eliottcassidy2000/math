# Sharp six-gap seam rate: four repairs per 23 transitions

**Theorem (all-prime admissible model).** Every n-letter word over {1,2} with no constant triple, and either fixed common absolute half-gap difference residue c=1,2 modulo 3, has a positive integer half-gap tape with at most floor(4(n−2)/23) larger differences, for n≥2. The implied prime candidates are admissible at every prime. This improves the [3/17 upper bound](https://github.com/eliottcassidy2000/math/blob/47e012a482db2e4112df4d988122afb53001d501/research/gilbreath-universal-119-gap-chunk-21-blocks.md). The coefficient 4/23 is exact if the method requires all unrepaired runs to have length at most six gaps. It is not a lower bound on the unrestricted repair problem, for which the [prime-5 lower coefficient](https://github.com/eliottcassidy2000/math/blob/f6f8721035ba118fd0f347718e06be3d48ba6b31/research/gilbreath-wheel5-exact-worst-case-defect-rate-one-eighth.md) is 1/8.

## Exact observer

For consecutive letters a,b,c', the forced sign d of the half-gap difference is +1 if a+b+c'≡2 mod 3, and −1 otherwise. Scale points and gaps at 5 by the inverse of the absolute amplitude c, so all clean differences have magnitude 1. The prime-5 dynamic table retains the last two nonzero point residues x,y and the number r of gaps since the last paid cut, 1≤r≤6. Mark the last two mod-3 letters as well. On the next letter, a free continuation must have z=2y−x+2d (mod 5), z≠0, and r<6. A paid cut can choose any nonzero z and resets r to 1. A cut costs one even when the clean difference happens to have the same residue at 5: it frees the gap at every larger place, and an integer lift can use a strictly larger magnitude. For a fixed pair, a younger age at no greater cost dominates an older age because it has every future option of the older one. Initialize all nonzero pairs, age 1, with cost zero. Normalize at each step by the current minimum and give each transition that minimum increment as its weight.

The sentinel 3 is exact: at any step every terminal residue can be reached at cost at most one more than the preceding global minimum by a paid cut. Consequently for each pair the age-1 price is at most two above the current global minimum (the first step has age-1 price ≤1). Any finite price above 2 after normalization is dominated by the age-1 option for that pair. The step of the replay uses 3 as an input sentinel, which is harmless since a newly computed real price of 3 can only come from a cut, and no cut exceeds 2 even before the local normalization: the incoming cheapest terminal cost above the incoming minimum is ≤1.

The reachable observer has 4,594 states. Let A_t(v) be the largest cumulative weight of a word of t transitions reaching state v, initialized to 0 at the four initial letter pairs and −∞ elsewhere. The normalized vector A_t−max A_t repeats at t=192 and 238, with absolute increment 8. Its max through that repeat satisfies 23 max A_t≤4t, and 23·8=4·46, so the inequality holds for every t. The repeat itself proves sharp asymptotic worst-case density in the six-gap model. The replay also extracts a concrete tight 46-letter cycle, 2121122121122121212121212112212112212122121211, with eight paid cuts. A max-plus potential independently certifies no cycle above 4/23.

## Lift the very same cuts

For each prime p≥7, keeping any chosen nonzero entering point, the ith new point of a run is affine in the starting half-gap with coefficient 2i. Each i from 1 through run length ≤6 therefore forbids at most one starting gap. Some gap always works; the end is nonzero. Choose phases at 5 with the observer and freeze its cuts before lifting. Apply CRT to point and run starting-gap data at the finitely many primes p≤n, including the prescribed mod-three word and odd points mod 2. Choose each run's starting gap in its CRT class to give the required signed magnitude >c across a cut. A final common upward shift of all gaps by a wheel multiple makes them positive without changing any difference or restricted residue. Primes p>n cannot be covered by n points.

**What this does not show.** The lifted tape has unbounded gap height, need not be realized by consecutive primes, and need not constrain the prime-3 apex. Allowing longer clean runs can improve the rate; past six, the next test is whether prime 7 can pass the same chosen seam layout with its entering phase retained.

## Transfer ledger

- [Matched CRT Ferrers cuts](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3ae21655ad12a79287af77a18982f6cda1638f56/sources/project11-raw-ferrers-residue-crt-splitting.md) supplied the shared, fixed cut before splitting into places.
- [Chan–Pak fixed short-cycle ledger](https://github.com/eliottcassidy2000/math/blob/d04e2df7303383763f10870c42d265967b770203/05-knowledge/results/chanpak_vitali_short_fiber_capacity_20261209.md) distinguishes equality of aggregate score from interchangeability of marked continuation. Here the elapsed age is kept even at equal cost.
- [Forest-wire neutral charge](https://github.com/eliottcassidy2000/math/blob/34c151531c6fd698d51c0199bfd3745a600a3fd6/research/erdos600_forest_wire_neutral_charge_modular_obstruction_20261214.md) motivates eliminating dominated states without changing the future boundary equation. Its integral-neutrality conclusion does not transfer: CRT here glues free choices, not fixed-height integer outcomes.

## Replay

Run as JavaScript. The last check compares with a separate run-by-run solver on 6,000 sampled eligible words.

```javascript
function graph(R){
 const v=[],idx=new Map(),edges=[];
 function put(a,b,D){const k=''+a+b+':'+D.join('');let j=idx.get(k);if(j===undefined){j=v.length;idx.set(k,j);v.push({a,b,D})}return j}
 for(const a of [1,2])for(const b of [1,2]){
 let D=Array(16*R).fill(3);for(let j=0;j<16;j++)D[j*R]=0;put(a,b,D);
 }
 for(let h=0;h<v.length;h++){
  if(h>140000)throw Error('cap');
  const {a,b,D}=v[h], I=[3,3,3,3];edges[h]=[];
  for(let j=0;j<16;j++)for(let r=0;r<R;r++)I[j%4]=Math.min(I[j%4],D[j*R+r]);
  for(const c of [1,2])if(a!==b||b!==c){
   const d=(a+b+c)%3===2?1:-1,F=Array(16*R).fill(3);
   for(let j=0;j<16;j++){
    const x=1+(j>>2),y=1+(j%4),z=(2*y-x+2*d+10)%5;
    F[j*R]=I[j>>2]+1;
    if(z)for(let r=0;r<R-1;r++)F[((y-1)*4+z-1)*R+r+1]=D[j*R+r];
   }
   const w=Math.min(...F);
   for(let j=0;j<16;j++){
    let best=3;
    for(let r=0;r<R;r++){
     const k=j*R+r,f=F[k]-w;
     if(F[k]===3||f>=best) F[k]=3;
     else {F[k]=f;best=f;}
    }
   }
   edges[h].push([put(b,c,F),w,c]);
  }
 }
 return {v,edges};
}function certify(e,num,den){
 let P=Array(e.length).fill(0),max=0;
 for(let t=0;t<e.length;t++){
  let diff=false;
  for(let i=0;i<e.length;i++)for(const [j,w] of e[i]){
   const x=P[i]+den*w-num;
   if(P[j]<x){P[j]=x;max=Math.max(max,x);diff=true;}
  }
  if(!diff)return {max,t,P}
 }
 return null;
}function sequence(e){
 let A=Array(e.length).fill(-1e6);A.fill(0,0,4);
 const tab=[],memo=new Map();
 for(let t=0;t<241;t++){
  let max=Math.max(...A);tab.push(max);
  const sig=A.map(x=>x<0?-999:x-max).join(',');
  if(memo.has(sig)){let i=memo.get(sig);return {tab,i,t,period:t-i,inc:max-tab[i]}}
  memo.set(sig,t);
  const B=Array(e.length).fill(-1e6);
  for(let i=0;i<e.length;i++)if(A[i]>=0)for(const [j,w] of e[i]) B[j]=Math.max(B[j],A[i]+w);A=B;
 }
 return {tab};
}
function validate(){
 const {edges,v}=graph(6),z=sequence(edges);
 if(v.length!==4594||z.i!==192||z.t!==238||z.inc!==8)throw Error("orbit");
 if(z.tab.some((c,t)=>23*c>4*t))throw Error("upper");
 const C=certify(edges,4,23);if(!C)throw Error("potential");
 let E=edges.map((ar,i)=>ar.filter(([j,w])=>C.P[j]===C.P[i]+23*w-4));
 let rev=E.map(()=>[]),B=E.map(a=>a.length);
 for(let i=0;i<E.length;i++)for(const [j] of E[i])rev[j].push(i);
 const Q=[];for(let i=0;i<B.length;i++)if(!B[i])Q.push(i);
 for(let i=0;i<Q.length;i++)for(const j of rev[Q[i]])if(!--B[j])Q.push(j);
 let at=B.findIndex(x=>x>0),seen=new Map(),L=[];
 while(!seen.has(at)){
   seen.set(at,L.length);const move=E[at].find(([j])=>B[j]);L.push(move);at=move[0];
 }
 const cycle=L.slice(seen.get(at));return [cycle.map(a=>a[2]).join(''),cycle.reduce((x,a)=>x+a[1],0)];
}
function brute(w){
 const m=w.length-1,D=Array.from({length:m+1},()=>Array(5).fill(Infinity));D[0].fill(-1,1);
 for(let t=0;t<m;t++)for(let a=1;a<5;a++)if(D[t][a]<Infinity)for(let g=0;g<5;g++){
   let x=a,d=g;
   for(let l=1;l<=6&&t+l<=m;l++){
    x=(x+2*d+20)%5;if(!x)break;
    D[t+l][x]=Math.min(D[t+l][x],D[t][a]+1);
    if(t+l<m)d+=(+w[t+l-1]+ +w[t+l]+ +w[t+l+1])%3===2?1:-1;
   }
 }
 return Math.min(...D[m]);
}
function checks(){
 let {edges}=graph(6),seed=371,words=0;
 function rnd(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>19}
 for(let i=0;i<6000;i++){
  let a=1+rnd()%2,b=1+rnd()%2,w=''+a+b,at=(a-1)*2+b-1,x=0,n=rnd()%140;
  for(let j=0;j<n;j++){let es=edges[at],move=es[rnd()%es.length];at=move[0];x+=move[1];w+=move[2];}
  if(x!==brute(w))throw Error('replay '+w); words++;
 }return words;
}
console.log(validate(), checks());
```
