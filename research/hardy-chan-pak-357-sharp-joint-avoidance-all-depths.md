# The 3–5–7 wheel: a 67-slot cover falls to three past the fifth digit

The [primitive ternary and five-adic screens](https://github.com/eliottcassidy2000/math/blob/f0def0dad4f8d9f7c5fa856759c3a8b14d28f55d/research/chan-pak-actual-skew-avoidance-all-primes-units.md), [short seven-adic clock](https://github.com/eliottcassidy2000/math/blob/973c2e5dd249eabf443e0e1a827ecff9ae996473/research/chan-pak-tribonacci-split-scalar-shortest-seven-periods.md) and [joint-window approach](https://github.com/eliottcassidy2000/math/blob/6e7dbf83352933e16d7dd2b66f6928078b22b29d/research/erdos-chan-pak-sharp-31-37-67-joint-avoidance-windows.md) give this exact table for the three actual normalized skew reads. Call a time bad if any read vanishes modulo any of 3^k, 5^k or 7^k.

| common precision k | longest contiguous bad interval | sharp avoidance window |
|---|---:|---:|
| 1 | 67 | 68 |
| 2 | 9 | 10 |
| 3 | 7 | 8 |
| 4 or 5 | 4 | 5 |
| 6 or higher | 3 | 4 |

At first precision the periods 13,31,16 give a 6,448-phase joint wheel; a maximal bad interval starts at s=806 (the supplied initial vector has s=2). At k=4 and 5, the length-four cover uses 5 at offsets 0 and 3, 3 at offset 1, 7 at offset 2. The only pair of five-adic occupied positions at distance at most three is the mixed/Paley pair at index t=2478 and 2481, with t=s−2 on the canonical zero-based clock. Its lift dies at precision six. The ternary and seven-adic supports already have no pair of occupied positions at distance 1, 2, or 3 at precision four.

Thus for every k≥6, each prime can cover at most one of four consecutive positions: project to a precision where all its near pairs are excluded. Each prime has at least one zero at every precision by the cited simple-root lifts. The periods 13·3^(max(0,k−2)), 31·5^(k−1), 16·7^(k−1) are pairwise coprime, so CRT puts three such zeros at consecutive offsets. This proves the stable row, not just a finite screen. It also proves the mixed-depth statement: at ternary/seven-adic depths ≥4 the sharp window is five for five-adic depth 4 or 5, and four for five-adic depth ≥6.

Numerical echo: 67 is also the irreducible prime in the [outer-only overlap](https://github.com/eliottcassidy2000/math/blob/381446ae5e2496fbeba0115111085efdd1041d7f/research/hardy-chan-pak-three-skew-clocks-pairwise-incidence.md). That example is about pairwise intersection inside one field; here 67 is a run length built by three independent phase moduli. The calculation is local avoidance, not a simultaneous primality theorem.

```js
function supports(p,K){
const mul=(A,B,q)=>A.map(r=>r.map((_,j)=>r.reduce((s,x,i)=>s+x*B[i][j],0n)%q));
const C=[[0n,1n,0n],[0n,0n,1n],[1n,1n,1n]], unit=[[1n,0n,0n],[0n,1n,0n],[0n,0n,1n]];
const pw=(n,q)=>{let a=unit,b=C;while(n){if(n%2)a=mul(a,b,q);b=mul(b,b,q);n=Math.floor(n/2)}return a};
const V=[[81281n,9163n,1033n],[95481n,10815n,1225n],[190337n,21555n,2441n]];
let L=p===3?13:p===5?31:16, Q=BigInt(p),prev=Array.from({length:L},(_,i)=>({i,h:0}));const out=[];
for(let k=1;k<=K;k++){
const next=[];
for(const {i} of prev){const r=pw(i,Q)[0];let mask=0;for(let j=0;j<3;j++){const z=r.reduce((s,c,k)=>s+c*V[k][j],0n);if(z%Q===0n)mask|=1<<j}if(mask)next.push({i,mask});}
out.push({k,L,roots:next});
const grow=!(p===3&&k===1);
prev=next.flatMap(({i})=>Array.from({length:grow?p:1},(_,j)=>({i:i+j*L})));if(grow)L*=p;Q*=BigInt(p);
}
return out;
}
function exactWindow(regs){
const ans=[];
for(let w=1;w<=31;w++){
 const banks=regs.map(({L,roots})=>{const T=new Map();for(const {i} of roots)for(let d=0;d<w;d++){let s=(i-d%L+L)%L;T.set(s, (T.get(s)??0)|(1<<d));}if(T.size<L)T.set(-1,0);
 const U=new Map();for(const [a,b] of T)U.set(b,a);return U});
 let witness=null;
 outer:for(const [a,x] of banks[0])for(const [b,y] of banks[1])for(const [c,z] of banks[2])if((a|b|c)===2**w-1){witness=[x,y,z,a,b,c];break outer;}
 if(witness===null)return [w,ans.at(-1)];
 ans.push(witness);
}
throw Error("width");
}
const first=[3,5,7].map(p=>supports(p,1)[0]), sets=first.map(a=>new Set(a.roots.map(r=>r.i)));
const N=6448;
let start=0,best=0,bestStart=0;
for(let i=0;i<2*N;i++){
 if(first.some(({L},j)=>sets[j].has(i%L))){
  if(i-start+1>best){best=i-start+1;bestStart=start}
 } else start=i+1;
}
if(best!==67 || bestStart!==804) throw Error("first wheel");
for(const [k,w] of [[2,10],[3,8],[4,5],[5,5],[6,4]]){
 const a=exactWindow([3,5,7].map(p=>supports(p,k).at(-1)));
 if(a[0]!==w) throw Error([k,a]);
}
for(const [p,k] of [[3,4],[5,6],[7,4]]){
 const {L,roots}=supports(p,k).at(-1),indices=new Set(roots.map(r=>r.i));
 if(roots.some(({i})=>[1,2,3].some(d=>indices.has((i+d)%L))))throw Error("near pair");
}
```
