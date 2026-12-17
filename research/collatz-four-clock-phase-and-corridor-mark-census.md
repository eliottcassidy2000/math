# Same four square periods, different Pell phase and address cost

The [published four-row address example](https://github.com/eliottcassidy2000/math/blob/cddf41083f7ec86b387f323bac298d2a4106308b/research/collatz-linked-prime-power-pell-fibers-quotient-and-components.md) uses the quadratic coordinate of (1+√6)² U^(2e) as the input to a square, where U=5+2√6. The [width-84 square clock](https://github.com/eliottcassidy2000/math/blob/b8301fc0b1ea37c3fb5c36b5f25172a3adc6230e/research/collatz-84-square-shadow-exact-period-and-linked-bank-compression.md) instead squares the quadratic coordinate of (1+√6) U^e. Squaring and changing the start/step in the algebra do not commute. Both have identical period vectors (28,153,69,21) at 343,289,139,41, but their optimal extra marks differ.

| Scope | Original width-84 phase | Squared-seed phase |
|---|---:|---:|
| Number of distinct four-reports on the full clock | 64,698 | 28,830 |
| Biggest fiber | 34 | 68 |
| Worst report-dependent smallest modulus | 391 | 1,564 |
| Smallest universal modulus | 24,633 | 98,532 |
| Smallest universal modulus on e=1 mod 3 | 3,519 | 14,076 |
| Smallest universal modulus on e=1 mod 9 | 391 | 1,564 |

In each of the last two corridors the maximum fiber size and the worst report-dependent mark stay unchanged; the corridor removes forcing pairs from other reports, not the worst individual fiber. In the original phase the e=1 tuple already attains the worst report-dependent modulus 391. Thus 1,564 and 98,532 remain correct for the published replay, but should not be transferred to the original phase. This is the [marked path versus return clock distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) (A07) on a concrete pair of four-row experiments.

## Exhaustive certificate

Generate each row at the indicated phase, record the full ordered value tuple for every label modulo 98,532, and group labels by identical tuples. A modulus is a valid extra mark iff reduction is injective on every retained fiber (or on the specific fiber for the report-dependent price). It suffices to test divisors of the joint clock: for a general modulus m the joint physical/common cycle reduction uses gcd(m,L). Restrict to the named corridor *before* building its fibers. This proof concerns the exact address only, not an inverse-length bound.

```js
for(const phase of [0,1]){
const get=(P,phase)=>{let x=phase?7%P:1,y=phase?2%P:1,a=[];do{a.push(y*y%P);let z=((phase?49:5)*x+(phase?120:12)*y)%P;y=((phase?20:2)*x+(phase?49:5)*y)%P;x=z;}while(phase?(x!==7%P||y!==2%P):!((x===1&&y===1)||(x===P-1&&y===P-1)));return a;};
const bank=[343,289,139,41].map(P=>get(P,phase)), L=98532,D=[...Array(L+1).keys()].filter(d=>d>0&&L%d===0);
const keys=Array.from({length:L},(_,e)=>bank.map(t=>t[e%t.length]).join(","));
const grouped=new Map();for(let e=0;e<L;e++){const k=keys[e];if(!grouped.has(k))grouped.set(k,[]);grouped.get(k).push(e);}
const minReport=new Map();const hist={};let worst=0,maxFiber=0,witness;
for(const f of grouped.values()){const d=D.find(d=>new Set(f.map(e=>e%d)).size===f.length);hist[d]=(hist[d]||0)+1;if(d>worst){worst=d;witness=[f[0],f.length];}maxFiber=Math.max(maxFiber,f.length);minReport.set(keys[f[0]],d);}
const corridor=(k,r)=>{const f=new Map();for(let e=r;e<L;e+=k){const z=keys[e];if(!f.has(z))f.set(z,[]);f.get(z).push(e);}const tests=D;let worst=0,maxSize=0;
const universal=tests.find(d=>[...f.values()].every(F=>new Set(F.map(e=>e%d)).size===F.length));for(const F of f.values()){const d=tests.find(d=>new Set(F.map(e=>e%d)).size===F.length);worst=Math.max(worst,d);maxSize=Math.max(maxSize,F.length);}return [k,r,universal,worst,maxSize];};

const got=[bank.map(t=>t.length),grouped.size,worst,maxFiber,corridor(1,0),corridor(3,1),corridor(9,1)];
const want=phase?[[28,153,69,21],28830,1564,68,[1,0,98532,1564,68],[3,1,14076,1564,68],[9,1,1564,1564,68]]:
                 [[28,153,69,21],64698,391,34,[1,0,24633,391,34],[3,1,3519,391,34],[9,1,391,391,34]];
if(JSON.stringify(got)!==JSON.stringify(want))throw Error(JSON.stringify(got));
}
```
