# Every later Fermat rung has an empty 2^24 offset collar

**Finite exact uniform certificate.** For every Fermat number F_n with n≥6, the equation

    F_n = (M−h)² + b²,    M=2^(2^(n−1)),

has no solution with integer b and 1≤h≤2^24. Thus any nontrivial positive orientation whose larger coordinate is written M−h must have h>16,777,216. This does not establish that such an orientation exists. The known F_5 orientation has h=3272, so one cannot include n=5 in this same cutoff.

Start with the [dyadic and signed neighbor gates](https://github.com/eliottcassidy2000/abstract-structures/blob/3f987003d8ace51e079058774aa2f272759e432a/abstract-concepts/fermat-offset-stable-dyadic-gate-and-collatz-no-return.md) and the [full odd square-table test](https://github.com/eliottcassidy2000/math/blob/8e70cae8fa053c14d856798796e762d358955f13/research/fermat-offset-conic-square-root-sieve-and-bott-rows.md). The difference here is to keep an entire **rung phase**, not to count survivors at any one fixed rung.

## Why infinitely many rungs reduce to one finite bank

For any odd test prime p, M mod p is obtained from x_0=2 by repeated squaring x_(j+1)=x_j² mod p, with j=n−1. The preperiod and period are computed by looking for the first repeated state of this finite deterministic map. Keep all 89 odd primes through 641 whose preperiod is at most 6 and whose eventual period divides Q=2520. Thus for n≥7 all the reads simultaneously depend only on n−7 mod 2520. For n=6 use the separate exact value M=2³². (At these rungs L≥32, much larger than the precision needed for the stable dyadic gate on h≤2²⁴.)

The test for a proposed h and a marked rung phase is whether

    2Mh−h²+1 mod p

is a square, including zero. This is a necessary condition regardless of whether p divides F_n; no character convention for zero is invoked. Start each allowed h with all 2520 phases and intersect the phase masks across the bank. Exactly 242,237 offsets survive the cheap dyadic and odd neighbor screens; **none** retains a phase after the full bank. None survives the separate check at n=6 either. Offset h=1 is rejected without a sieve, since then b²=2M has odd valuation at 2. Offset 3272 was the last rejection when scanning this bank in increasing prime order; it requires the p=641 test in that scan. This is a residual alias at the old F_5 address, not a new Fermat factor.

This gives a literal finite height fence, stronger than an asymptotic bound on the count in the same initial interval. It cannot be iterated to prove the primality or compositeness of all remaining rungs: it says nothing about the region above 2^24.

## Standalone replay

The byte sieve marks h−1 and h+1 separately at every forbidden prime. In the full square test the bitset contains actual phases on a common absolute clock, not independently sampled residues at successive primes. All ordinary arithmetic below is on small exact integers, including the prefactor 2^32 for the separate rung.

```js
const H=16777216,Q=2520,j0=6,W=Math.ceil(Q/32);
const F=new Uint8Array(H+2),P=[];for(let p=2;p<=H+1;p++)if(!F[p]){P.push(p);for(let j=p*p;j<=H+1;j+=p)F[j]=1;}
const guard=new Uint8Array(H+1);for(let p of P)if(p!==2){let a=p%8;if(a===3||a===5)for(let h=p+1;h<=H;h+=p)guard[h]=1;if(a===5||a===7)for(let h=p-1;h<=H;h+=p)guard[h]=1;}
function dy(h){if(!(h&1))return h%4===0;let s=h%4===1?1:-1,k=0,x=h-s;while(!(x&1)){x/=2;k++;}return (k&1)&&k>=3&&(x+s*(k===3?5:1))%8===0;}
const bank=[];
for(let p of P){if(p===2)continue;if(p>641)break;let x=2%p,seq=[],seen=new Map();while(!seen.has(x)&&seq.length<=Q+j0){seen.set(x,seq.length);seq.push(x);x=x*x%p;}if(!seen.has(x))continue;const pre=seen.get(x),per=seq.length-pre;if(pre>j0||Q%per)continue;
const sq=new Uint8Array(p);for(let b=0;b<p;b++)sq[b*b%p]=1;
bank.push({p,a:Array.from({length:per},(_,j)=>seq[pre+(j0+j-pre)%per]),pre,per,sq,masks:new Map(),kills:0});}
function mask(entry,u){const {a,p,sq,masks}=entry;if(masks.has(u))return masks.get(u);const v=new Uint32Array(W),m=a.map(x=>sq[((2*x*u-u*u+1)%p+p)%p]);for(let j=0;j<Q;j++)if(m[j%m.length])v[j>>5]|=1<<(j&31);masks.set(u,v);return v;}
let count=0,maxLast=0,example=null,res=[],six=[];
for(let h=2;h<=H;h++)if(!guard[h]&&dy(h)){
 count++;if(!bank.some(({p,sq})=>{const M=4294967296%p,u=h%p;return !sq[((2*M*u-u*u+1)%p+p)%p]}))six.push(h);
 const bits=new Uint32Array(W);bits.fill(4294967295);bits[W-1]=(1<<(Q%32))-1;
 let i=0;
 for(;i<bank.length;i++){let any=0,m=mask(bank[i],h%bank[i].p);for(let k=0;k<W;k++){bits[k]&=m[k];any|=bits[k];}if(!any){bank[i].kills++;if(i>=maxLast){maxLast=i;example=h;}break;}}
 if(i===bank.length)res.push(h);}
if(count!==242237||res.length||six.length||bank.length!==89||bank[maxLast].p!==641||example!==3272)throw Error(JSON.stringify({count,res,six,maxLast,example}));
console.log({count, bank:bank.length, maxPrime:bank[maxLast].p, lastOffset:example});
```
