# Exact finite collisions and globally optimized port banks for the direct Erdős–Straus certificate

For primes p≡1 mod 840, use only rows x=(p+q)/4, where q≥11 runs over primes q≡3 mod 4. Let F=gcd((q+1)/4,210), a forced squarefree divisor of x, and let S_F be the set of rational ratios of divisors of F. [Lagrange's complementary-pair classifier](https://github.com/eliottcassidy2000/math/commit/3148ed71cc397874b94cdd6348235e63b4392a12) and [Shannon's concurrent large-port collapse](https://github.com/eliottcassidy2000/math/commit/0e7c399e3e584072d1540685964624fd09a7e5d5) motivate two sharper exact questions: Are there any small-port exceptions to the direct classifier? What are the smallest unrestricted port banks for prescribed coverage?

**Results.** For every prime q in this bank, the complementary-pair certified classes are **exactly**
```
−S_F ∪ −4F S_F  (mod q).
```
There are no small-port exceptions to this equality. The generic size is 2·3^ω(F); it drops at exactly 95 port primes, the largest **18,521,999**. In the universe of all the named port primes, the smallest bank achieving each target within this *specific residue certificate* has the following cardinality. The largest listed q is for the coverage-maximizing bank of that cardinality (ties resolved by increasing q), not a claim about minimizing the largest q independently.
```
target     minimum rows    achieved coverage       largest port
90%             10           91.06271099%               239
95%             16           95.07896378%               839
99%             54           99.02200934%              6719
99.5%           94           99.50495368%             10079
99.8%          206           99.80034071%             31079
```
These are densities of finite certified CRT unions, not counts of actual exceptions, a guarantee for every prime, or an optimum among unrelated certificate methods.

## Why the guess vanishes, even at small q

By reciprocity F is square modulo q. If p is nonsquare, x/F is nonsquare. Write the latter as R=p/(4F) modulo q, retain a nonsquare factor u, and put v=R/u (square). The complementary-pair certificate asks whether, for every possible nonsquare u, some s·u^i v^j equals −1 or −p, with s∈S_F and i,j∈{−1,0,1}. The inverted target is redundant because the quotient set is inverse-closed.

For −1 (odd parity), inversion lets us use i=1 only. The choice j=1 is independent of u and works exactly at p∈−4F S_F. The choices j=0,−1 are equations in u or u², each allowing at most one nonsquare u for each s: the two square roots, if any, have opposite quadratic characters. For −p (even parity), i=0; j=0 yields the deterministic p∈−S_F, and j=±1 each allows at most one u per s. Outside the deterministic classes, at most 4|S_F| nonsquare guesses succeed, so no further class can certify if (q−1)/2>4·81, i.e. q>649. Direct finite evaluation at every prime q≤649 gives equality as well. The two deterministic classes use only divisors of the forced block and its entire complement, so no unknown factorization is needed. On square input phases that same forced-block construction has only square quotients and cannot hit its two nonsquare targets.

## Exceptional reductions

The rational sets S_F and 4F S_F are disjoint: at the prime 2 the scaling raises the valuation by 2 if 2∤F and 3 if 2|F, while the possible valuation widths within S_F are 0 or 2, respectively. Every ratio is rationally unique within its own set by unique factorization. For each of the 16 possible F, enumerate distinct fractions a/b,c/d from the two sets, factor the positive determinant |ad−bc|, and retain primes q where q≡3 mod4 and gcd((q+1)/4,210)=F. This gives 19,744 nonzero determinants, exactly 95 distinct exceptional q, and largest exception 18,521,999. At that last prime, F=210 and 88,200≡1/210 because 88,200·210−1=18,521,999. The computation uses rational offsets, not the high-dimensional divisor automaton.

The generic count also reproves Shannon's asymptotic: conditional on q≡3 mod4, each prime ell in {2,3,5,7} belongs to F with probabilities (1/2,1/2,1/4,1/6), independent in the fixed CRT modulus. Hence the mean generic size there is 2(1+1)(1+1)(1+1/2)(1+1/3)=16. The mean overall prime-local coefficient is 8. [Williams's fixed-progression Mertens theorem](https://doi.org/10.1016/0022-314X(74)90032-8) then gives an uncovered limiting CRT fraction asymptotic to C/(log Y)^8 over all ports through Y, with C positive. This takes the input-prime density first; it is not a uniform statement when Y grows with the input cutoff.

## Global cardinality optimization is exact

For c_q certified classes at a single port, the uncovered density of a finite bank is the product of 1−c_q/(q−1), so the optimal k-row bank consists of the k largest c_q/(q−1). Compute through 200,000 with exact rational comparisons and products. Beyond there c_q≤162, so no unseen port can outrank the last selected row in any reported bank: check 162/200000 < c_q/(q−1) there. This makes the finite search a proof of the global optimum for the five cardinality targets, not merely a cutoff-limited ranking. It does not allow shared-prime probes, higher valuation observations, or free choice of x outside these rows.

## Replay

```js
const log=x=>console.log(x);

const gcd=(a,b)=>b?gcd(b,a%b):a;
const divs=Array.from({length:210},(_,i)=>i+1).filter(x=>210%x===0);
const base=[2,3,5,7],pr=[];
for(let q=2;q*q<=4*210**3;q++)if(pr.every(p=>p*p>q||q%p))pr.push(q);
function fact(x){const s=[];for(const p of pr){if(p*p>x)break;if(x%p)continue;s.push(p);while(x%p===0)x/=p;}if(x>1)s.push(x);return s;}
const bad=new Map();let checks=0,maxInteger=0;
for(const F of divs){
 let S=[[1,1]];for(const p of base)if(F%p===0)S=S.flatMap(([a,b])=>[[a,b],[a*p,b],[a,b*p]]);
 const R=S.concat(S.map(([a,b])=>{const d=gcd(4*F*a,b);return [4*F*a/d,b/d];}));
 for(let i=0;i<R.length;i++)for(let j=0;j<i;j++){
   const n=Math.abs(R[i][0]*R[j][1]-R[i][1]*R[j][0]);if(!n)throw Error("rational equality");
   maxInteger=Math.max(maxInteger,n);checks++;
   for(const q of fact(n))if(q>=11&&q%4===3&&gcd((q+1)/4,210)===F)bad.set(q,F);
 }
}
log([checks,maxInteger,bad.size,Math.max(...bad.keys()),[...bad].filter(x=>x[0]>5000).sort((a,b)=>a[0]-b[0])]);

```
It returns [19744,37043999,95,18521999,...]. For the rank table:
```js
const U=200000,z=new Uint8Array(U+1);
for(let p=2;p*p<=U;p++)if(!z[p])for(let x=p*p;x<=U;x+=p)z[x]=1;
const g=(a,b)=>b?g(b,a%b):a,Q=[];
function pow(x,n,q){let y=1;while(n){if(n&1)y=y*x%q;x=x*x%q;n>>=1;}return y;}
for(let q=11;q<=U;q+=4)if(!z[q]){
 const F=g((q+1)/4,210);let S=[1];
 for(const d of [2,3,5,7])if(F%d===0){const inv=pow(d,q-2,q);S=S.flatMap(x=>[x,x*d%q,x*inv%q]);}
 const c=new Set(S.flatMap(x=>[q-x,q-4*F*x%q])).size;
 if(q<=649){
  const R=new Set(S.flatMap(x=>[q-x,q-4*F*x%q])),Sq=new Set();
  for(let x=1;x<q;x++)Sq.add(x*x%q);
  const Sm=new Set(S);
  for(let p=1;p<q;p++)if(!Sq.has(p)){
   let ok=true, v0=p*pow(4*F%q,q-2,q)%q;
   for(let u=1;u<q&&ok;u++)if(!Sq.has(u)){
    const v=v0*pow(u,q-2,q)%q;
    const factors=[1,u,pow(u,q-2,q)],other=[1,v,pow(v,q-2,q)];
    ok=factors.some(a=>other.some(b=>{
     const x=a*b%q,inv=pow(x,q-2,q);
     return Sm.has((q-1)*inv%q)||Sm.has((q-p)*inv%q);
    }));
   }
   if(ok!==R.has(p))throw Error("small-port exception "+q);
  }
 }
 Q.push([q,c]);
}
Q.sort(([a,c],[b,d])=>d*(a-1)-c*(b-1)||a-b);
const goals=[[9,10],[19,20],[99,100],[199,200],[499,500]],res=[];
let num=1n,den=1n,m=0;
for(let i=0;i<Q.length&&goals.length;i++){
 const [q,c]=Q[i];num*=BigInt(q-1-c);den*=BigInt(q-1);m=Math.max(m,q);
 while(goals.length&&(den-num)*BigInt(goals[0][1])>=den*BigInt(goals[0][0])){
  goals.shift();if(c*U<=162*(q-1))throw Error("tail bound");
  res.push([i+1,m]);
 }
}
if(JSON.stringify(res)!=="[[10,239],[16,839],[54,6719],[94,10079],[206,31079]]")throw Error("rank table");
```
