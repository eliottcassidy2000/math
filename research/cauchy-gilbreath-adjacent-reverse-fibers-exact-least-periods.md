# Exact least periods of both adjacent Gilbreath reverse fibers

Freeze the consecutive-prime ancestry through 80,420,113. Fix an integer height h≥2 and count, for each final half-gap v, the positive synthetic penultimate gaps u giving that height. After finitely many v, the count is periodic. Write m=2,346,260 and L=lcm(1,2,…,m).

- **Odd row 4,692,519:** the eventual least period is exactly lcm(1,3,…,4,692,519), for every h≥2. Its mean is 2H_(2m)−H_m.
- **Even row 4,692,520:** the eventual least period is exactly 2L except for the single height class `h ≡ 924,250` modulo 2,097,152, when the period is exactly L. The mean is H_m.

These are periods of counts for one fixed earlier prime ancestry with synthetic terminal inputs. They are not preperiod bounds or assertions of prime adjacency.

## Primitive characters test exact periods

A residue indicator modulo k can contribute to a frequency of order d only if d divides k. Its contribution is then 1/k times the character at its residue. A nonzero frequency of order d forces every period to be divisible by d. More generally, for a prime power q=p^a the polynomial Φ_q=1+X^(q/p)+⋯+X^((p−1)q/p) shows that a nonzero polynomial of degree below q with nonnegative coefficients and fewer than p nonzero entries cannot vanish at a primitive q-th root: any nonzero multiple of Φ_q of degree below q has equal coefficients in p equally spaced slots.

The [positive-height odd band theorem](https://github.com/eliottcassidy2000/math/blob/1c38d1587388990f2882b3f432fb9d77e3826846/research/cauchy-gilbreath-adjacent-apex-recentered-sharp-height.md) has exactly two endpoints for each slope j=1,3,…,2m−1. Each endpoint becomes one congruence modulo j when v is large. Any coincident congruences are counted twice because they give distinct u. This gives the upper period and the mean. For each odd prime power q≤2m−1 choose the largest odd multiple j of q at most 2m−1. No other allowed modulus is a multiple of j. At a primitive j-th root its two contributions cannot cancel, since two roots of odd order are never opposite. Thus every odd prime power in the upper period is forced.

For the even row, the [harmonic slice](https://github.com/eliottcassidy2000/math/blob/73e7991dedabb8731ebecc3c27fe54c8927d9057/research/gauss-gilbreath-higher-apex-multiplicity-harmonic-law.md) only occupies one parity. On that parity write v=2x+ε. The two indicators at slope 2j then become two modulo-j indicators in x, separated by R_j=h+Σ(i≥2j, i even) E[i], where E is the old diagonal. The least period in v is twice the least period in x, since the compatible parity has positive multiplicity for all sufficiently large v.

For any maximal odd prime power q≤m with an odd multiple j satisfying m/2<j≤m, the same single-modulus argument forces q. Such an odd multiple exists unless m/3<q≤m/2: if m/q<2 use 1, if 3≤m/q<6 use 3, and if m/q≥6 the interval (m/(2q),m/q] has length at least 3 and contains an odd integer. In the exceptional interval, only j=q and j=2q contribute at a primitive q-th root. There are at most four occupied exponents, and all these q have p≥5, since neither of the neighboring powers 3^12 and 3^13 lies in the interval. The prime-power coefficient test proves noncancellation. This forces the *entire odd part* of L, regardless of h and the band offsets.

For the 2-part, put Q=2^21=2,097,152. Only j=Q contributes at a primitive Q-th root. It cancels precisely when R_Q≡Q/2 mod Q. The frozen suffix charge from index 2Q is **124,326**. When cancellation occurs, the Q pair actually merges into one indicator modulo Q/2. At a primitive Q/2-th root, only j=Q/2 and j=Q contribute. After a common positive rescaling the coefficient is a sum of three roots of 2-power order: two from j=Q/2 and one from the merged pair. Three such roots cannot sum to zero, because the cyclotomic relation requires matching opposite multiplicities. So the exceptional class loses exactly one factor of 2 and no more.

This replaces [the mandatory-large-prime lower bound](https://github.com/eliottcassidy2000/math/blob/9baf8ce7cab178a00949040b0e94017fa0973e78/research/gauss-gilbreath-harmonic-fiber-million-digit-period.md) by equality. Earlier archive tools give the exact mechanisms: [rational MRB cyclotomic packets](https://github.com/eliottcassidy2000/math/blob/ca2b6d9ca911753165c550805eaaf19066237715/05-knowledge/results/mrb_periodic_twists_cyclotomic_crossing_threshold_20261210.md) identify periods from primitive-order support; [voltage-clock periods](https://github.com/eliottcassidy2000/math/blob/ca2b6d9ca911753165c550805eaaf19066237715/05-knowledge/results/slack_seminar_voltage_clock_green_cyclotomic_periods_20261209.md) use the least common multiple over surviving orders; [Pollock's primitive-seven cancellation](https://github.com/eliottcassidy2000/math/blob/ca2b6d9ca911753165c550805eaaf19066237715/research/hardy-pollock-norm-residue-cancels-primitive-seven-mode.md) shows why one must test the occupied exponents and cannot simply assume every available modulus survives.

```js
const p0=80420113,D=174,M=p0,S=new Uint8Array((M>>1)+1);S[0]=1;
for(let p=3;p*p<=M;p+=2)if(!S[p>>1])
  for(let n=p*p;n<=M;n+=2*p)S[n>>1]=1;
let g=new Uint8Array(4800000),N=0,last=3;
for(let p=5;p<=M;p+=2)if(!S[p>>1]){
 let h=(p-last)/2;if(h>255)throw Error(h);g[N++]=h;last=p;
}
if(N!==4692519||last!==p0)throw Error("endpoint");
let L=[],q=N;
for(let d=0;d<D;d++){
 L.push(g[q-1]);for(let i=0;i<q-1;i++)g[i]=Math.abs(g[i]-g[i+1]);q--;
}
if(L.slice(16).some(x=>x>1)||g.subarray(0,q).some(x=>x>1))throw Error("binary left side");
const head=L.slice(0,16),sum=head.reduce((a,b)=>a+b,0);

let ramp=true; for(let u=0;u<=sum;u++)if(head.reduce((v,b)=>Math.abs(v-b),u)!==((u-sum)&1))ramp=false;
let a=g.subarray(0,q); a.reverse();
for(let k=1;k<q;k*=2)for(let j=k;j<q;j+=k*2)for(let i=j;i<Math.min(j+k,q);i++)a[i]^=a[i-k];
const B=new Uint8Array(N); B.set(L);B.set(a,D);

const m=2346260,q2=2097152;
let tail=0;for(let i=2*q2;i<B.length;i+=2)tail+=B[i];
const sieve=new Uint8Array(m+1);for(let p=2;p*p<=m;p++)if(!sieve[p])for(let z=p*p;z<=m;z+=p)sieve[z]=1;
let log=0,exceptional=0;for(let p=2;p<=m;p++)if(!sieve[p]){let z=p;while(z*p<=m)z*=p; log+=Math.floor(Math.log(z)/Math.log(p)+1e-7)*Math.log10(p);if(p%2&&m<3*z&&2*z<=m){if(p<5)throw Error(p);exceptional++;}}
const out={tail,hClass:(q2/2-tail+q2)%q2,exceptional,log,digits:Math.floor(log)+1};if(tail!==124326||out.hClass!==924250||exceptional!==28393)throw Error(JSON.stringify(out));
console.log(out);
```
