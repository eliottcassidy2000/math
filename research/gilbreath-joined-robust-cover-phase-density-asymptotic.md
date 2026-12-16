# Joined collar phase counts and conditioned densities separate by three prime factors

Use the [sharp robust primorial laws for the two joined trace aliases](https://github.com/eliottcassidy2000/math/blob/0e6c5c964e3d05997637737b639f296aada2558e/research/gilbreath-robust-composite-cover-exact-capacity-onsets.md). Let A mean spacing 228 in order A→B, and B mean spacing 192 in order B→A. Both have 30 holes after fixing phases 2 and 3. At redundancy R>=4 the optimal banks are the primorials of indices K_A=30R−45 and K_B=30R−42. They impose different residue spaces, so a comparison of phase counts by itself is not a comparison of density.

The B/A **number of optimal phases** tends to the exact factor **922640625 / 1624**, about 568,128.46. Nevertheless its **density after conditioning on endpoint survival** tends to zero relative to A. More exactly, multiply that density ratio by the product of (p−18) for the three primes beyond A's bank that B uses: the result tends to **1022314593664944000 / 582574632731**, about 1,754,821.68. The raw phase count is larger for B for every R>=48, but its endpoint-conditioned density is smaller for every R>=59. These are proved ranges, not claimed first crossover indices.

## Polynomial description

Use the common cutoff 149, the 35th prime. Beyond it each prime can strike exactly one hole of choice and avoids every other marked offset; each of the 18 prime endpoints has a distinct residue modulo these primes. For X=A,B let C_X be the product over free primes 5 through 149 of the number of endpoint-legal phases attaining that prime's maximum hole coverage. Let E_X be the product of the number of all endpoint-legal phases at these same primes. The exact finite counts are:
```
A: C = 291606018549350400
   E = 2259494360058976734267137005574748937755033600000
B: C = 6135914048716800000
   E = 731517667396131490210546442163833879577600000000
```
For a small-prime choice α let l_h(α) be the coverage load of each hole. Since a primorial optimum attains the total coverage capacity, every small-prime choice must attain its local maximum, and every larger prime fills one remaining demand. For m_X=K_X−35 larger primes the exact phase count is
```
N_X(R) = m_X!/(R!)^30 · Σ_α ∏_h (R)_(l_h(α)).
```
Here the falling factorial is zero if the nonnegative integer R is too small. This counts assignments of distinct named large primes to hole tokens, with identical hole tokens unlabelled. The polynomials have respective degrees 80 and 77, and leading coefficients C_A and C_B. The factorial ratio m_B!/m_A! supplies the matching three powers of R with leading constant 30^3. Dividing by the endpoint-conditioned residue-space ratio E_B/E_A times the three extra p−18 factors gives the density statement. The asymptotic also means that the distribution on the finitely many small-prime maximizing phase choices tends to uniform as R grows.

## Explicit sufficient crossover bounds

For normalized falling factorials write f_R(h)=(R)_h/R^h. The replay below gives largest possible one-hole loads 15 for A and 16 for B. When moving a unit of load from a smaller positive load to a larger one, keeping the latter below its cap, the product of normalized falling factorials can only decrease. Thus the minimum over load profiles of total 80 and cap 15 is at least f_R(15)^5 f_R(5), and the analogous B bound is f_R(16)^4 f_R(13). Both increase with R. Every normalized product is at most one.

For phase-count comparison, substitute the B lower bound, A upper bound 1, and the increasing factorial prefactor (30−79/R)(30−78/R)(30−77/R). The resulting lower ratio exceeds 1 at R=48. For conditional density, use 30^3 for that prefactor, the A lower bound and B upper bound. Each extra prime has p−18>=60R−107 by p_j>=2j−1. This upper ratio is below 1 at R=59 and decreasing thereafter. These facts compare finite CRT densities, not observed prime occurrences.

## Replay of the small-prime constants and rational inequalities

```js
const A=[0,4,10,22,28,40,52,64,70], B=[0,4,10,22,34,46,52,64,70];
const P=[];for(let p=2;p<=149;p++)if(!P.some(q=>p%q===0))P.push(p);
function read(a,b,d){
 const E=[...a,...b.map(x=>x+d)];
 const H=[...Array.from({length:35},(_,i)=>2*i),...Array.from({length:35},(_,i)=>d+2*i)]
   .filter(x=>!E.includes(x)&&x%3!==2);
 if(H.length!==30)throw Error(H);
 let c=1n,e=1n,L=0,max=Array(30).fill(0);
 for(const p of P.slice(2)){
  const Y=Array.from({length:p},(_,r)=>H.flatMap((x,i)=>x%p===r?[i]:[]))
     .filter((_,r)=>!E.some(x=>x%p===r));
  const s=Math.max(...Y.map(y=>y.length)), W=Y.filter(y=>y.length===s);
  L+=s; c*=BigInt(W.length); e*=BigInt(Y.length);
  max=max.map((v,i)=>v+Number(W.some(w=>w.includes(i))));
 }
 return [c,e,L,Math.max(...max)];
}
const [ca,ea,la,ma]=read(A,B,228),[cb,eb,lb,mb]=read(B,A,192);
if(la!==80||lb!==77||ma!==15||mb!==16)throw Error("loads");
if(27000n*cb*1624n!==ca*922640625n)throw Error("phase");
if(27000n*cb*ea*582574632731n!==ca*eb*1022314593664944000n)throw Error("density");
const fall=(r,h)=>{let x=1n;for(let i=0n;i<h;i++)x*=r-i;return x;};
let r=48n;
if(cb*(30n*r-79n)*(30n*r-78n)*(30n*r-77n)*fall(r,16n)**4n*fall(r,13n)
   <=ca*r**80n)throw Error("count threshold");
r=59n;
if(27000n*cb*ea*r**80n
   >=ca*eb*fall(r,15n)**5n*fall(r,5n)*(60n*r-107n)**3n)throw Error("density threshold");
```
