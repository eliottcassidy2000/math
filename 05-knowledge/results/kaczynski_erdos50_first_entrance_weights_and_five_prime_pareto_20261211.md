# Erdős #50: first-entrance weights and the exact five-prime Pareto bank

**Proved.** For a fixed small real interval [a,b] away from zero, one can replace the infinite prime tail after *every* first entrance by an explicit finite Mertens product, with uniform relative error O(1/log(a/(b−a))). The first-entrance sum still must be controlled; this does not settle the local law. At the 3/4 band whose radius is the five-prime unit-detour gap, an exact replay finds 285 first entrances through depth five and a six-point distance/weight frontier.

## Mark the lower endpoint, not the distance to the midpoint

Write X=∏_p(1−1/p)^{I_p}, with independent P(I_p=1)=1/p. The product exists and is positive a.s. since the sum of expected logarithmic decrements converges. Its law has no atoms: after conditioning on all I_p for p>Y, the finite products from p≤Y are distinct (cancel common factors and read the largest remaining prime in the denominator); the largest finite atom is at most ∏_(p≤Y)(1−1/p)→0. The latter follows from harmonic divergence and the Euler product, or from ∑_p 1/p=∞.

For 0<a<b<1, list the finite selected prefixes S that first enter [a,b] after their largest prime p. A prefix specifies exactly the selected primes through p, excluding every omitted one there. Denote x=∏_(q∈S)(1−1/q), A=∏_(q∈S)(q−1). First-entrance cylinders are disjoint. Almost every realization ending in [a,b] has entered it, since it eventually enters whenever its limit lies in the interior. An entrance at x=a has zero surviving mass. For x>a mark the exact **exit threshold**

    R_S = x/(x−a),       T_S=max(p,R_S).

Any future selected prime ≤R_S would send the product below a or precisely to a and then below it almost surely. Thus all vacant positions up to T_S are necessary. Their product, including the initial cylinder weight, is exactly

    W(S)=(1/A)∏_(q≤T_S)(1−1/q).

Given this vacancy condition, the expected remaining log decrement is
Σ_(q>T_S) (−log(1−1/q))/q ≪ 1/(T_S log T_S), by the elementary Chebyshev prime count and dyadic grouping. To fail the lower endpoint it must exceed log(x/a)≥(x−a)/x=1/R_S. Markov shows loss at most O(1/log R_S), since T_S≥R_S. Hence, putting H=b−a,

    (1−O(1/log(a/H))) Σ_S W(S) ≤ P(a≤X≤b) ≤ Σ_S W(S).

The bound is *relative*, uniformly over all first-entrance depths and including arbitrarily small endpoint slack. A coarser clock based only on H can overestimate a prefix that lands almost exactly at a. The quantity to sum is the marked stopping-prefix bank, not a list of best Diophantine approximations. Early entrants can have arbitrarily many later extensions; the formula already sums those without double counting or allowing any exit.

## Exact finite bank in the unit-detour radius

Set B0=2330987557377365 and h=1/(4B0), a=3/4−h, b=3/4+h. This is the band marked by [Euler's actual distance optimum](https://app.slack.com/archives/C0CR5PHT4LR/p1796963959815239) and [the unit grammar](kaczynski_erdos50_two_prime_unit_return_grammar_20261211.md). There is no entrance with fewer than five primes. At depth five the branches are:

| first four primes | below | above | range of last prime |
|---|---:|---:|---|
| 5,17,257,65537 | 122 | 133 | 4294964683–4294969907 |
| 5,17,257,65539 | 12 | 10 | 1431699169–1431699743 |
| 5,17,257,65543 | 3 | 2 | 613622881–613622983 |
| 5,17,257,65551 | 1 | 1 | 286392317–286392329 |
| 5,17,353,929 | 0 | 1 | 83623937 |

In each row the reciprocal selected weight is A=M/4, where M=4A. For each admissible radius 0≤r≤h, the maximum single raw atom weight 4/M among depths ≤5 is read from the following six records (in increasing |D|/B; the gap is |D|/(4B)):

| fourth prime (prefix 5,17,257 unless noted) | fifth prime | signed D | B |
|---:|---:|---:|---:|
| 65537 | 4294967291 | −5 | 6148914682646582615 |
| 65537 | 4294967279 | −17 | 6148914665466713435 |
| 65539 | 1431699449 | −21 | 2049763320857100295 |
| 65543 | 613622927 | −23 | 878577228532766045 |
| 65551 | 286392317 | −45 | 410102799047065615 |
| 929 (prefix 5,17,353) | 83623937 | +1 | 2330987557377365 |

The raw sum Σ 4/M over all 285 is about 6.55699219164154e−16; the single unit-detour entrance carries about 87.2% of it. Raw means before any vacancy factors; the local-law formula uses the distinct exit thresholds, which can change weight order. The detour lands on the upper boundary and has positive slack, not on the zero-slack lower boundary.

For the finite search, p=2 or 3 would already land below the band. At a prefix with D=M−3B, D> B/B0, and r slots remaining, union-bounding the remaining multiplicative loss by r/p gives p≤r M B0/(D B0−B). A below-band prefix can never return. For the last prime the exact interval is M B0/(D B0+B) ≤ p ≤ M B0/(D B0−B), since its signed gap is (Dp−M)/(4Bp). Search successively at depths 1 through 5, so the condition "no shorter prefix inside" is checked, not assumed. All candidate primes are below 4294969934 and exactly certified by trial division. All comparisons and moment coordinates use BigInt.

~~~js
const A0=6992962672132096n, B0=(A0-1n)/3n; // 4 eps = 1/B0
const smPrimes=[2,3];
function isPrime(n){if(n<2n)return false;if(n%2n===0n)return n===2n;const v=Number(n);if(!Number.isSafeInteger(v))throw Error("bound not safe "+n);
for(let p=3;p*p<=v;p+=2)if(v%p===0)return v===p;return true;}
const stats=[]; const landing=[];let depth=0, maxPrime=0n;
function walk(M,B,ps,r){
  stats[ps.length]=(stats[ps.length]??0)+1;
  const D=M-3n*B;
  if((D<0n?-D:D)*B0<=B){if(ps.length<depth)throw Error("prefix already in band");landing.push([ps,B,D,M]);return;}
  if(D<0n||r===0)return;
  const lo0=ps.at(-1)??3n; let lo=lo0+1n,hi;
  if(r===1){
    const num=M*B0, den=D*B0+B; const inc=(num+den-1n)/den;
    if(inc>lo)lo=inc;
    hi=num/(D*B0-B);
  } else hi=BigInt(r)*M*B0/(D*B0-B);
  if(hi>maxPrime)maxPrime=hi;
  if(lo%2n===0n)lo++;
  for(let p=lo;p<=hi;p+=2n) if(isPrime(p))walk(M*(p-1n),B*p,[...ps,p],r-1);
}
for(depth=1;depth<=5;depth++)walk(4n,1n,[],depth);
function ab(a){return a<0n?-a:a;}
function cmp(x,y){return x===y?0:x<y?-1:1;}
function pareto(xs){xs=xs.slice().sort((a,b)=>cmp(ab(a[2])*b[1],ab(b[2])*a[1])||cmp(a[3],b[3]));const ys=[];let best=null;for(const a of xs)if(best===null||a[3]<best){best=a[3];ys.push(a);}return ys;}
const uniq=[...new Map(landing.map(x=>[String(x[0]),x])).values()];
const bucket=new Map();for(const [ps,,D] of uniq){const key=String(ps.slice(0,-1));if(!bucket.has(key))bucket.set(key,[0,0,ps.at(-1),ps.at(-1)]);const b=bucket.get(key);b[D<0n?0:1]++;if(ps.at(-1)<b[2])b[2]=ps.at(-1);if(ps.at(-1)>b[3])b[3]=ps.at(-1);}
const result={stats,maxPrime,buckets:[...bucket],count:uniq.length,pareto:pareto(uniq),plus:pareto(uniq.filter(a=>a[2]>0n)),minus:pareto(uniq.filter(a=>a[2]<0n))};
if(uniq.length!==285||result.pareto.length!==6||maxPrime!==4294969933n||
   String(stats)!=="5,15,57,503,33146,285")throw Error("census");
const mass=uniq.reduce((v,[,,,M])=>v+4/Number(M),0);
console.log(JSON.stringify(result,(_,v)=>typeof v==="bigint"?String(v):v),mass);
~~~

## Three archive lenses

* [Biprime Pareto collision frontier](../../01-canon/theorems/THM-2313-biprime-pareto-collision-frontier-and-91-unit-current-shell.md): do not project two costs to one. The actual closest atom and the dominant raw atom are different vertices.
* [Eleven-wedge inverse gap geometry](eleven_wedge_honeycomb_20261102/GEOMETRY.md): a generic scale misses the slack at the actual boundary. The exit clock marks the lower endpoint at each arrival.
* [Zeckendorf shared-owner target selection](zeckendorf_target_selection_20261113/README.md): keep the same literal prefix across a change of frame. Vacancy through R_S continues the very entrance that triggered it, rather than selecting an independent approximation.
