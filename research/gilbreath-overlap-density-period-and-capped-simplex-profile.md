# Exact density clocks and the cap profile of admissible overlaps

Start from [Euler’s ordered residue-simplex formula](https://github.com/eliottcassidy2000/math/blob/1630951b1f882420a7f00ab95f660a270a702234/research/gilbreath-hard-overlap-exact-multiplicity-by-residue-simplex.md) and the [complete spacing spectrum](https://github.com/eliottcassidy2000/math/blob/7f15d7bd1dd2cb16ad986e0adbd0aaf8a65fa418/research/gilbreath-hard-overlap-complete-spacing-spectrum.md). Add two independent refinements: the **minimal period of the leading coefficient**, and the **fraction of admissible words surviving a proportional cap**. These count finite necessary wheel patterns, not consecutive-prime occurrences.

## Exact density clocks and extrema

Let k=r−1, N=d−T_6 be the free-control total, and L_p(d) Euler’s local number of allowed residue tuples at prime p. Write D(d)=∏ L_p(d)/[M^k k!] for the coefficient of N^k, with M=3·5·7·11·13·17·19·23. It is zero at core-forbidden classes. For each order and r the minimal period of D(d), over **half-spacings d**, is the product of the primes for which d↦L_p(d) is nonconstant. CRT gives one direction. For the other, sum D(d) over residues mod M having prescribed d mod p. The sum is a positive constant times L_p(d). Any period of D induces a period of this marginal, so p divides that period whenever L_p is nonconstant.

Independent maximization/minimization at each prime is exact, again by CRT. The number of distinct positive products is obtained by forming sets of integer products; factors that differ may still give the same product. The replay gives:

| Earlier window, r | Minimal density period | Distinct positive coefficients | Maximum coefficient | Least positive maximizing class representative |
|---|---:|---:|---:|---:|
| A, 2 | 255255 | 12 | 8/21 | 1648 |
| A, 3 | 4849845 | 240 | 32/441 | 23593 |
| A, 4 | 4849845 | 864 | 256/27783 | 38608 |
| A, 5 | 111546435 | 7200 | 7483904/8542188963 | 218788 |
| B, 5 | 111546435 | 6720 | 7483904/8542188963 | 36467 |

The two orders at r=5 have the **same** maximum density, but different spectra and different minima. Their maximum/minimum ratios are about 4.7978 and 4.8566, respectively. At smaller r the maximizing clock can ignore the last one or two primes, although it is still longer than the existence clock 15015. The listed d-representatives maximize the eventual coefficient, not necessarily the finite count at that small d itself.

## Exact count with a cap, and its universal shape

For a particular allowed control residue tuple, use least representatives c_i (positive, and c_1≥5) and write controls c_i+M j_i. In a fixed compatible parity class use 2M throughout instead. Set b_i=floor((H−c_i)/M) and Q=(N−Σc_i)/M. If any b_i<0 the tuple cannot contribute. Otherwise the cap-H summand is
```
sum_{S subset {1,…,r}} (−1)^|S| binom(Q−Σ_(i∈S)(b_i+1)+k,k),
```
where binom(t+k,k)=0 for t<0. Indeed subtract precisely the compositions violating each indicated upper bound. Summing these terms gives the *exact finite capped count*; the previously forced suffix is harmless once H≥5.

Suppose H/N tends to γ and d stays in an admissible full-wheel class. Dividing by the uncapped count and taking N→∞, the retained fraction is
```
V_r(γ) = Σ_(j=0)^r (−1)^j binom(r,j) (1−jγ)_+^(r−1).
```
The same formula holds for each compatible alternating phase, because the change of modulus cancels in the ratio. To see it, divide the finite formula by N^k for each of the finitely many residue tuples. Fixed offsets c_i and the floors disappear at leading order, and there are binom(r,j) terms with |S|=j. For γ in [1/r,1/(r−1)] there is an elementary alternate derivation: the deficits H−control_i sum to rH−N≤H, so their own upper bound is automatic in the limiting simplex. The retained fraction there is simply (rγ−1)^(r−1). In particular **r=5 at a cap equal to a quarter of the free total retains only 1/256** of the eventual words. At γ=1 the fraction is one. The cap profile and the arithmetic leading coefficient multiply; neither can substitute for the other.

A separate exact boundary law applies at fixed additive slack h above the average: once N is large enough that N−(r−1)(ceil(N/r)+h)≥5, the map "add M to each control" is a bijection between all words capped by ceil(N/r)+h at total N and capped by ceil(N/r)+h+M at total N+rM, with the same order and r. For the inverse, each new control is at least N−(r−1)(ceil(N/r)+h)+M using the other r−1 caps. Hence subtracting M leaves every entry at least 5. Residues and joined-wheel tests are preserved (double M for alternating parity). In this narrow cap window the exact number is eventually periodic along the spacing progression, not polynomial of positive degree.

Archive transfers: [projective-pencil budgets](https://github.com/eliottcassidy2000/math/blob/1261716ad4978d54c0da774b6e5842213e383/research/projective-plane-collinear-unequal-pareto-frontier.md) distinguish a first feasible budget from all feasible demands; [the microscopic moment frontier](https://github.com/eliottcassidy2000/math/blob/eec2a0a9e10e8a5a29eb145c6a69eb1f46d1ed9b/research/hardy-littlewood-microscopic-exact-moment-frontier.md) motivates keeping a cap profile rather than only its endpoint; [tournament observer frontiers](https://github.com/eliottcassidy2000/math/blob/fab51d961cc0f46e4601a343da31e475ad647c09/05-knowledge/results/hardy_a000568_verified_frontier_20261211.md) separate forgotten information from information recoverable at a finer readout. These are analogies for the form of the estimate, not analytic prime estimates.

## Arithmetic replay

```js
const A=[0,1,3,4,6,9,10],B=[0,3,5,6,8,11,12],P=[3,5,7,11,13,17,19,23];
const mod=(x,p)=>(x%p+p)%p;
function local(T,U,r,d,p){
 const e=d+U[6]-T[6], C=new Set(T.concat(U.map(x=>d+x),U.slice(0,7-r).map(x=>d+e+x)).map(x=>mod(x,p)));
 const missing=Array.from({length:p},(_,x)=>x).filter(x=>!C.has(x));
 let result=0;
 for(let mask=1;mask<1<<missing.length;mask++){
  const S=new Set();let k=0;
  for(let i=0;i<missing.length;i++)if(mask>>i&1){k++;const x=missing[i];S.add(x);S.add(mod(x-e,p));}
  result+=(k%2?1:-1)*(p-S.size)**(r-1);
 }
 return result;
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function CRT(a,p){let d=0,M=1;for(let i=0;i<p.length;i++){while(d%p[i]!==a[i])d+=M;M*=p[i];}return d;}
const out=[];
for(const [T,U,r] of [[A,B,2],[A,B,3],[A,B,4],[A,B,5],[B,A,5]]){
 let min=1n,max=1n,D=1n,variants=new Set([1n]),primes=[],res=[];
 for(const p of P){
  const v=Array.from({length:p},(_,d)=>local(T,U,r,d,p)),pos=v.filter(x=>x>0),lo=Math.min(...pos),hi=Math.max(...pos);
  min*=BigInt(lo);max*=BigInt(hi);D*=BigInt(p)**BigInt(r-1);
  variants=new Set([...variants].flatMap(n=>[...new Set(pos)].map(x=>n*BigInt(x))));
  if(new Set(v).size>1){primes.push(p);res.push(v.map((x,d)=>x===hi?d:-1).filter(x=>x>=0));}
 }
 for(let j=2;j<r;j++)D*=BigInt(j);
 const frac=(a)=>{const g=gcd(a,D);return (a/g)+"/"+(D/g);};
 let ds=[[]];for(const R of res)ds=ds.flatMap(x=>R.map(y=>[...x,y]));
 const period=primes.reduce((a,b)=>a*b,1);
 out.push([period,variants.size,frac(min),frac(max),Math.min(...ds.map(a=>CRT(a,primes))),ds.length]);
}
const want=[
 [255255,12,"4320/17017","8/21",1648,112],
 [4849845,240,"28729440/863948449","32/441",23593,198],
 [4849845,864,"74120705280/25394036761457","256/27783",38608,60],
 [111546435,7200,"1658346437417310720/9081533026416494647367","7483904/8542188963",218788,264],
 [111546435,6720,"2898451768822755840/16067327662121490529957","7483904/8542188963",36467,147]
];
if(JSON.stringify(out)!==JSON.stringify(want))throw Error(JSON.stringify(out));
console.log(out);

```
