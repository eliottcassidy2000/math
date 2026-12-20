# Exact local density for two shifts sharing a ramp start

[Hadamard's split-prime density](https://github.com/eliottcassidy2000/math/blob/ec75f70a17663a516074bfb183218940c873a73f/research/hadamard-gilbreath-elliptic-joint-ramp-shift-density.md) counts one additional shift. Two distinct positive even shifts at the *same* start have a much smaller constant. The two smallest coordinates do not optimize separately: the smallest possible larger shift is **324**, attained by (294,324), and the smallest distinct partner for the original shift 24 is **1080**.

## Reduce the common four-test wheel to finitely many primes

Write a=2s+5 and b=2t+5. To pass the robust wheel, both a and b must have all prime divisors 1 mod 4, by the [opposite-collision criterion](https://github.com/eliottcassidy2000/math/blob/c57add6edd71af91448170b95061ca734d799a56/research/gilbreath-joint-triangular-ramp-all-prime-shift-classification.md). Subject to this, we need a common nonsquare phase for
```
X,  10−X,  X+2a−10,  X+2b−10.
```
At p≥353 all compatible coincident roots can be collapsed; the prime factor hypothesis rules out every opposite-sign collision at an inert prime. For distinct roots, expand the four factors. The total coefficient of √p in the lower bound from the [multiplicative Weil estimate](https://web.math.princeton.edu/~nalon/PDFS/aghp4.pdf#page=9) is at most 6+8+3=17, and the roots contribute at most 32. Thus p−17√p−32>0 gives a common phase. With fewer than four roots these same upper constants remain safe. The condition on positive shifts is therefore exactly the split-prime condition and the finite tests for primes below 353.

Let U_p be every residue when p is split, and the nonzero residues when p is inert. For each m∈U_p, form the subset of the original two-nonsquare set where X+2m−10 is a nonsquare. An ordered pair (a,b) passes precisely when its subsets intersect. The only nontrivial local fractions are in the following table; D=|U_p|, V is the number of passing ordered pairs:
```
 p   D    V       p   D    V       p   D    V
 3   2    1      19  18   240     43  42  1752
 5   5    7      23  22   400     47  46  2092
 7   6    9      29  29   703     53  53  2785
11  10   46      31  30   868     59  58  3352
13  13   90      37  37  1307     61  61  3693
17  17  148      41  41  1629     73  73  5319
```
In particular the largest prime still capable of rejecting a split-supported pair is 73, despite the much larger convenient Weil cutoff.

## Density and the small extremizers

Use the fixed-prime equidistribution for the split-prime semigroup proved in Hadamard's note. Sampling two shifts independently in that semigroup gives independent copies of each U_p, and the finite primes split by CRT in the limit. Thus the relative density is
```
P2 = ∏ V/D²
   = 593918885760610137187536 / 616540673380357738879907755
   ≈ 0.0009633085.
```
Equivalently, after both shifts *individually* pass, only a fraction P2/(504/5525)²≈0.11576 can share the start. The number of ordered distinct positive even shift pairs at most S with a common phase is asymptotic to
```
(P2/2) · ∏_(p≡3 mod 4)(1−p^(−2)) · S²/log S.
```
Here each shift corresponds to a≤2S+5, and the diagonal does not affect the asymptotic. Unordered pairs have half the constant.

This exact replay checks the table and the two extremal separations without using approximations:
```js
const V=n=>Array.from({length:n},(_,i)=>i);
const prime=p=>p>=2&&V(Math.floor(Math.sqrt(p))+1).slice(2).every(d=>p%d);
const P=V(353).filter(p=>p>2&&prime(p));
const maps=P.map(p=>{
  const mod=x=>(x%p+p)%p, S=new Set(V(p).map(x=>x*x%p));
  const A=V(p).filter(x=>!S.has(x)&&!S.has(mod(10-x)));
  return [p,V(p).map(m=>A.reduce((b,x,i)=>S.has(mod(x+2*m-10))?b:b|1n<<BigInt(i),0n))];
});
const tab=maps.flatMap(([p,R])=>{
  const U=p%4===1?R:R.slice(1);
  let V=0;for(const a of U)for(const b of U)if(a&b)V++;
  return V===U.length**2?[]:[[p,U.length,V]];
});
console.log(tab);
const split=m=>{
  for(let p=3;p<=m;p+=2)if(m%p===0){
    if(p%4!==1)return false;
    while(m%p===0)m/=p;
  }
  return m===1;
};
const ok=(s,t)=>split(2*s+5)&&split(2*t+5)&&
    maps.every(([p,R])=>R[(2*s+5)%p]&R[(2*t+5)%p]);
let first=null, companion=null;
for(let t=2;t<=324&&!first;t+=2)
  for(let s=2;s<t;s+=2)if(ok(s,t)){first=[s,t];break;}
for(let s=2;s<=1080;s+=2)if(s!==24&&ok(24,s)){companion=s;break;}
if(!first||first.join()!=='294,324'||companion!==1080)throw Error([first,companion]);
```

Archive transfers: the [shared Paley overlap law](https://github.com/eliottcassidy2000/math/blob/c4a75074cb7857f39d38ee44676fc87d7772d331/research/euler-gilbreath-paley-ramp-full-autocovariance.md) motivates retaining intersection rather than individual counts; the [one-shift density](https://github.com/eliottcassidy2000/math/blob/ec75f70a17663a516074bfb183218940c873a73f/research/hadamard-gilbreath-elliptic-joint-ramp-shift-density.md) supplies the nonuniform split/inert local supports before the CRT join; the [gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinguishes separate passes from a shared certificate. These are wheel phases, not paired prime-run realizations.
