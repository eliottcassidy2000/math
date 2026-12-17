# Nine actual consecutive primes attain the two-defect residue-zero ceiling

The [complete residue-zero wheel frontier](https://github.com/eliottcassidy2000/math/blob/cb19473b24f5df56a16f32e79fe8642762ecf268/research/fermat-gilbreath-zero-residue-all-twelve-gap-budgets.md) proves that when gaps are at most 10 except for at most two gaps of 12, a residue-zero run can have at most nine prime vertices. It identifies two reflected templates, and found no consecutive placement through two billion. The ceiling **is attained**, first at 2,578,121,279:
```
2578121279, 2578121291, 2578121297,
2578121303, 2578121309, 2578121321,
2578121327, 2578121333, 2578121339.
```
Its gaps are (12,6,6,6,12,6,6,6), so the half-gaps are all 0 mod 3 and their successive differences are 0 mod 3. By the inherited global upper bound, nine is the unrestricted actual-prime maximum in this specified gap-budget class. This is not a bound on unrestricted residue-zero runs.

## Consecutivity certificate

All nine displayed endpoints pass trial division by every prime through sqrt(2,578,121,339). The 22 other odd values in the interval have these divisor witnesses, recorded as (offset, divisor) relative to the first prime:
```
(2,17),(4,3),(6,5),(8,7),(10,3),(14,11),(16,3),(20,13),
(22,3),(26,5),(28,3),(32,2333),(34,3),(36,5),(38,2671),
(40,3),(44,947),(46,3),(50,7),(52,3),(56,5),(58,3).
```
Other integers in the span are even. This checks the intermediate sites as well as the endpoints. In particular several off-lattice guards require divisors beyond the endpoint-screening wheel. A phase test for the endpoints alone would not certify the run.

## Minimality replay

The two normalized offset sets come from the inherited wheel proof. There are 1,280 allowed residues of the start modulo 9,699,690 for each. The sieve below enumerates exactly those phases and validates all primes by trial division. It also tests the small starts below 20 directly. Eight earlier starts make all nine marked endpoints prime but have at least one intervening prime. Of these, six start below two billion, in agreement with the prior scan.
```js
const T=2578121279, O=[0,12,18,24,30,42,48,54,60];
const O2=[...O].reverse().map(x=>60-x), mmax=Math.floor(Math.sqrt(T+60));
const A=new Uint8Array(mmax+1),ps=[];
for(let p=2;p<=mmax;p++)if(!A[p]){ps.push(p);for(let j=p*p;j<=mmax;j+=p)A[j]=1;}
const prime=x=>x>1&&ps.every(p=>p*p>x||x%p!==0);
let ans=[],spoiled=[];
for(const S of [O,O2]){
 let m=1,R=[0];
 for(const p of [2,3,5,7,11,13,17,19]){
  const Q=[];
  for(const r of R)for(let j=0;j<p;j++){const x=r+j*m;if(S.every(o=>(x+o)%p))Q.push(x);}
  R=Q;m*=p;
 }
 if(R.length!==1280||m!==9699690)throw Error("CRT");
 const filters=ps.filter(p=>p>=23&&p<=157).map(p=>[p,Uint8Array.from({length:p},(_,r)=>+S.every(o=>(r+o)%p))]);
 const I=Array.from({length:29},(_,j)=>2*j+2).filter(o=>!S.includes(o));
 for(let b=0;b<=T;b+=m) for(const r of R){
  const x=b+r;if(x<=19||x>T||!filters.every(([p,w])=>w[x%p])||!S.every(o=>prime(x+o)))continue;
  if(I.some(o=>prime(x+o)))spoiled.push(x);else ans.push(x);
 }
}
if(ans.join()!==String(T)||spoiled.length!==8)throw Error([ans,spoiled]);
const tiny=Array.from({length:160},(_,i)=>i).filter(i=>i>=3&&prime(i));
for(let i=0;tiny[i]<=19;i++){
 const g=tiny.slice(i+1,i+9).map((p,j)=>p-tiny[i+j]);
 if(g.length===8&&g.every(x=>x<=12&&(x-g[0])%6===0)&&g.filter(x=>x===12).length<=2)
  throw Error("small counterexample");
}
```

The guard-and-template split is also the distinction highlighted by the [quartic fixed-intercept observers](https://github.com/eliottcassidy2000/math/blob/0b669c2da7b787bef2a2785906168b4a5b73b949/research/gilbreath-quartic-joint-three-observers-all-exception-horizons.md): seeing every marked site pass is not enough when the missing information is on the unmarked sites. Here the missing information is checked directly on actual primes.
