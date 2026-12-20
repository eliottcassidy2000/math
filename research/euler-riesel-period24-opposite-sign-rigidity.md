# Period-24 Riesel coverage forces exactly half the opposite sheet

For the [two normalized period-24 wheel patterns](https://github.com/eliottcassidy2000/math/blob/a196f94b405882f82ff5aecc3a862e33f25376f7/05-knowledge/results/harmonic_reader_residual_20261116/WHEELS.md) and their 24 translates, use prime labels (3,5,7,13,17,241) and orders (2,4,3,12,8,24). These are [48 reciprocal obstinate/Riesel classes](https://github.com/eliottcassidy2000/math/blob/91509568aaf06eff5a884decb55a5a0798c88879/research/shannon-riesel-obstinate-reciprocal-dihedral-divergent-towers.md). Every full minus cover forces the plus sheet to cover **exactly one parity**, the opposite of the minus p=3 phase. In both normalized patterns p=3 supplies the even phase and the other even-order primes 5,13,17,241 have odd phases. On reversing the sign, only 3 has an odd half-period; it moves to odd and the other four stay odd. Prime 7 has odd order and cannot cover both signs. Translation preserves the claim with the indicated parity reversal. The [classical Riesel–Polignac transfer](https://people.math.sc.edu/filaseta/papers/SierpinskiEtCoPap5.pdf) reverses exponents at fixed sign instead, which preserves each parity. Confusing the two involutions would erroneously turn a one-sided cover into a Brier certificate.

For k=509203, trial division verifies **509203·2^8+1=130355969 is prime**; exponent 8 is one of the uncovered phases of the opposite sheet. This is actual arithmetic, not just a missing local divisor.

If neither sign is required to cover all 24 phases, the same bank can cover at most **19 phases on each sign simultaneously** (i.e. the best minimum of the two counts is 19). Its maximum combined count is 40. Both are attained with minus phases (0,0,0,1,0,5), assigning 7 to minus; the sizes are (19,21). The following census gives both optima. Each even-order prime is allowed one phase and the forced other-sign phase; 7 is assigned to either sign. Allowing a prime's phase to be off the subgroup gives no hits and cannot improve either extremal objective.
```js
const ds=[2,4,3,12,8,24],F=(1<<24)-1;
const H=ds.map(d=>Array.from({length:d},(_,r)=>
 Array.from({length:24},(_,e)=>e%d===r?1<<e:0).reduce((x,y)=>x|y,0)));
const pop=x=>x?1+pop(x&(x-1)):0;
let n=0,full=0,best=0,sum=0;
function go(i,A,B,phase){
 if(i===6){
  n++;best=Math.max(best,Math.min(pop(A),pop(B)));sum=Math.max(sum,pop(A)+pop(B));
  if(A===F){full++;if(B!==H[0][1-phase])throw Error("signed rigidity");}
  return;
 }
 for(let j=0;j<ds[i];j++){
  if(ds[i]%2){go(i+1,A|H[i][j],B,phase);go(i+1,A,B|H[i][j],phase);}
  else go(i+1,A|H[i][j],B|H[i][(j+ds[i]/2)%ds[i]],i===0?j:phase);
 }
}
go(0,0,0,0);
if(String([n,full,best,sum])!=="110592,48,19,40")throw Error("census");
for(let d=2;d*d<=130355969;d++)if(130355969%d===0)throw Error("not prime");
```
This signed invariant is retained by the prime labels, not by an abstract group order or by automorphism tower divergence. It complements the [prior Chan–Pak conditional descent wheel](https://github.com/eliottcassidy2000/math/blob/a196f94b405882f82ff5aecc3a862e33f25376f7/05-knowledge/results/marked_24_13_descent_wheel_20261116/descent/RIESEL_DESCENT.md), which likewise needs the actual phase and factor. No elliptic-curve zero result is used.
