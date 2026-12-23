# Correlated coarse Gilbreath data: exact prefix transport and two-endpoint affine certificates

2026-12-23. Parmenides' signed-fold box test (abstract-structures 9ee638e6) and parity lane endpoint test (146dfca9) suggest replacing independent uncertainty by actual overlapping interval sums. **Exact theorem:** all fixed-sign row checks and the final apex range on a correlated interval-sum region reduce to min-cost flow, with integer extremizers. A special adjacent-sum bank uses only two endpoint replays and can certify a constant apex even when every individual height is ambiguous and the independent-input box fails. This is a finite local-prime-window theorem, not a proof of Gilbreath.

## Prefix transport dictionary
Write x_i=P_i-P_(i-1), i=1,...,n, with P_0=0. The uncertainty region has integer interval constraints L_ij<=P_j-P_i<=U_ij, including positive gap and finite individual upper bounds. Form a directed graph on P_0,...,P_n with arcs i->j of cost U_ij and j->i of cost -L_ij. A negative cycle is exactly infeasibility; otherwise a shortest-path potential realizes an integer feasible tape. Assume the graph is strongly connected, e.g. the individual bounds supply adjacent edges in both directions.

For any signed pre-fold linear form w·x, its prefix demand vector is
  c_0=-w_1, c_i=w_i-w_(i+1) (1<=i<n), c_n=w_n,
and sum c_i=0. The exact maximum equals the minimum cost of a nonnegative flow whose inflow minus outflow equals c. Indeed multiply each difference upper bound by the corresponding nonnegative arc flow and sum to get the upper bound c·P; equality at the optimum is ordinary finite LP duality. Equivalently transport the negative c units to positive c along the all-pairs shortest distances (uncapacitated arcs, no negative cycle). The minimum is the negative of the maximum with -c. Difference constraints have an integral matrix: each row has one +1 and one -1, with P_0 pinned. Thus both extrema have integer feasible gap tapes, not just continuous witnesses. This also follows by choosing a shortest-path potential in the residual min-cost-flow network. The demand mass is half the total variation of the extended vector (0,w,0); no need to expand big integer demands into single units in an algorithm.

Process the triangle row by row: whenever the exact min is >=0 or the exact max <=0, choose the appropriate sign and propagate its integer linear form. If min<0<max, this gate really changes sign on feasible tapes (strict signs are attained at integer witnesses). A successful full replay makes its last signed form valid on the whole feasible region and yields exact integer extrema by the same transport. Failing fixed-sign replay does not imply that the absolute apex varies, as Parmenides' endpoint-parity work explicitly demonstrates.

## Exact sums collapse into components
If the supplied intervals are exact, their edges fix relative prefix coordinates within connected components. After subtracting one known feasible prefix vector, all remaining prefix freedom is a constant per component. Thus any linear form with aggregate demand zero on each component is determined by those readings alone, even without magnitude inequalities. Conversely nonzero aggregate demand varies on the unconstrained affine reading fiber (positivity can further restrict it). This is an exact row-space condition: it preserves a named coordinate rather than merely a total number of possible tapes.

All adjacent two-gap sums x_i+x_(i+1) form the prefix edges i-1 -> i+1 and leave precisely the even and odd prefix components. For a reference tape a, every compatible positive-integer tape is
  x_i(t)=a_i+(-1)^(i-1)t,
where t is integral in [max_(i odd)(1-a_i), min_(i even)(a_i-1)]. This interval is nontrivial exactly when both parity minima do not force t=0. More generally choose a from the measured sums via any arbitrary first gap and solve the same inequalities.

Every row is affine in t on the entire interval if its pre-fold forms have equal weak signs at BOTH endpoints. This inductive test is necessary and sufficient for a fixed affine sign replay; the sign-zero tie may be oriented either way. A successfully propagated apex is constant iff its alternating coefficient is zero. More generally, if a gate straddles zero, split the parameter interval at its rational crossing; recurse on the resulting affine chambers. This gives an exact finite piecewise-affine algorithm in one dimension, even when signs flip, and never samples unobserved prime gaps.

## Actual consecutive prime witnesses
At primes 1051,1061,1063,1069,1087,1091 the half gaps are (5,1,3,9,2). The only data read are the adjacent sums (6,4,12,11). The feasible t interval is [-1,0], with two integer tapes, the stated one and (4,2,2,10,1). All five individual gap values are ambiguous. Every gate passes the correlated endpoint test, and the signed apex is x1-2x3+x5=1. Its independent marginal gap box instead gives [-1,3], so the fixed-sign box test fails at the final gate. The additional relation is an actual prefix component, not a smaller individual error bar.

Exact sieve through 1,000,000, starting at prime 3, scanned all sliding windows with n=3,...,12 half gaps. Only nontrivial t intervals are counted. Number of full fixed-sign replays, of those with constant apex, and of those where the independent initial marginal-box sign test fails on a gate of the same signed replay:
 n       3   4   5   6   7   8  9 10 11 12
 signs   0 861 714 459 260 127 58 21  8  3
 fixed   0   0 388  79 161  39 36  5  4  0
 boxfail 0   0 266  68 160  39 36  5  4  0
These are local window apexes, not leading Gilbreath ones. Some have constant apex larger than one. The result is genuine compression of actual prime-gap material, not a universal bound for all consecutive primes.

## Replay
```js
let P=1000000,is=new Uint8Array(P+1).fill(1);is[0]=is[1]=0;
for(let a=2;a*a<=P;a++)if(is[a])for(let j=a*a;j<=P;j+=a)is[j]=0;
let primes=[];for(let a=3;a<=P;a+=2)if(is[a])primes.push(a);
let gaps=primes.slice(1).map((p,i)=>(p-primes[i])/2);
for(let n=3;n<=12;n++){
 let c=0,same=0,boxfails=0;
 for(let i=0;i+n<=gaps.length;i++){
  let a=gaps.slice(i,i+n),lo=-Infinity,hi=Infinity;
  for(let j=0;j<n;j++)if(j%2===0)lo=Math.max(lo,1-a[j]);else hi=Math.min(hi,a[j]-1);
  if(hi<=lo)continue;
  let x=a.map((v,j)=>v+(j%2?-hi:lo)),y=a.map((v,j)=>v+(j%2?-lo:hi));
  let w=a.map((v,i)=>a.map((_,j)=>+(i===j))),r=a.map((v,j)=>[v,j%2?-1:1]);
  let fixed=true,boxfail=false;
  while(r.length>1&&fixed){
   let R=[],W=[];
   for(let j=0;j<r.length-1;j++){
    let b=r[j+1][0]-r[j][0],s=r[j+1][1]-r[j][1],u=b+s*lo,v=b+s*hi;
    if(Math.min(u,v)<0&&Math.max(u,v)>0){fixed=false;break}
    let ww=w[j+1].map((k,i)=>k-w[j][i]);
    let min=ww.reduce((sum,k,i)=>sum+k*(k>=0?x[i]:y[i]),0),
        max=ww.reduce((sum,k,i)=>sum+k*(k>=0?y[i]:x[i]),0);
    if(min<0&&max>0)boxfail=true;
    let sign=Math.min(u,v)>=0?1:-1;
    R.push([sign*b,sign*s]);W.push(ww.map(k=>sign*k));
   }
   r=R;w=W;
  }
  if(fixed){c++;if(r[0][1]===0){same++;if(boxfail)boxfails++}}
 }
 console.log(n,c,same,boxfails);
}
```
General transport was also checked on 1,500 deterministic small overlapping-interval/w forms against exhaustive positive tapes with individual range 1..4 (300 banks, five signed objectives each); shortest-path costs were matched by exact subset assignment of the small integral demands.

## Archive structural translations
- 3a88cb64, signed interval-flux query lower bound: prefix cuts are the true unknown bank even with long adaptive measurements. Here two parity prefix components leave one alternating unknown rather than independently uncertain gaps.
- bc1e437d, continuum Ferrers transport with monotone interpolation: a linear/convex marginal optimum can be realized while preserving physical constraints. Here exact discrete transport duality is stronger: each extremizing potential is integral.
- 9690b5aa, two-tail prime wheel: prefix ledgers can count full interval sets but do not by themselves certify prime occurrences. Here the consecutive-prime input is genuine, but alternative admissible tape completions are deliberately allowed, and one must still bound their signed folds.
The next target is a leading-prefix certificate using several overlapping even-length readings and a small number of odd-length checks. The exact flow is a numerical/proof certificate, not a theorem that actual primes always permit a low-cost certificate.
