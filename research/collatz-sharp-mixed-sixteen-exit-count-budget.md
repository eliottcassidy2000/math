# A sharp mixed Collatz budget through sixteen exits

This extends the [separate fast-pair rules](https://github.com/eliottcassidy2000/math/blob/5b52282aa60bd1ec06db15d6025bb0e5f5372606/research/collatz-fast-pair-finite-descent-atlas-ghost-five.md). Measure times between odd entries for the shortcut map. An odd run of length two followed by exactly one even is F; a single odd with at least one even is S; two odds with at least two evens is E. Stop reading the language when an odd run of length three appears. A packet in this note ends with an exit, S or E.

**Theorem (exact arithmetic plus a finite check).** Let the input be an odd integer n>1. Take a legal packet containing f fast pairs, s singleton exits, and e slow-pair exits, in any order, with 1≤s+e≤16. If

    (9/8)^f (3/4)^s (9/16)^e < 1,

then the odd landing is strictly below n. Extra even steps at exits are allowed. For the language with exactly the minimum number of even steps at each exit, the bound is sharp: if the inequality fails, every legal realization strictly expands. Consequently a trajectory that eventually splits into such packets converges to 1. This covers arbitrarily many violations of the older separate limits of two and four fast pairs per exit: seven fast pairs can be paid by a singleton and slow exit together, and nine by two slow exits. Sixteen slow exits can pay for 78 fast pairs. No claim is made that all trajectories admit such a splitting.

## The comparison tournament sorts the carry

The minimal maps, in ordinary n coordinates, are

    F(n)=(9n+5)/8, S(n)=(3n+1)/4, E(n)=(9n+5)/16.

Every extra even divides an intermediate result further. All maps are increasing, so evaluating the *same* word with the minimal maps gives a true real upper bound; it is not assumed to preserve the actual parity word. If f_i(t)=a_i t+b_i with b_i>0, the affine difference between i then j and j then i equals

    b_i b_j [(a_j−1)/b_j − (a_i−1)/b_i].

So the pairwise comparison tournament is transitive: sorting by (a_i−1)/b_i increasingly maximizes the carry, and the reverse sort minimizes it. Specifically the maximum order here is E,S,F. If the last exit is pinned, sort everything before it. This is the precise relation between the pairwise tournament and the noncommutative affine product: the slope survives all reorderings, the comparison tournament orders their carry extrema, and the real extremum is used only as an upper bound on the actual run.

For each (s,e), take the largest f permitted by the strict slope inequality. Inserting another F increases the landing for every positive input, so this one f dominates every lower count. For each possible final exit calculate the sorted affine numerator A n+B and denominator D. If n>B/(D−A), the transfer drops. Over all s+e≤16 the largest floor of this cut is **1,690,485**. It is at sixteen slow exits and 78 fast pairs, on E^15 F^78 E. This bound forgets the dyadic legality only on the *upper* side: there is no assumption that the worst real composition occurs at its hypothetical fixed point on a legal cylinder.

For n at or below the cut, the replay checks **2,070,326** eligible exit-prefixes directly on actual integer orbits, including the extra-even branches. Any run that has reached 1 has only odd landing 1 thereafter. Each parsed finite prefix ends at an odd integer; three odds in a row exits the language, and infinitely many F with no exit would require arbitrarily high valuation of n+5, which the positive integer cannot have. This justifies the finite check. Finally every finite minimal parity word has a positive dyadic cylinder. The terminal odd condition can be imposed by one more bit, because shifting the seed by the original dyadic modulus shifts its endpoint by the odd positive numerator multiplier. A failing slope inequality thus gives genuine expanding cylinders in the minimal language, since B>0.

## Replay

```js
const K=16,H=1690485,caps=[],M={F:[9n,5n,8n],S:[3n,1n,4n],E:[9n,5n,16n]};
function height(e,s,f,last){
 let A=1n,B=0n,D=1n;
 function take(z){const[a,b,d]=M[z];B=a*B+b*D;A=a*A;D=d*D;}
 for(let i=0;i<e;i++)take('E');
 for(let i=0;i<s;i++)take('S');
 for(let i=0;i<f;i++)take('F');
 take(last);
 return B/(D-A);
}
let cut=0n,where;
for(let k=1;k<=K;k++){
 caps[k]=[];
 for(let e=0;e<=k;e++){
  const s=k-e;
  let A=3n**BigInt(s+2*e),D=4n**BigInt(s+2*e),f=0;
  while(9n*A<8n*D){A*=9n;D*=8n;f++;}
  caps[k][e]=f;
  for(const last of ['S','E']){
   if((last==='S'&&!s)||(last==='E'&&!e))continue;
   const z=height(e-(last==='E'),s-(last==='S'),f,last);
   if(z>cut){cut=z;where=[s,e,f,last];}
  }
 }
}
if(cut!==BigInt(H)||where.join()!=="0,16,78,E")throw Error("height");
let charts=0,record=0;
for(let n=3;n<=H;n+=2){
 let x=n,k=0,e=0,f=0;
 for(;;){
  let a=0,b=0;
  while(x%2){
   if(++a>2)break;
   // Invariant x<2^51 also makes the next numerator exactly representable.
   x=(3*x+1)/2;
   if(!Number.isSafeInteger(x)||x>=2**51)throw Error("precision");
   record=Math.max(record,x);
  }
  if(a>2)break;
  while(x%2===0){b++;x/=2;}
  if(a===2&&b===1){f++;continue;}
  k++;if(a===2)e++;
  if(f<=caps[k][e]){
   charts++;
   if(x>=n)throw Error(JSON.stringify({n,x,k,e,f}));
  }
  if(k===K||x===1)break;
 }
}
if(charts!==2070326||record!==6377282)throw Error("replay");
```

Archive draws: the [Rule 30 seam pin](https://github.com/eliottcassidy2000/math/commit/830a3e0a544bacc63ea0ad4ff0d84c9bc95952f7) suggested pinning the final exit before projecting to counts; the [65 orientation split](https://github.com/eliottcassidy2000/math/commit/098fffc807ebc2d7f8c5d31e499bd79d9bbebfb7) suggested separating a real affine envelope from the integer sheet that realizes it; the [Vandermonde carry-bit tree](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) suggested using a single proved lift cutoff before the finite exception check.
