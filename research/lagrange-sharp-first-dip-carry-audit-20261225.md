# Sharp first-dip carry envelope and a 51,937-step comparison audit

This extends the comparison horizon in the pinned [Plasma L22 proof](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/wiki/theory/models_computation/L22_sigma_chi_agreement/_proof.md). The conclusion is conditional on a coefficient dip within the stated time, and is not a uniform bound on when positive starts first dip.

## Sharp carry bound

Write j for the first coefficient dip 3^a<2^j, with a odd departures. No first dip can occur on an odd step, and, for a≥1, 2^(j−1)<3^a<2^j, so j=bitlength(3^a). If q_i is the zero-based shortcut position of the i-th odd departure, the absence of a previous dip at length q_i gives q_i≤floor((i−1)log₂3), including q_1=0. The affine carry is Σ_{i=1}^a 3^(a−i)2^{q_i}. It is largest at the delayed odd locations q_i=floor((i−1)log₂3), all simultaneously admissible: after the i-th odd step, the next one comes exactly at the last step where the prefix with i ones remains above unit slope. The final zero pushes below unit slope. So the maximum carry is exactly R_a, with R_0=0 and R_(a+1)=3R_a+2^{floor(a log₂3)}. The a=0 even class has no carry. This is a bound on all residue classes even when the maximizing word is not realized by a small positive seed.

For a fixed a and j, any actual first-dip seed n>R_a/(2^j−3^a) *must* descend at its dip. Before the first dip it cannot descend, since its slope is greater than one and all carries are nonnegative. Therefore to prove σ=χ through a given dip horizon, the only literal seeds to test are at most the maximum of floor(R_a/(2^j−3^a)) in the horizon.

## Exact audit

For 1≤a≤32768, the largest floor is 206,178,386 at a=15,601 and j=24,727. This covers every first dip through j=51,937, the Beatty level of the final a. The replay uses all 16-bit classes. If a class dips within those 16 steps, it checks the least member exceeding 1 in that class and uses the affine slope to cover all its larger members. Only 2,114 classes survive that early read; enumerate their seeds below the common bound and check their literal first dips. This is 6,650,714 exact point tests, with no disagreements. The largest dip time among these point tests is 376, first observed in the replay’s residue-order scan at seed 63,728,127. No comparison step switched to BigInt in the literal loop; the integer recurrence for the horizon and carry always uses BigInt.

**Conclusion:** every positive n>1 whose first coefficient dip occurs by shortcut step 51,937 actually descends at that step. No assumption about the first-dip time of a hypothetical counterexample has been made.

For the asymptotic threshold rather than its finite replay, each term in R_a/3^a is at most 1/3. The [pinned 4.12 irrationality estimate](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p05_non_reaching_orbits/rising_blocks.tex) then bounds the exceptional starting seeds by O(j^5.12), since 1−3^a/2^j is at least a constant times j^(−4.12) at a first dip. This gives an eventual 0/1 effective high-part threshold in L20, not an all-k agreement theorem.

```json
{"A":32768,"L":16,"horizon":51937,"limit":206178386,"at":15601,"jAt":24727,"classes":2114,"nRuns":6650714,"big":0,"last":376,"where":63728127}
```

```js
function verify(A=32768,L=16){
 let p=1n,R=0n,max=0n,at=0,j=1,P=2n,jAt=0;
 for(let a=1;a<=A;a++){R=3n*R+(P>>1n);p*=3n;while(P<p){P<<=1n;j++;}const d=P-p,z=R/d;if(z>max){max=z;at=a;jAt=j;}}
 const limit=Number(max), mod=2**L, threshold=[0];
 let U=1n,V=1n, b=0;
 for(let h=1;h<=j;h++){U*=2n;while(V<U){V*=3n;b++;}threshold[h]=b;}
 let classes=0,big=0, last=0,where=0,nRuns=0;
 for(let r=0;r<mod;r++){
   let y=r,a=0,t=0;
   for(;t<L;){t++;if(y%2){a++;y=(3*y+1)/2;}else y/=2;
    if(a<threshold[t]){const n=r>1?r:r+mod;if(y+3**a*(n-r)/2**t>=n&&n<=limit)throw ["early",n,t];break;}
   }
   if(t<L||a<threshold[t])continue;
   classes++;const m=3**a;
   for(let n=r===1?1+mod:r;n<=limit;n+=mod){
     nRuns++;let x=y+(n-r)/mod*m,w=L,c=a,X=null;
     while(c>=threshold[w]){
       if(++w>j)throw ["too long",n];
       if(X!==null){if(X&1n){c++;X=(3n*X+1n)/2n;}else X/=2n;}
       else if(x%2){c++;if(x>(Number.MAX_SAFE_INTEGER-1)/3){big++;X=(3n*BigInt(x)+1n)/2n;}else x=(3*x+1)/2;}
       else x/=2;
     }
     if(X!==null?X>=BigInt(n):x>=n)throw ["disagreement",n,w];
     if(w>last){last=w;where=n;}
   }
 }
 return {A,L,horizon:j,limit,at,jAt,classes,nRuns,big,last,where};
}
console.log(verify());
```
