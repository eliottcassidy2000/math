# First quarter in the {2,5,r} and {3,5,r} banks

For every prime r≥7, the first normalized degree with reduced denominator four is r+37/4 for {2,5,r}, and r+39/4 for {3,5,r}. Each has exactly one discrepancy up to overall sign. The witness is [Ramanujan’s singleton star](https://github.com/eliottcassidy2000/math/blob/edf39796a2e52517c7bd756735b6ee619fc5c78e/research/ramanujan_mixed_prime_three_single_shifts_exact_profile_20261214.md) with central weight 6. The new result is a lower bound over all legal discrepancies, using [Weil’s stabilization idea](https://github.com/eliottcassidy2000/math/blob/21895e383615a0e22fb53d60c89f25e84bf2d012/research/weil_first_quarter_mixed_prime_23r_20261214.md) and the [2,3,5 slice census](https://github.com/eliottcassidy2000/math/blob/b17427515680069a3e2a6fdb6ab1a8da99c519d4/research/mixed_prime_235_exact_first_quarter_20261214.md). The result does not address larger banks or unrestricted #600.

Use the [exact prefix norm](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md). Set K=r+C with C=37/4 or 39/4. A quarter block must be high in all three directions (a binary axis strips and leaves at most half-integers). Some block must have quarter cost, or their sum is half-integral. At r≥11, any b≥2 costs at least br for its high r-slice, beyond K. At r=7 only b=2 could afford a high r-slice, and is coprime only for p=3. Then K/b≤67/8<r+p, ruling out a simultaneous high p-direction by the [sum/product bound](https://github.com/eliottcassidy2000/math/blob/5d8295a31f6a61da88decb1abd6cbee5a6e0e22a/research/mixed_prime_first_fraction_universal_two_smallest_sheets_20261214.md): joint high costs at least pr, and disjoint high directions cost at least p+r. Thus a quarter lives in b=1 and adding any other nonzero block strictly raises the cost.

Since r²>K, the r-slices are Z, −Z−rQ, rQ, where Z and Q are zero-line matrices with entry divisor p^max(i−1,0)·5^max(j−1,0). Orient Q by taking its first nonzero entry positive. The r-direction bill is (||Z||₁+r||Q||₁)/4, and a nonzero Q has mass at least four. Thus ||Z||₁≤4C and ||Q||₁≤floor(4K/r). A nonzero matrix cell divisible by d forces mass at least 4d (balance across its row, then cancel that row in each column). Accordingly for both matrices individual row or column divisors beyond C can be discarded, since also K/r≤C. This leaves three 5-columns and finitely many p-rows independent of r.

At r≥11 the Q bound is at most seven, and the only oriented Q within the bound is the unit alternating rectangle on the first two rows and columns. For verification, any nonzero high p-row would force absolute mass at least 4p≥8, and a high 5-column at least 20; on the remaining binary rectangle the multiple must be one. Consequently the set of allowable Z and Q is constant. Prefix constant terms have magnitude at most ||Z||₁/2: on the old axes they are signed prefixes of zero-sum lines, and on the r-axis they are single entries or zero. Hence the candidates for the sitewise maximum become affine with integer slopes and intercepts in [−39,39]. For r≥79 the absolute-value signs are fixed and distinct slopes can no longer cross; equal slopes are ordered by constant terms. The sum of dominant slopes is eight, since for the pure array (0,−Q,Q) all three directions consist of adjacent opposite pairs, and the eight nonzero sites each contribute one. The norm numerator minus 8r, and therefore its denominator class, is constant from r=79 on. The all-high flags are also constant because Q is binary on the old axes. This proves that a finite check of primes through 79 certifies the entire claim. The unique winning Z has rows (−6,1,5), (6−p,p−1,−5), (p,−p,0), then zeros.

## Exact replay (JavaScript, no dependencies)

```javascript
const norm = (A,I,J,K)=>{let N=0;for(let i=0;i<I;i++)for(let j=0;j<J;j++)for(let k=0;k<K;k++){let a=0,b=0,c=0,w=A[J*i+j][k];for(let t=0;t<i;t++)a+=A[J*t+j][k];for(let t=0;t<j;t++)b+=A[J*i+t][k];for(let t=0;t<k;t++)c+=A[J*i+j][t];N+=Math.max(...[a,b,c].map(v=>Math.abs(v)+Math.abs(v+w)));}return N;};
const scan = function test(p,q,r,cap,needWitness=true){
const factors=(x)=>{let L=[1,1],v=x;while(v<=cap-r){L.push(v);v*=x;}return L;};
const F=factors(p),G=factors(q);if(G.length!==3||r*r<=cap)throw Error("unhandled");
function mats(L,orient=false){const rows=F.map(g=>{const R=[];for(let x=Math.ceil(-L/g)*g;x<=L;x+=g)for(let z=Math.ceil(-L/(g*q))*g*q;z<=L;z+=g*q){let y=-x-z,s=Math.abs(x)+Math.abs(y)+Math.abs(z);if(s<=L)R.push({x,z,s,v:[x,y,z]});}return R;});const out=[];
function go(i,X,Z,S,ar){if(i===F.length-1){const x=-X,z=-Z,y=-x-z,s=S+Math.abs(x)+Math.abs(y)+Math.abs(z);if(s<=L&&x%F[i]===0&&z%(F[i]*q)===0){let v=[...ar,x,y,z];if(!orient||v.find(Boolean)>0)out.push({s,v});}return;}for(const a of rows[i])if(S+a.s<=L)go(i+1,X+a.x,Z+a.z,S+a.s,[...ar,...a.v]);}
go(0,0,0,0,[]);return out;}
const Q=mats(Math.floor(4*cap/r),true),Z=mats(Math.floor(4*cap-4*r)),min={best:cap+1,wins:[],counts:{Q:Q.length,Z:Z.length,n:0,mixed:0}}, qs={};for(const a of Q)for(const b of Z){if(r*a.s+b.s>4*cap)continue;min.counts.n++;const A=b.v.map((u,i)=>[u,-u-r*a.v[i],r*a.v[i]]);if(!A.slice(6).some(x=>x.some(Boolean))||!A.some((x,i)=>i%3===2&&x.some(Boolean)))continue;min.counts.mixed++;const N=norm(A,F.length,3,3)/8;if(N*8%4===2&&N<=cap){qs[N]=(qs[N]??0)+1;if(N<min.best){min.best=N;min.wins=[];}if(N===min.best)min.wins.push(A);}}
return {...min,qs,F};
};
let cases=0, pairs=0;
for(const p of [2,3]) for(let r=7;r<=79;r+=2){
  if(Array.from({length:Math.floor(Math.sqrt(r))-1},(_,i)=>i+2).some(i=>r%i===0)) continue;
  const K = r+(p===2?37:39)/4;
  const got=scan(p,5,r,K);
  const Z=[-6,1,5,6-p,p-1,-5,p,-p,0], Q=[1,-1,0,-1,1,0,0,0,0];
  const expected=Array.from({length:3*got.F.length},(_,i)=>{
      const z=Z[i]||0,q=Q[i]||0; return [z,-z-r*q,r*q];
  });
  if(got.best!==K || JSON.stringify(got.wins)!==JSON.stringify([expected])) throw Error(p+","+r);
  cases++; pairs+=got.counts.n;
}
if(cases!==38 || pairs!==18023) throw Error("wrong census");
for(const p of [2,3]) {
  const C=p===2?37/4:39/4;
  if(scan(p,5,11,11+C).counts.Q!==1) throw Error("nonrigid high slice");
}
```

Executed replay: 38 banks, 18,023 affordable slice pairs before checking the high-axis flags. The [signed-mass atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/62984e8d97d2a0d3ac502e0d1f815918475cac6a/concepts/hidden-mixed-direction/README.md) and [three archive draws](https://github.com/eliottcassidy2000/math/blob/965d37bb734f2472487d073f35611043c7065b37/research/mixed_prime_two_sheet_first_fraction_all_pairs_20261214.md#archive-transfers-and-finite-check) transfer as follows: cancellation completes the final row, the parity grid tests denominator, and deterministic mass controls the finite search. Next question: can an additional sheet lower these triple-specific thresholds?
