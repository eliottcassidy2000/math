# An exact suffix-sum criterion for the full unit-height basin

The [backward component radius](https://github.com/eliottcassidy2000/math/blob/cb336fdd1e838a0e01c43aac4d0c989e0537c12b/research/gilbreath_one_pass_exact_unit_height_radius_20261214.md) simplifies radically when no right-edge driver exceeds its remaining budget. The criterion is *necessary and sufficient* for the entire maximal candidate interval to collapse. Unlike [pricing a forced last negative fold](https://github.com/eliottcassidy2000/math/blob/9d96e606aaf9c55e39055873448d6d59d4a4027b/research/weil_gilbreath_last_forced_fold_apex_ceiling_and_interval_fibers_20261214.md), it does not look at the proposed endpoint's chart or signs.

Let a_0,...,a_(m−1) be the even right-edge drivers before the last odd driver, and suppose that last driver is 1 (the old wall height in the inductive setting). Define

    S = sum_i a_i,
    E = max(0, max_i (a_i − sum_{j>i} a_j)).

If u(z) is the value after the even drivers, then for every even cap B>=S,

    max_{z=0,2,...,B} u(z) = max(B−S,E).

**Upper bound.** At each fold, |u−a_i| ≤ max(u−a_i,a_i). Iterating the inequality gives u(z)≤max(z−S,E). **Witnesses.** The endpoint z=B takes every forward branch and gives B−S. If E>0 comes from site i, put z=sum_{j<i}a_j. The preceding folds give zero exactly at site i. Its next value is a_i, larger than all later drivers combined, so the final value is exactly E. If E=0 the endpoint alone attains the bound. Both witnesses use only even gaps and belong to the range. This is a closed form for the entire trial-band maximum at the indicated caps, not a heuristic about the true last gap.

Consequently the entire even interval from 0 through S+2 maps to wall height 1 **iff E≤2**. If E≤2, the wall thereafter is z−S−1, so the unit-height basin is exactly one initial interval, of radius S+2. If E>2, the witness above is an explicit rejected trial gap no larger than S. This refines width-only tests and explains why a purely positive trial gap may be unnecessary as a diagnostic: z=0 is a virtual reference, not an asserted prime gap.

There is also a coarser certificate needing no prefix sums once the driver tail is binary: if the final even suffix uses {0,2} and contains m ones after dividing by 2, it tolerates every input through 2m+2. If the largest earlier driver is at most 2m+2, then appending any even full gap <=2m+2 is safe, since each earlier fold maps [0,2m+2] into itself. A proof of a sufficiently long binary suffix with enough nonzero drivers could replace a proof of the sharper local suffix budget.

## Prime replay and the actual remaining claim

On every genuine prime prefix tested through depth 8192 (last prime 84053), E≤2. The binary-tail certificate also covers the actual next gap in all those cases. After depth 100 the smallest observed binary-tail cap was 82 (at depth 105); the stronger sum radius there was 100. At the record gap of 72 after prime 31397, the binary-tail cap alone was 3434 and the exact radius was 3454. Checking the 13 records separately is therefore possible in this corpus; this does not prove growth of either budget at unbounded depths.

The suffix criterion does not propagate simply from prior wall heights. The prime-labelled **nonconsecutive** tape 2,3,5,7,11,19,29 has all prior wall heights 1 but right edge (10,2,2,0,0,1), so E=6. The virtual trial gap 0 already gives new height 5. This is not a consecutive prime counterexample, but rules out an induction that uses only ‘all earlier apices were one’ and endpoint primality as its hypothesis. There remain two concrete arithmetic jobs: prove the driver inequalities for actual prefixes, or prove a weaker binary-tail certificate, and bound the immediate next gap by the resulting radius.

```js
function foldEven(D,z){return D.reduce((v,d)=>Math.abs(v-d),z);}
function formula(D,B){
 let S=0,def=0;for(let i=D.length-1;i>=0;i--){def=Math.max(def,D[i]-S);S+=D[i];}
 if(B<S)throw Error("outside range");return Math.max(B-S,def);
}
function budgetAudit(N){
 let c=new Uint8Array(300000),p=[];for(let n=2;n<c.length&&p.length<N+2;n++)if(!c[n]){p.push(n);for(let j=n*n;j<c.length;j+=n)c[j]=1;}
 let D=[1],flag=[],nomark=[],binaryFail=[],minTail=null,maxStart=0,ratio=Infinity,lastNovel=0,records=[],record=0;
 for(let n=1;n<=N;n++){
  const g=p[n+1]-p[n];if(D.at(-1)!==1)throw Error("wall");
  let U=2,first=-1,slack=Infinity,M=0,m=0,t=n-2;
  for(let i=n-2;i>=0;i--){if(D[i]>U&&first<0)first=i;slack=Math.min(slack,U-D[i]);U+=D[i];M=Math.max(M,D[i]);}
  for(;t>=0&&D[t]<=2;t--)m+=D[t]===2;
  const tail=2*m+2;
  if(first>=0){flag.push([n,first,D[first],U]);lastNovel=n;}
  if(tail<Math.max(M,g))binaryFail.push([n, t, tail,M,g]);
  if(n>=100){ratio=Math.min(ratio,tail/n);maxStart=Math.max(maxStart,t/n);if(!minTail||tail<minTail[1])minTail=[n,tail,t,M,g];}
  if(g>record){records.push([n,g,first,U,tail,M]);record=g;}
  let a=[g];for(const d of D)a.push(Math.abs(a.at(-1)-d));D=a;
 }
 return {N,flag:flag.slice(0,30),fails:flag.length,lastNovel,binaryFail:binaryFail.slice(0,30),bf:binaryFail.length,minTail,maxStart,ratio,records,last:p.at(-1)};
}
for(let k=0;k<15625;k++){
 let x=k,D=[];for(let i=0;i<6;i++){D.push(2*(x%5));x=Math.floor(x/5);}
 const S=D.reduce((a,z)=>a+z,0);
 for(let B=S;B<=S+10;B+=2){
  let A=0;for(let z=0;z<=B;z+=2)A=Math.max(A,foldEven(D,z));
  if(A!==formula(D,B))throw Error("extremum");
 }
}
const a=budgetAudit(8192);
if(a.fails||a.bf||a.last!==84053||a.minTail[1]!==82)throw Error("prime fixture");
```
