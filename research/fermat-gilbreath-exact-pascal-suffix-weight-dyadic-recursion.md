# Exact Pascal suffix cost extends the rooted Gilbreath block certificate

**Finite rooted result.** Starting from the first 100,000 primes, ending at 1,299,709, the leading one survives the next **1,782 arbitrary appends** of positive even gaps at most 114. The first 10,000 primes certify **281** appends at cap 72. These improve the old certificates of 1,777 and 275, respectively. For the first 1,000 primes the certificate stays at 58 (cap 34). This is for the actual rooted prefix followed by *every* bounded hypothetical continuation; it does not establish the bounds on actual gaps beyond the certificate or their indefinite renewal.

The improvement comes from replacing independent-lane relaxation in [Neményi's data-dependent drain certificate](https://github.com/eliottcassidy2000/math/blob/0434e1cde329b3ea7e86c83d49e4ed84de4ddb55/05-knowledge/results/nemenyi_gilbreath_data_dependent_pascal_lane_extension_20261212.md) by exact minimization. Keep the integer drain and its data-dependent cutoff unchanged. After j appends let A be the surviving old binary suffix at that cutoff, D=I+forward shift, and B the possible new suffix of length |A|+j. Every actual B satisfies D^j B=A. If the minimum weight of all such B is at least K−1, reverse-folding its binary suffix already covers [0,K], where K is the cap on the half-gaps and all drivers. The [rooted interval criterion](https://github.com/eliottcassidy2000/math/blob/eedfb1f5a9f3944d1b895cb2cea24b24f0346d8a/research/gilbreath-leading-one-exact-gap-hole-criterion.md) then guarantees the next leading one. Below-threshold exact minima only show this certificate stalls, since not every binary completion need be reachable after the integer drain.

## Exact minimum with arbitrary weights

Use the binary Newton basis \(\binom{i}{k}\) mod 2. Applying D^j drops the first j Newton coefficients, by the binomial finite-difference identity. A particular solution is obtained by shifting the Newton coefficient array of A by j and filling the initial coefficients with zeros; both changes of basis are the same binary subset transform. All other solutions differ by a word in K_j, the span of the first j Newton basis words. They repeat with period Q, the smallest power of two at least j, by the subset form of Lucas's identity.

Aggregate the cost of choosing a correction 0 or 1 into two weights c0[r],c1[r] on each residue r mod Q. To minimize over K_j exactly, use its two-half decomposition, with Q=2H:
- If j≤H, the word is (u,u), with u∈K_j on H positions. Add the two halves' cost tables coordinate by coordinate.
- If j>H, the word is (u,u+v), with u an arbitrary H-word and v∈K_(j−H) on H positions. For each bit of v, independently minimize the two allowed physical pairs: (0,0)/(1,1) for v=0 and (0,1)/(1,0) for v=1. Recurse only on v.

The decomposition follows from the high binary digit of the Newton basis index: indices below H have identical halves, while indices H+k vanish in the first half and give basis word k in the second. The base cases j=0 and j=Q are the zero word and a free word. Recursion costs O(Q) once costs are aggregated, with no enumeration of 2^j boundary states; backtracking also gives a cheapest completion. Including the two subset transforms costs O((|A|+j)log(|A|+j)) per width. This works for arbitrary binary A, not just prime samples.

## Replay

Run the archived primeEdge and foldRun definitions, without their test loop, then append these functions and the tests below. The 2,032 exhaustive tests compare against every free Newton prefix on inputs of lengths one through seven and orders one through eight.

```js
function pas(a){for(let b=1;b<a.length;b*=2)for(let i=0;i<a.length;i++)if(i&b)a[i]^=a[i-b];}
function cost(c0,c1,j){
 if(j===c0.length)return c0.reduce((a,b,i)=>a+Math.min(b,c1[i]),0);
 if(!j)return c0.reduce((a,b)=>a+b,0);
 let n=c0.length,h=n/2,o=new Int32Array(h),p=new Int32Array(h);
 if(j<=h){for(let i=0;i<h;i++){o[i]=c0[i]+c0[i+h];p[i]=c1[i]+c1[i+h];}}
 else{for(let i=0;i<h;i++){o[i]=Math.min(c0[i]+c0[i+h],c1[i]+c1[i+h]);p[i]=Math.min(c0[i]+c1[i+h],c1[i]+c0[i+h]);}}
 return cost(o,p,j<=h?j:j-h);
}
function exact(A,j){
 const a=A.slice();pas(a);const b=new Uint8Array(a.length+j);b.set(a,j);pas(b);
 let Q=1;while(Q<j)Q*=2;const c0=new Int32Array(Q),c1=new Int32Array(Q);
 for(let i=0;i<b.length;i++)(b[i]?c0:c1)[i%Q]++;
 return cost(c0,c1,j);
}
function check(A,j){let c=0,w=Infinity;
 for(let v=0;v<1<<j;v++){
  const a=A.slice();pas(a);const b=new Uint8Array(a.length+j);b.set(a,j);for(let i=0;i<j;i++)b[i]=(v>>i)&1;pas(b);
  let w1=0;for(const x of b)w1+=x;w=Math.min(w,w1);
 }
 return exact(A,j)===w;
}
function sharp(a,K,old){
 const n=a.length,next=new Int32Array(n+1);next[n]=n;for(let i=n-1;i>=0;i--)next[i]=a[i]?i:next[i+1];
 const data=[]; for(let j=old;j<2500;j++){let b=0;for(let l=0;l<K-1;l++){if(b>=n){b=n+j;break;}b=next[b]+j;}
  if(b>=n){data.push([j,b,n,0]);break;}const v=exact(a.slice(b),j);data.push([j,b,n,v]);if(v<K-1)break;
 } return data;
}
let tests=0;
for(let n=1;n<=7;n++)for(let j=1;j<=8;j++)for(let k=0;k<1<<n;k++){
 const A=Uint8Array.from({length:n},(_,i)=>(k>>i)&1);
 if(!check(A,j))throw Error([n,j,k]);tests++;
}
if(tests!==2032)throw Error("case count");
for(const [N,old,want,stop] of [[1000,58,58,11],[10000,275,281,31],[100000,1777,1782,21]]){
 const {bin,K}=primeEdge(N);
 if(foldRun(bin,K).k!==old)throw Error("prior lane certificate");
 const r=sharp(bin,K,old),last=r.at(-1);
 if(last[0]!==want||last[3]!==stop)throw Error(JSON.stringify(r));
 console.log({N,K,r});
}
```

At width 1,777 the exact minimum is **134**, versus the old relaxed 36 and the required 56. The next weights are 124, 113, 68, 58 and then 21 at width 1,782. At width 275 the exact minimum is 110; from widths 276 through 281 it is 95, 81, 60, 58, 36, 31 (required 35). Check every intervening width: monotonicity is not assumed.

Three archive routes: the [Lonely Runner all-prefix component bound](https://github.com/eliottcassidy2000/math/blob/820d0c98934f26f947b0cded2beda52d7385ea97/01-canon/theorems/THM-1233-all-prefix-component-span-compactification.md) motivates checking every width, not just the last; the [planar Jacobian completion atlas](https://github.com/eliottcassidy2000/math/blob/820d0c98934f26f947b0cded2beda52d7385ea97/07-reflections/planar-jacobian-dephasing-gain-square-row-counterexample-atlas-codex-20260818.md) distinguishes failure of a relaxation from an actual witness; the [Kleene/Frobenius runner slice repair](https://github.com/eliottcassidy2000/math/blob/820d0c98934f26f947b0cded2beda52d7385ea97/research/lonely-runner-kleene-frobenius-slice-repair.md) suggests making the halving rank explicit instead of conflating a self-reference identity with an infinite termination proof.
