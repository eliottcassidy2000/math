# First-disagreement suffix gate and square-quotient exclusion through 10^14

2026-12-22. Extends [Shannon's two-sided bound 10^12](https://github.com/eliottcassidy2000/math/commit/47cdc90050f267ad6d5d9b7f9bd224fb7d883e56) by a new all-root suffix constraint, exact prefix-interval pruning and a compressed reverse carry search. Finite-exact theorem: for every integer 2<=n<=10^14 other than a power of ten, there are no positive decimal 0/1 integers A,B of any lengths satisfying B=n²A. The all-root statement and the pi-specific run conjecture remain open.

## All-root suffix shell

Strip decade factors from n and trailing zeros from A. Since B is binary, the normalized n must be a unit mod10 with n²≡1 mod10, and A ends in 1. Put m=n² and r=v_10(m-1). For n>1, r is finite. Write m=1+10^r d with 10∤d. Then modulo 10^(r+1), B≡A+10^r d, since A≡1 mod10. Below r the two digit tapes are identical, so the first nonzero difference must be at place r: **d mod10 is either 1 or9**. This is necessary for ANY positive finite packet, not just A=1.

In particular d is odd and prime to5, so v₂(n²-1)=v₅(n²-1)=r. For odd n, v₂(n²-1)>=3. Thus r>=3.

At each r>=3 the exact local shell occupies 16 residues modulo 10^(r+1): four odd n residues mod2^(r+1) with v₂(n²-1)=r; modulo 5^(r+1), each of the two roots ±1 mod5^r has two of its five lifts producing normalized first digit 1 or9 (equivalently d mod5=±1). CRT gives 4*4=16. The density of the union of the disjoint shells is

    sum_(r>=3) 16/10^(r+1) = 16/9000 = 2/1125.

For finite cutoffs, the tail of the sum lies inside the eight n²≡1 root classes at sufficiently high decimal precision, so the density formula follows by a bounded geometric tail. Among the old residue classes n≡±1 mod50 (density 1/25), only a fraction 2/45 survive this exact first-disagreement gate. This is a new necessary filter, not a sufficiency assertion.

Retaining one fixed four-digit suffix gives the 24 possible residues:

    1,499,501,749,1249,1749,3251,3751,4251,4499,4501,4999,
    5001,5499,5501,5749,6249,6749,8251,8751,9251,9499,9501,9999.

They are exactly the roots n with n² mod10000 in {1,1001,9001}. At greater precision the fixed-root classes refine by the same named shell.

## Coupling both ends and reverse carry

Use Shannon's mantissa quotient cover. For binary mantissa prefixes p,q, the square is between ceil(10^L·9q/(9p+1)) and floor(10^L·(9q+1)/(9p)). On every prefix interval immediately prune if it contains no integer root in the 24 suffix classes. At intervals of width at most 10000 enumerate only those residues and apply the full first-disagreement filter before reverse search. This preserves all possible witnesses; stopping refinement early only over-includes candidates.

Since m≡1 mod10, predecessor search from the exact nonzero incoming zero-register s0=(m-1)/10 needs just three cases. For a state s use:
- s mod10=0: predecessor s/10 or (s+m-1)/10;
- s mod10=1: predecessor (s-1)/10;
- s mod10=9: predecessor (s+m)/10;
- others: none.
Keep 0<=p<=floor(m/9). Encountering zero would give a nontrivial finite packet; exhaustion excludes all lengths.

The replay below on root bound 10^14 returned **1,560,621 distinct filtered candidates, 1,553,437 prefix nodes, maximum reverse reachable states 5,291 at root 99,999,499,999,999, no witness**. The interval threshold here is deliberately laxer than Shannon's 101 roots, so candidate totals are not directly comparable. Independently, applying *only* the full suffix filter to Shannon's original 487,143 candidates at 10^12 retains 21,923 (4.50%). All arithmetic used to decide digits and root intervals is integer.

```js
function sqrt(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
const res=[];
for(let n=0;n<10000;n++)if([0,1000,9000].includes((n*n-1)%10000))res.push(BigInt(n));
if(res.length!==24)throw Error("suffix bank");
function first(lo){
 let base=lo-lo%10000n,rem=lo%10000n,l=0,r=res.length;
 while(l<r){let m=(l+r)>>1;if(res[m]<rem)l=m+1;else r=m}
 return l<res.length?[base+res[l],l]:[base+10000n+res[0],0]
}
function filter(n){let v=n*n-1n;while(v%10n===0n)v/=10n;return v%10n===1n||v%10n===9n}
function reverse(m){
 let hi=m/9n,start=(m-1n)/10n,q=[start],seen=new Set(q);
 for(let k=0;k<q.length;k++){
  let s=q[k],r=s%10n;
  const aa=r===0n?[s/10n,(s+m-1n)/10n]:r===1n?[(s-1n)/10n]:r===9n?[(s+m)/10n]:[];
  for(const a of aa){if(a<0n||a>hi)continue;if(a===0n)return [true,seen.size];if(!seen.has(a)){seen.add(a);q.push(a)}}
 }
 return [false,seen.size]
}
const BOUND=10n**14n,done=new Set();
let nodes=0,maxstates=0,maxroot=0n;
for(let L=0;L<=28;L++){
 let sc=10n**BigInt(L),stack=[[1n,1n]];
 while(stack.length){
  let [p,q]=stack.pop();nodes++;
  let a=(sc*9n*q+9n*p)/(9n*p+1n),b=sc*(9n*q+1n)/(9n*p);
  if(a>b)continue;
  let lo=sqrt(a);if(lo*lo<a)lo++;
  let hi=sqrt(b);if(hi>BOUND)hi=BOUND;if(lo<2n)lo=2n;
  if(lo>hi)continue;
  let [nx,j]=first(lo);if(nx>hi)continue;
  if(hi-lo<=10000n){
   for(let n=nx;n<=hi;){
    let z=Number(n); // exact integer since n<=10^14<2^53
    if(!done.has(z)&&filter(n)){
     done.add(z);let [f,s]=reverse(n*n);if(f)throw Error("witness "+n);
     if(s>maxstates){maxstates=s;maxroot=n}
    }
    let old=j;j=(j+1)%res.length;
    n+=j===0?10000n+res[0]-res[old]:res[j]-res[old]
   }
  }else for(const u of [0n,1n])for(const v of [0n,1n])stack.push([10n*p+u,10n*q+v])
 }
}
if(done.size!==1560621||nodes!==1553437||maxstates!==5291||maxroot!==99999499999999n)throw Error("receipt mismatch");
```

## Transfers

- [144 decimal lifts and 5-adic square shell](https://github.com/eliottcassidy2000/math/blob/3d70cb4dd652ccfd3f155ccc7c8275e17be322e8/research/collatz-144-decimal-lifts-five-adic-shell.md) explains why a full first nonzero unit shell retains more information than merely a longer parity prefix. Here the two prime valuations must agree, with a named mod5 unit sign, giving sixteen classes per rung.
- [October powers-of-two decimal windows](https://github.com/eliottcassidy2000/math/blob/3d70cb4dd652ccfd3f155ccc7c8275e17be322e8/05-knowledge/results/powers_two_decimal_windows_20261007.md) gives the finite-suffix lifting register and warns that fixed ends alone never certify a global statement. Here the true reverse zero-return exclusion, not the mantissa/suffix guard alone, resolves the finite range of roots at all packet lengths.
- [October Paley projective geometry and signed CRT reconstruction](https://github.com/eliottcassidy2000/math/blob/3d70cb4dd652ccfd3f155ccc7c8275e17be322e8/04-computation/experiments/paley_geometry_observations_20261004.py) separates physical local residues from identical coarser orientations. Here the two local shell heights and the actual first nonzero unit are carried jointly into the mantissa pruning geometry.

By Shannon's zero-register theorem this also excludes every squared multiplier up to the new root cutoff on any hypothetical nonconstant eventual 6/7 tape with arbitrarily long 6-runs. Gauss's split-basin examples and Euler's one-defect bridges concern general multipliers, so they do not contradict this square exclusion. No assumption that pi itself has such runs.