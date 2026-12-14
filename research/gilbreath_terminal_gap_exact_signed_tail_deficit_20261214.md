# The maximal next-gap plateau is equivalent to a right-edge tail inequality

[Hadamard's backward component radius](https://github.com/eliottcassidy2000/math/blob/cb336fdd1e838a0e01c43aac4d0c989e0537c12b/research/gilbreath_one_pass_exact_unit_height_radius_20261214.md) measures the safe component over actual even trial gaps. On the first 12,000 prime prefixes that component is not merely large enough: it is as large as the unbounded affine branch allows. There is an exact formula for the overrun, and any failure of the maximal plateau has a simple, explicit trial gap.

## A fold lemma for arbitrary nonnegative drivers

Let a_0,...,a_(m−1) be nonnegative integers and G(x) the result of successively applying z↦|z−a_i|. Write
\[
S=\sum_i a_i,\qquad E=\max\!\left(0,\max_i(a_i-\sum_{j>i}a_j)\right).
\]
Then on all integers 0<=x<=S the image is **exactly** the integers in [0,E]. More generally for every integer T>=0 the image of [0,S+T] is the integer interval [0,max(E,T)].

To prove the upper bound, let K>=E. Each driver is at most K plus the sum of later drivers. Starting with the desired output interval [0,K], pull it back one fold at a time. If a<=U the full nonnegative preimage of [0,U] under z↦|z−a| is [0,U+a]. The budget condition applies at each step, so [0,S+K] all land in [0,K]. For sharpness, x=S yields 0 since every fold can subtract its driver. If E>0 is achieved at index i, set x to the sum of the drivers *before* i. Each earlier fold subtracts, reaching zero just before i; that fold yields a_i, and all later folds subtract because a_i exceeds their sum. The output is exactly the deficit E. Adjacent input integers have outputs equal or adjacent, so all intermediate values occur. Finally x=S+T yields T and the upper bound with K=max(E,T) is exact. The empty driver vector has S=E=0.

This is the ordered completeness condition familiar from prefix-sum coin bounds, applied in reverse chronological order. It is not a statement about densities of primes.

## Exact maximal plateau at a supplied wall equal to 1

In the right-edge prime construction the old last driver is the previous odd wall w. All earlier drivers are even; divide them by two to obtain the a_i above. An even trial gap 2x has apex |2G(x)−w|. When w=1, put B_max=2(S+1). Then
\[
\big(\text{all even trial gaps from 0 through }B_{\max}\text{ give apex }1\big)
\quad\Longleftrightarrow\quad E\le1.
\]
If this holds, B_max is the **exact** maximum even unit-height cap: B_max+2 yields apex 3 on the affine branch. If it fails, twice the sum of the earlier drivers before a maximizer of E is an explicit bad trial gap, no bigger than 2S. One need not run the entire backward component algorithm to tell whether its maximum possible answer is attained.

Even when w is any positive odd value, the complete image for even gaps up to 2(S+T) is obtained by taking |2y−w| for integers 0<=y<=max(E,T). It is an interval on the odd lattice, with the endpoints and the nearest-to-w/2 value determining its numerical minimum and maximum. For smaller caps a prefix-only component algorithm remains relevant.

## Evidence, and a barrier to induction

Stream the consecutive prime tape through depth 12,000. At every marked prefix the old wall is 1, each even driver is at most 2 plus the sum of the even drivers below it, and the actual next gap is at most B_max. The last trial endpoint in this scan is prime 128203. Even at a record gap of 72, the maximal plateau reaches 3454; after depth 100 the smallest cap in the scan is 100. This is a finite theorem about the replay, not an asymptotic gap estimate.

The tail inequality is **not** a consequence of previous wall heights being 1, or even of appending a nonrecord gap to a prefix with the maximal plateau. The positive gap tape (1,2,4,8,2) has every earlier wall and its current wall equal to 1. Its right edge ends up (2,6,2,0,1); on half scale the drivers (1,3,1,0) have S=5 and E=2. The exact losing trial gap from the formula is 2, below the earlier record 8, yielding apex 3. The tape does not give consecutive primes (a composite label already occurs). Hence a proof needs an arithmetic restriction controlling the tail deficits or the location of the actual gap inside the safe component. It cannot induct only on wall height and whether gaps set a record.

## A sparse certificate with uncertain driver heights

The contemporaneous fixed-height envelope proofs by [Riemann](https://github.com/eliottcassidy2000/math/blob/f9709104ff4ac250a0115092011b2add5dc82baf/research/gilbreath_terminal_fold_exact_suffix_mass_envelope_20261214.md) and [Hadamard](https://github.com/eliottcassidy2000/math/blob/a4908fdaa3a70ea905474865d663562e81a4ce16/research/gilbreath_exact_suffix_budget_full_height_one_basin_20261214.md) suggest allowing only partial knowledge of the right edge. Suppose independently a_i lies in the integer interval [l_i,u_i]. Put S_min=sum l_i and E_max=max(0,max_i(u_i−sum_{j>i}l_j)). For any trial cap B>=S_min, the image over the whole driver box and all x<=B is **exactly**
\[
[0,\max(E_{\max},B-S_{\min})]\cap\mathbb Z.
\]
Every assignment satisfies the upper bound by the fixed-driver theorem (a smaller input bound can only shrink the image). Set all drivers to their lower endpoints to realize 0 and B−S_min. For the largest deficit set the maximizing driver to u_i and all others to l_j, then launch at the sum of the lower endpoints before i, which is at most B. This realizes E_max. The discrete box of driver and trial values is connected, and changing any one coordinate by one changes the output by at most one, so no integer in the image is missed.

There is also an exact solver for **any** cap, even below S_min. Maintain [L,U] for the current possible integer arrivals. Under a driver in [l,u] the next interval is
\[
[\max(0,l-U,L-u),\ \max(U-l,u-L)].
\]
All integers in it occur, by the same grid connectivity and the independence of the next driver. This solver handles coarse information about heights, whereas the mod-H chart solvers condition on one fixed vector of heights and vary the input congruence. One should not treat an actual prime family as the whole driver box; the envelope is a sufficient certificate valid for all completions in the box.

### Spend exact reads only on positive drivers that exceed the current budget

An earlier maximum gap provides a known bound M for all half-driver heights. Supply only their three colors: zero, positive odd, positive even. Scan the fixed driver positions backward with K=1. A zero costs no magnitude read. For the other colors use the largest admissible value <=M as upper bound, and 1 or 2 as the lower bound. If the upper bound is at most K, keep just the coarse range and add its lower bound to K. Otherwise read the exact magnitude. It must be at most K to continue this certificate, and if it is, add it to K. This proves the robust tail inequality from the box and certifies every trial full gap through 2K.

As long as the scan succeeds, it uses **at most M−1 exact magnitude reads** beyond the three colors: every such read is positive and increases K by at least one, and no further reads are needed once K>=M. This is not an algorithm for learning the coarse colors for free. In the 12,000 actual prefixes each certificate succeeds for the actual next gap. Maximum exact magnitude reads at one prefix: **34**. Total: 355,944 of 71,994,000 available driver magnitudes. In comparison, retaining only parity and using the same strategy without a zero flag needs at most 110 at any one of those prefixes and 723,245 in total; exact zeros may consume reads without increasing the budget. As elsewhere, first-gap anchoring, a synthetic consecutive-integer tape, or a prime tape with earlier skips is not an all-depth proof.

The following reproduces the ternary counts and compares the two-endpoint box solver with 2,925 exact exhaustive box cases.

~~~js
function box(L,U,B){
 let lo=0,hi=B;
 for(let i=0;i<L.length;i++){
  const x=Math.max(0,L[i]-hi,lo-U[i]);
  hi=Math.max(hi-L[i],U[i]-lo);
  lo=x;
 }
 return [lo,hi];
}
let checks=0;
for(let a=0;a<=4;a++)for(let b=a;b<=4;b++)for(let c=0;c<=4;c++)for(let d=c;d<=4;d++)for(let B=0;B<=12;B++){
 let X=[];for(let x=0;x<=B;x++)for(let u=a;u<=b;u++)for(let v=c;v<=d;v++)X.push(Math.abs(Math.abs(x-u)-v));
 let [lo,hi]=box([a,c],[b,d],B);
 if(lo!==Math.min(...X)||hi!==Math.max(...X)||new Set(X).size!==hi-lo+1)throw Error('box');
 if(B>=a+c&&hi!==Math.max(0,b-c,d,B-a-c))throw Error('long');
 checks++;
}
function sparse(N){
 let S=new Uint8Array(500000),P=[];for(let x=2;P.length<N+2;x++)if(!S[x]){P.push(x);for(let y=x*x;y<S.length;y+=x)S[y]=1;}
 let D=[1],cap=0,safe=0,fail=[],sum=0,max=0,nMark=0,ent=0;
 for(let n=1;n<=N;n++){
  let x=P[n+1]-P[n],K=1,c=0,spikes=0;
  for(let j=D.length-2;j>=0;j--){
   const a=D[j]/2, par=a&1, u=a===0?0:cap-((cap-par)&1), low=a===0?0:par||2;
   if(u>K){c++;if(a>K)spikes++;K+=a;}else K+=low;
  }
  if(!spikes&&x<=2*K)safe++;else if(fail.length<20)fail.push([n,x,2*K,spikes]);
  sum+=c;max=Math.max(max,c);ent+=D.length-1;
  if(c===0)nMark++;
  const E=[x];for(const d of D)E.push(Math.abs(E.at(-1)-d));D=E;cap=Math.max(cap,x/2);
 }
 return {N,safe,fail,sum,max,ent,nMark};
}
console.log(checks,sparse(12000));
~~~

## Replay

The given code reproduces the prime scan and finds the displayed obstruction among small positive tapes. Its replay is independent of the backward component recursion.

~~~js
function seed(N){
const S=new Uint8Array(500000),p=[];
for(let x=2;p.length<N+2;x++)if(!S[x]){
 p.push(x);for(let y=x*x;y<S.length;y+=x)S[y]=1;
}
let D=[1],min=Infinity,records=[],fails=[],gain=[0,0,0];
for(let n=1;n<=N;n++){
 const x=p[n+1]-p[n];let cap=2,bad=-1;
 for(let j=D.length-2;j>=0;j--){if(D[j]>cap)bad=j;cap+=D[j];}
 if(bad>=0||D.at(-1)!==1||x>cap)fails.push([n,bad,x,cap,D.at(-1)]);
 if(n>100)min=Math.min(min,cap);
 if(x>(records.at(-1)?.[0]??0))records.push([x,cap,n]);
 if(x>=cap-2&&n>3)gain[0]++;
 const E=[x];for(const d of D)E.push(Math.abs(E.at(-1)-d));D=E;
}return {N,last:p.at(-1),min,records,fails,gain};
}
function witness(){
 let q=[{g:[1,2],D:[2,1]}];
 function check(D){let c=2;for(let j=D.length-2;j>=0;j--){if(D[j]>c)return false;c+=D[j];}return true;}
 const F=(x,D)=>[x,...[]].concat(D.reduce((u,d)=>{u.push(Math.abs((u.at(-1)??x)-d));return u;},[]));
 for(let n=2;n<=8;n++){const next=[];
  for(const {g,D} of q)for(let x=2;x<=12;x+=2){
   const z=F(x,D);if(z.at(-1)!==1)continue;
   if(!check(z)&&x<=Math.max(...g))return {g:[...g,x],D:z};
   if(check(z))next.push({g:[...g,x],D:z});
  }q=next;
 }
}
console.log(witness()); console.log(seed(12000));
~~~
