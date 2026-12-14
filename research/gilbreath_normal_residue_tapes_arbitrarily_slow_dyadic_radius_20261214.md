# Even near-perfect local residue statistics do not force right-edge mass

The [suffix-mass radius](https://github.com/eliottcassidy2000/math/blob/a4908fdaa3a70ea905474865d663562e81a4ce16/research/gilbreath_exact_suffix_budget_full_height_one_basin_20261214.md) and the [stronger binary tail census](https://github.com/eliottcassidy2000/math/blob/f9709104ff4ac250a0115092011b2add5dc82baf/research/gilbreath_terminal_fold_exact_suffix_mass_envelope_20261214.md) suggest proving a lower bound on the right-edge binary mass from prime residue mixing. This construction separates that target even from excellent prefix counts of every finite word. Contrast the [lag-sensitive odd-strip rigidity](https://github.com/eliottcassidy2000/math/blob/5a37701ef34ad2b1cb0561da6d2d2686359656d7/research/gilbreath_odd_strip_all_lag_correlation_and_simultaneous_minima_20261214.md), which imposes a different window constraint.

## Statement

Given any divergent positive functions f and h, there is an increasing positive integer tape starting with 2,3,5, whose later successive gaps are all 2 or 4, such that:

* every wall height is exactly 1;
* every fixed binary word of length d in the odd labels modulo 4, and also in the half-gap parities, has the expected number of occurrences in the first X labels up to O_d(f(X)); in particular one can use f(X)=log log X or any slower divergent error;
* at infinitely many dyadic prefix sizes X, the **exact** unit-gap radius is at most h(X).

The tape does not claim primality or anything about the residue patterns of actual consecutive primes. It shows that prefix word-count estimates and even a known height-one wall do not suffice to derive the prefix-specific mass lower bound.

## Proof

Encode the two odd residue classes by a_i in F2. Set a_0=1 for the residue of 3 and take a_1=0, so the first even gap is 2. Choose the later ordinary gaps by g_i=2 when b_i=a_i+a_(i−1)=1 and g_i=4 when b_i=0. Then 2,3,5 is the start and the odd labels have precisely the prescribed residues. After one difference the even interior consists only of 0 and 2, and the left wall is 1. That class is invariant under further differences.

Choose dyadic prefix sizes X_k, and fill the kth new block of labels by repetitions of a binary de Bruijn cycle of order k, with period q_k=2^k. Such a cycle exists by taking an Euler circuit in the overlap digraph: vertices are (k−1)-bit words and edges k-bit words, with indegree and outdegree two and connectivity by shifting in a prescribed word. Every length-d word for d≤k therefore has frequency 2^(−d) on a full period. Rotate the cycle so its final two labels differ, and make X_k and X_(k−1) large enough that the block length is a multiple of q_k. A fixed length-d word's prefix counting error is O_d(q_k+k) inside block k: one incomplete period plus O(d) per block seam and the fixed initial segments with order below d. By choosing X_(k−1) far out, f(X)≥q_k for all X≥X_(k−1). Half-gap parity words have the same bound because a pattern in adjacent XORs has exactly two label-word preimages. This proves the simultaneously good prefix counts.

At the kth block end, the reverse half-gap parity vector is periodic with period q_k on all entries from inside that block. Its Newton coefficients c_t=Δ^t b_rev(0) give the parities of the interior right edge, by Pascal expansion. In characteristic two Δ^q_k=I+E^q_k, so c_t=0 for q_k≤t up to the length of this periodic segment minus one. Only the first q_k and the at most X_(k−1) old/seam entries can contribute. The last gap was deliberately 2, so *all* even right-edge drivers are 0 or 2. The exact radius is 2(1+weight(c)): each 2 spends one two-unit step until it reaches {0,2}, and values beyond the radius stay on the increasing branch. Thus the radius is at most 2(1+q_k+X_(k−1)), a bound fixed before choosing X_k. Make X_k so large that h(X_k) exceeds it, while also preparing the next block's prefix-count bound. All choices are finite at each stage and the desired starting prefix is never changed.

This shows what stronger arithmetic input the suffix mass route needs: it must prevent long, coherent Pascal cancellations at particular locations and scales. Asymptotic local residue frequencies, no matter how small their prefix count error, cannot by themselves do that.

## Replay

For one construction with prefixes 16,64,512,8192 labels, the right-edge masses are 4,10,22,48, and the exact radii are 10,22,46,98. The code verifies the literal difference triangle, not just a sign model.

```js
function db(k){
 const out=[], mem=Array(2*k+1).fill(0);
 function rec(t,p){if(t>k){if(k%p===0)out.push(...mem.slice(1,p+1));return;}
 mem[t]=mem[t-p];rec(t+1,p);for(let b=mem[t-p]+1;b<2;b++){mem[t]=b;rec(t+1,t);}}
 rec(1,1); const n=out.length; const i=out.findIndex((v,j)=>v!==out[(j+1)%n]);return [...out.slice((i+2)%n),...out.slice(0,(i+2)%n)];
}
function sample(Ls){
 const a=[1,0,1,0];const data=[];
 for(let s=0;s<Ls.length;s++){
  const B=a.length,C=db(s+2),L=Ls[s];while(a.length<L)a.push(C[(a.length-B)%C.length]);
  const b=a.slice(1).map((v,i)=>v^a[i]), c=b.slice().reverse();for(let d=1;d<c.length;d*=2)for(let j=0;j<c.length;j++)if(j&d)c[j]^=c[j^d];
  let D=[1];for(const v of b){let r=[v?2:4];for(const d of D)r.push(Math.abs(r.at(-1)-d));if(r.at(-1)!==1)throw Error("wall");D=r;}
  const mass=c.reduce((u,v)=>u+v,0),S=D.slice(0,-1).reduce((u,v)=>u+v,0);
  if(mass>B+C.length||S!==2*mass||D[0]!==2)throw Error("budget");
  data.push({L,B,period:C.length,mass,radius:S+2});
 }return data;
}
if(sample([16,64,512,8192]).map(x=>x.radius).join()!=="10,22,46,98")throw Error("fixture");
```
