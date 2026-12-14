# A finite prime prefix certifies a terminal toll for every later wall

2026-12-14. Effectivizes [Hadamard's terminal-band result](https://github.com/eliottcassidy2000/math/blob/4e047362f90036806e000a3fa88504d27cde4519/research/gilbreath_fixed_terminal_band_all_path_budgets_diverge_20261214.md) in a new way: **one fixed prefix can certify a concrete budget bound for all later endpoints**, even when the terminal endpoint is arbitrarily far past the prefix. For example, after 65,536 half-gaps, every path to one of the newest 32 top gaps skips at least **406 odd siblings** on its full trip to the wall. No heights above one are read. This is an all-later bound from a bounded test, not a census of those later endpoints.

## Statement

Let b_i=(p_i−1)/2 mod 2 for the odd primes starting at p_0=3. Let P and M be powers of two and take the first 2PM prime labels. For each phase a in [0,P−1], form its length-2M subseries b_(a+Pt), 0≤t<2M. In each phase read every length-M window backwards and take the weight of its binary Pascal transform. Let W(P,M) be the minimum of these weights over phases and windows.

For **any** n≥2PM, any path backward from the wall at interval [0,n−1] with at most r≤P−1 right-end removals and H odd skipped siblings satisfies

    H+r+1 ≥ W(P,M).

The same bound therefore holds for the full integer sibling toll. Neither the prefix data nor the right-hand side depends on n. In particular for an origin among the most recent r+1 gaps, at least W(P,M)−r−1 parity units must be paid. Negative lower bounds may of course be replaced by zero. An extra parity rounding at a specified endpoint is possible via [Euler's parity identity](https://github.com/eliottcassidy2000/abstract-structures/blob/e1767178b275cc4d9c3dcb62ac113a54f4539619/cards/marked-ray-escape/gilbreath-fixed-origin-parity-toll.md).

## Step 1: a single prime phase, not a bundle of all phases

Use the reversed Pascal word c=\mathcal{P}(b_n,...,b_0) as in Hadamard. On a left-end removal from [l,v], the skipped parity is Delta^e c at k=v−l, where e=n−v and Delta=1+S. A right-end removal increases e, and every removal decreases k by one. Mark indices of right-end removals and odd left-end skips; there are at most r+H marked indices.

Consider the subsampled coefficients d_u=c_(Pu) for 0≤u≤floor(n/P). For u≥1, if the **half-open** index window [Pu,Pu+P) is unmarked, then every removal there is left, e is fixed in [1,P], and each skipped parity is zero. Since Delta^P=1+S^P,

    c_(Pu)+c_(Pu+P) = (Delta^(P−e) Delta^e c)_(Pu) = 0.

All needed skip indices are in that half-open window, never at its right endpoint. The windows are disjoint, so d has at most r+H+1 changes, allowing one free change at u=0 where the skip path does not supply the entire window. This count is additive, not twice the number of exceptional indices.

Write n=a+P m_0, 0≤a<P. By Lucas at a read index Pk, only coefficient columns of c whose low bits are entirely zero can contribute. Thus, for k=m_0−t≥1,

    b_(a+Pt) = XOR_u binom(k,u) d_u
             = XOR_u binom(k−1,u) (d_u XOR d_(u+1)),

with the second sum over 0≤u<k, by Pascal's identity. For t=0,...,2M−1 the condition k≥1 holds. These first 2M forward labels in one phase are therefore the XOR of at most r+H+1 moving Lucas columns evaluated at m_0−t−1. We did not multiply the number of columns by P or require independent models in each phase.

## Step 2: a full dyadic subwindow cannot hide in a borrow

Write m_0−1 modulo 2M as z∈[0,2M−1]. As t increases over 2M positions, the low read addresses decrease through all residues and wrap at most once; the high part is constant on either side of this single borrow. One aligned low half ([0,M−1] or [M,2M−1]) is entirely on one side. In fact if z≥M−1 use the lower half before wrap; otherwise use the upper half after wrap. This aligned half is a length-M contiguous window of the original forward labels in phase a, read in reverse address order.

On that half all read bits except the lowest log2 M bits are constant. Every moving Lucas column restricts either to zero, or to **one** column of the length-M lower Pascal matrix on those lowest bits. So the backwards window's Pascal transform has weight no more than the number of moving columns (the Pascal matrix is involutory over F2). This gives W(P,M)≤H+r+1.

This proof uses the same selected phase from the target endpoint through the finite-window inversion; no statistical assumption about the primes or the two edges is used.

## Actual finite certificates with infinite validity

| P | M | first certified n | W | terminal width P: uniform lower toll W−P |
|---:|---:|---:|---:|---:|
| 1 | 256 | 512 | 103 | 102 |
| 2 | 256 | 1024 | 102 | 100 |
| 4 | 512 | 4096 | 220 | 216 |
| 8 | 512 | 8192 | 218 | 210 |
| 16 | 1024 | 32768 | 449 | 433 |
| 32 | 1024 | 65536 | 438 | 406 |
| 64 | 1024 | 131072 | 445 | 381 |
| 128 | 512 | 131072 | 211 | 83 |

The entries test only the given bounded prefix, but the theorem applies to every n at or beyond the table's index. In particular in the width-32 case no terminal gap of height at most 406 can supply a positive late wall value through that route. The growing-height and middle-origin problem remains.

Minimal standalone replay in JavaScript:

~~~js
const limit=4000000, sieve=new Uint8Array(limit>>1), bits=[];
for(let p=3;p*p<limit;p+=2)
  if(!sieve[p>>1]) for(let j=p*p;j<limit;j+=2*p)sieve[j>>1]=1;
for(let p=3;p<limit;p+=2)if(!sieve[p>>1])bits.push((p>>1)&1);
const pc=new Uint8Array(1<<16);
for(let i=1;i<pc.length;i++) pc[i]=pc[i>>1]+(i&1);
function wt(x){let n=0;while(x){n+=pc[Number(x&65535n)];x>>=16n;}return n;}
for(const [P,M] of [[1,256],[2,256],[4,512],[8,512],[16,1024],
                     [32,1024],[64,1024],[128,512]]){
  const mask=(1n<<BigInt(M))-1n;
  if(bits.length<2*P*M)throw new Error("short sieve");
  let W=M;
  for(let a=0;a<P;a++){
    let c=0n;
    for(let t=0;t<2*M;t++){
      c=((c<<1n)|BigInt(bits[a+P*t]))&mask;
      for(let s=1;s<M;s*=2)c=(c^(c<<BigInt(s)))&mask;
      if(t>=M-1)W=Math.min(W,wt(c));
    }
  }
  console.log({P,M,N:2*P*M,W,toll:W-P});
}
~~~

Appending one bit changes the reversed Pascal word by c'_0=new_bit and c'_j=c'_(j−1) xor c_(j−1); the doubling loop is its prefix-XOR implementation.

Archive draws: [the Gaussian content-curved Farey chart](https://github.com/eliottcassidy2000/math/blob/a56b4584abf06d28cf1f9f8fe1723b1ab1a31705/01-canon/theorems/THM-3336-primitive-gaussian-multiplication-content-curved-farey-triangulation.md) keeps one comparison section instead of resampling it; [the six-state return](https://github.com/eliottcassidy2000/math/blob/a56b4584abf06d28cf1f9f8fe1723b1ab1a31705/05-knowledge/results/cycle_opening_six_return_20261112/dynamics/PROOF.md) separates an exact state read from the sign forgotten by a projective return; [the Stern inverse orbit](https://github.com/eliottcassidy2000/math/blob/a56b4584abf06d28cf1f9f8fe1723b1ab1a31705/01-canon/theorems/THM-4076-stern-inverse-orbit-mod8-and-apex-degree-congruence.md) suggested using the inverse low-bit chart as a necessary gate, not claiming completeness at the next scale.
