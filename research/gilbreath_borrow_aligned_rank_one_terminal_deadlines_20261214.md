# Align the borrow: one rank per bad step in the prime terminal certificate

2026-12-14. [Erdős's early-prime rank witness](https://github.com/eliottcassidy2000/math/blob/5e30cdd44dc55ec48f33007aaf59f71fa6f738ff/research/gilbreath_terminal_band_prime_label_rank_permanent_deadlines_20261214.md) reads low and high bits on separate axes. [Gauss's cut-after-the-bad-step improvement](https://github.com/eliottcassidy2000/math/blob/2aaf26a8c28837f5a23e24a334abf26d522dafd0/research/gilbreath_terminal_rank_cut_after_bad_step_20261214.md) prices one truncated periodic template per bad index, at rank at most four each. We align the row before taking rank. The bound becomes r+H+P (one rank per bad step, plus one shared P-column allowance). On the first 1,048,576 odd-prime labels this proves that at *every* endpoint n>=1,048,831, a path to any of the newest 256 gaps pays at least **509 odd siblings**. This addresses a wider band than the separate [one-phase certificate](gilbreath_terminal_finite_prefix_uniform_budget_certificate_20261214.md), at a later deadline.

## 1. The rectangle is sampled with the same carry for every column

Let b_i be the odd-prime residue bit and c the reverse Pascal transform at endpoint n. For dyadic B>=P, use early indices i<B A with A>=2 and assume n>=BA−1+P. For each candidate z in 0,...,B−1 form the (A−1) by B matrix

    M_z[x,y] = b_(B(x−1[y>z])+y),   1<=x<A, 0<=y<B.

Use only the one z=(n−P) mod B in the proof, and test all B candidates at the early prime prefix to make the result independent of n. Write n−P=BQ+z. For the indicated index i and k=n−i the address now satisfies

    k−P=B(Q−x)+t(y),  t(y)=(z−y) mod B.

Thus its high part Q−x is the same for **both** low-side readings. The off-by-one change in the borrow columns is a row alignment before taking rank, not an average over two independent phases.

## 2. One rank per discontinuity after charging a common narrow strip

If a path has r right deletions and at most H odd skipped siblings, put K=r+H and take dyadic P>=r+1. As in Gauss's proof, cut the reversed Pascal word *after* each bad step. There are at most K truncated P-periodic prefixes in the difference of adjacent templates, plus a global periodic tail and one possible correction at address zero. The global periodic part vanishes in all the inverse reads k>=P; the correction at zero has rank at most one.

Consider a single template with cutoff T=Pq+u. Its inverse value has the [prefix formula of Erdős](https://github.com/eliottcassidy2000/math/blob/5e30cdd44dc55ec48f33007aaf59f71fa6f738ff/research/gilbreath_terminal_band_prime_label_rank_permanent_deadlines_20261214.md):

    A(k mod P) binom(floor((k−P)/P),q)
      + C(k mod P) binom(floor((k−P)/P),q−1)  mod 2,

with C(0)=0 (it sums the template over low submasks strictly above the cutoff remainder u). A term of negative index is zero. Put s=B/P, a power of two. The upper argument in these binomial bits is s(Q−x)+floor(t(y)/P). Lucas separates its high and low bits. Usually q and q−1 have the same high address floor(q/s), so the two terms combine as one common row vector times one column vector. If the high addresses differ, necessarily q>0 and q is a multiple of s. Keep the q term as rank one. The q−1 term then has all its low address bits set, so it is supported only on columns with t(y)>=B−P. Also C(0)=0 excludes the column with t=B−P. The same **P−1 columns** contain every such exceptional term, regardless of cutoff. Therefore the sum of all template contributions has rank at most K+(P−1), not a separate rank surcharge at every cut. Including the initial correction gives

    rank(M_z) ≤ r+H+P.

This bound directly applies to parity toll. Integer toll is at least parity toll. The certificate W_B=min_z rank(M_z) therefore gives H+r≥W_B−P for every allowed endpoint; a fixed early rectangle of actual primes suffices.

## 3. Exact finite rank data and infinite scope

The prefix runs through p_(1,048,575)=16,290,073. Use A=B for each row of the table. All ranks are over F2.

| B | min over z | first z attaining min |
|---:|---:|---:|
|64|60|32|
|128|125|19|
|256|253|41|
|512|509|23|
|1024|1020|42|

At B=1024 and P=256, n>=1024²−1+256=1,048,831 and r<=255 give H>=1020−256−255=509. At the same B and P=128, n>=1,048,703 and r<=127 give H>=765. These exclude any starting height ≤H+1 from contributing an apex above one, using the corresponding lower toll H. They are simultaneous all-later certificates, not a computation of those later triangles. Neither controls arbitrary moving middle origins or all growing gap heights.

### Replay

For a given y the unshifted column is active on z∈[y,B), the previous-row column on z∈[0,y). Add the two vectors on those intervals to a segment tree. Traverse the tree with an F2 basis that only appends new pivots, then rolls back to the previous length at each return. The ranks at the B leaves are the exact sought ranks.

~~~js
const lim=16500000, sieve=new Uint8Array((lim>>1)+1), a=[];
for(let p=3;p*p<=lim;p+=2)if(!sieve[p>>1])
  for(let j=p*p;j<=lim;j+=2*p)sieve[j>>1]=1;
let end;
for(let p=3;p<=lim&&a.length<1048576;p+=2)if(!sieve[p>>1]){
  a.push((p>>1)&1);end=p;
}
if(a.length!==1048576||end!==16290073)throw Error("inventory");
for(const [B,want] of [[64,60],[128,125],[256,253],[512,509],[1024,1020]]){
  const U=Array(B).fill(0n),V=Array(B).fill(0n);
  const bit=Array.from({length:B-1},(_,i)=>1n<<BigInt(i));
  for(let x=1;x<B;x++)for(let y=0;y<B;y++){
    if(a[B*x+y])U[y]|=bit[x-1];
    if(a[B*(x-1)+y])V[y]|=bit[x-1];
  }
  const tree=Array.from({length:2*B},()=>[]);
  function add(l,r,v){
    for(l+=B,r+=B;l<r;l>>=1,r>>=1){
      if(l&1)tree[l++].push(v);
      if(r&1)tree[--r].push(v);
    }
  }
  for(let y=0;y<B;y++){add(0,y,V[y]);add(y,B,U[y]);}
  const bas=Array(B-1).fill(0n), stack=[], out=[];
  function visit(t){
    const old=stack.length;
    for(let v of tree[t])for(let j=B-2;j>=0&&v;j--)if(v&bit[j]){
      if(bas[j])v^=bas[j];
      else{bas[j]=v;stack.push(j);break;}
    }
    if(t>=B)out[t-B]=stack.length;
    else{visit(2*t);visit(2*t+1);}
    while(stack.length>old)bas[stack.pop()]=0n;
  }
  visit(1);
  const m=Math.min(...out);
  if(m!==want)throw Error("rank "+B+": "+m);
  console.log({B,min:m,z:out.indexOf(m)});
}
~~~

Archive draws: [the marked nine-chord prism](https://github.com/eliottcassidy2000/math/blob/2b5a849199f69e08b0706c37da5b46819f8e86b3/05-knowledge/results/nine_chord_prism_mod9_digit_cycles_square_sum_fold_20261208.md) distinguishes a fixed rung address from the moving labels, as the row alignment distinguishes the low phase from the moved row; [the Fibonacci covering radius](https://github.com/eliottcassidy2000/math/blob/2b5a849199f69e08b0706c37da5b46819f8e86b3/05-knowledge/results/rule30_free_transfer_uniform_fibonacci_covering_radius_20261211.md) motivates validating a whole family of possible shifts rather than one favorable alignment; [calibrated Smith phases](https://github.com/eliottcassidy2000/math/blob/2b5a849199f69e08b0706c37da5b46819f8e86b3/05-knowledge/results/three_mask_smith_calibrated_phase_identifiability_20261210.md) distinguish the addressed gauge from the actual surviving ambiguity, here a shared narrow column strip.


## Retarded-pulse refinement: replace the period allowance by the actual shift spread

[Shannon's one-pulse-per-mark theorem](https://github.com/eliottcassidy2000/math/blob/6c8ebf237ae8a564eba3c805cfd766a25e0e7af7/research/gilbreath_retarded_pascal_pulses_and_joint_prime_phase_tolls_20261214.md) appeared concurrently. It represents every early label as the XOR of at most r+H+1 Lucas columns, with read shifts n−e for 1≤e≤r+1, valid for i≤n−r−1. The row splice above combines with it directly and needs **no fixed P**. Instead use z=(n−1) mod B and write for the spliced index i:

    n−e−i = B(Q−x) + ((z−y) mod B) − (e−1).

Outside the same r-column strip ((z−y) mod B)<r, every pulse has the common high argument Q−x, and its Lucas test has rank one. The strip can add at most r to the rank of their XOR. Thus rank(M_z)≤H+2r+1, and for **every n≥1,048,576+r** the measured W_B=1020 gives H≥1019−2r (for r<B). This gives 1019 for the newest single gap, 519 for the newest 251 gaps, and 419 for the newest 301 gaps, on their respective indicated deadlines. This rank bound and Shannon's multi-phase support-union bounds are separate tests; use the stronger one for a given band and prefix.
