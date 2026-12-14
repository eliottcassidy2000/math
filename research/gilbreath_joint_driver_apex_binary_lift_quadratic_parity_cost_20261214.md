# Joint changing drivers: an odd-depth penalty for lifting apex bits

The [joint register](https://github.com/eliottcassidy2000/math/blob/f08b59771726d2f2191647195b3e0834bfbe4e74/research/gilbreath_changing_driver_joint_register_and_actual_prime_phantoms_20261214.md) shows why separate driver marginals can invent apices. Here is an exact observability test when the driver itself varies, complementary to [fixed-driver interval transport](https://github.com/eliottcassidy2000/abstract-structures/blob/36d314c0cdb1fe2f1577bc0deb21de7f3b9fde10/cards/marked-ray-escape/gilbreath-shared-driver-residue-interval.md) and [large-branch Pascal boundary reads](https://github.com/eliottcassidy2000/abstract-structures/blob/add92462c27d1df9339e8e7b5a231a756aa9f797/cards/marked-ray-escape/gilbreath-programmable-driver-pascal-observability.md). The experiment observes **only terminal apices** as residues, with the sign words of the probes known. Observing whole modular comparison rows is a stronger problem.

## All strict comparisons can be kept physically legal

Use d≥2 folds and the dyadic reference driver b of length d, with b_i=K·2^(d−1−i). For a specified left seed x, the fold is h_(i+1)=|h_i−b_i|. Choose one probe x=Kt+K/2 in every dyadic chamber, 0≤t<2^d and K even. By reflection about the first threshold the chambers are the intervals between successive multiples of K, so each word occurs. For each fixed comparison word the apex is a known signed multiple of x plus Σq_i b_i. The coefficients q_i are independently ±1 across the probe family: if the successive comparison signs are ε_i, then q_i=−Π_(j≥i)ε_j, a bijection from comparison words to coefficient vectors.

Fix an even modulus M and choose K>dM. Replace the reference driver by
```
 b_i+(M/2)η_i,  η in E={binary η: sum η_i is even}.
```
Every nominal comparison on a probe is at distance at least K/2 from a tie, by the half-grid residue. The pointwise perturbation in any comparison is at most dM/2, because absolute value is 1-Lipschitz. So all comparison words survive strictly for all candidates. Every perturbed driver can be realized by a positive integer right tape by programmable append (choose each new top entry to be the next desired apex plus the current edge sum). These are actual integer fold diagrams, not hypothetical combinations of signs. The diagrams need not arise on primes.

## Coarse precision and the binary carry

For the linear measurement model with all signed rows, the entire coarse mod-M matrix cannot distinguish a driver difference precisely when twice each coordinate is zero modulo M and the sum of coordinates is zero: subtract a single-sign flip from the all-plus row. Conversely these equations imply every signed sum is zero. For even M, E above gives exactly this kernel over the driver residues; for odd M the kernel is trivial. The physical family realizes the entire even kernel.

Write m for the negative-coordinate mask of a probe. Subtract its reference apex, divide by M and read mod 2; this is exactly the additional bit furnished by measuring that apex modulo 2M. The bit is
```
 Q(η)+m·η,     Q(η)=wt(η)/2 (mod 2),  η∈E.
```
On E, Q is also Σ_(i<j)η_iη_j. Its polar form is the ordinary dot product restricted to E: x·y because both coordinate sums vanish.

## Exact extra read counts, even for adaptive choice

The sharp number of extra apex bits on the certified 2^(d−1)-candidate family is **d−1 at even d, d at odd d**.

- Odd d: the dot product restricted to E is nondegenerate. Every first possible query Q+m·η is unbalanced. Indeed the squared Walsh sum over E is |E|: expand about a displacement v, and the inner sum over η is zero unless v is in the radical, which consists of zero. Thus a first reply leaves more than half the candidates in one branch. Even an adaptive algorithm with only d−1 queries has at most d−2 further bits on that branch, which cannot distinguish all its candidates. Conversely use the zero mask and d−1 single-coordinate masks; their differences recover d−1 coordinates, and even parity gives the last.
- Even d: the radical is the all-ones vector v. Choose a first mask m so that d/2 + m·v = 1 mod 2. For the remaining d−2 queries use m+(e_0+e_i), for i=1,…,d−2. Differences from the first recover η_0+η_i and leave exactly the ambiguity v. The first bit distinguishes η and η+v because v is radical and Q(v)+m·v=1. The information lower bound d−1 applies since |E|=2^(d−1).

So all coarse apex readings can preserve the same missing binary space in either parity, but odd d needs a redundant extra *measurement* because the carry cannot divide that space in half. This is a constrained readout phenomenon, not an entropy deficit, a constraint on actual prime continuations, or a proof about the Gilbreath wall.

## Exact replay

The check below uses actual fold probes, not only abstract signed vectors, at d=2…9 and M in {2,4,6,10}.

~~~js
function pop(x){let r=0;for(;x;x&=x-1)r++;return r;}
function examine(d,M){
 const N=1<<d, K=2*(d*M+2), b=Array.from({length:d},(_,i)=>K*2**(d-1-i));
 const probes=new Map();
 for(let t=0;t<N;t++){
  const x=K*t+K/2,e=[];let f=x;
  for(const y of b){e.push(Math.sign(f-y));f=Math.abs(f-y);}
  let mask=0,s=1;for(let i=d-1;i>=0;i--){s*=e[i];if(s===1)mask|=1<<i;}
  if(probes.has(mask))throw Error("missing physical branch");
  probes.set(mask,[x,e,f]);
 }
 const L=d%2===0 ? (d/2+1)%2:0;
 const qs=d%2===0?[L,...Array.from({length:d-2},(_,i)=>L^1^(1<<(i+1)))]:[0,...Array.from({length:d-1},(_,i)=>1<<i)];
 const outputs=new Set,counts=new Int32Array(N);
 for(let a=0;a<N;a++){
  const w=pop(a);if(w%2)continue;let answer=0;
  for(const [m,[x,e,F]] of probes){
   let f=x;for(let i=0;i<d;i++){const u=f-b[i]-(a>>i&1)*M/2;if(Math.sign(u)!==e[i])throw Error("lost physical branch");f=Math.abs(u);}
   if((f-F)%M!==0)throw Error("coarse residue changed");
   const v=((f-F)/M%2+2)%2;
   if(v!==((w/2-pop(a&m))%2+2)%2)throw Error("carry formula");
   counts[m]+=v;if(qs.includes(m))answer|=v<<qs.indexOf(m);
  }
  outputs.add(answer);
 }
 if(outputs.size!==N/2)throw Error("insufficient readings");
 if(d%2===1&&counts.some(x=>Math.abs(2*x-N/2)!==2**((d-1)/2)))throw Error("first split should be unbalanced");
}
for(let d=2;d<=9;d++)for(const M of [2,4,6,10])examine(d,M);
~~~
