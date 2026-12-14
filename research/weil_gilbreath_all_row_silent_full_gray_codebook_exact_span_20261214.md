# A full Gray codebook invisible at every modular row has a sharp price

**Proved for a common positive integer right tail.** [The one-gap Gray codebook](https://github.com/eliottcassidy2000/math/blob/bda338e4ed6755e4df8da24f088103a999d24e19/research/ramanujan_gilbreath_one_gap_gray_path_sharp_driver_budget.md) fixes the starting seed residues, but need not keep later residues equal across the entire bank. Here require every row, including the final row, to look identical mod M across all chosen seeds. Row residues can change over time.

Fix M≥2, a starting class mod M with least positive representative a (1≤a≤M), and depth r≥1. Put N=2^r and K=M if M is even, 2M if M is odd. Among all banks realizing all N strict left-edge comparison words with the same successive residues mod M:

* the least seed diameter is K(N−1);
* the least possible largest seed is a+K(N−1);
* the least possible sum of the r right drivers is a+K(N−2)+K/2.

All three minima occur simultaneously. In particular at an odd modulus, requiring every row to be silent doubles the seed span. At an even modulus the span does not grow, but the cheapest driver budget can still grow.

## Lower bound: pull a tie back through a fixed prefix

Let F_0(x)=x, F_(i+1)(x)=|F_i(x)−b_i|. Every prescribed strict sign word occupies a real interval: on any fixed strict prefix the map to the current height is an affine isometry, and imposing another sign intersects the interval with a half-line. Choose one seed per word, and list the seeds in increasing order. Any two chosen seeds with different words have a first index i at which their words differ. All earlier signs agree at the two seeds and everywhere between them, so F_i is one affine isometry on the intervening interval. The two heights F_i(x) are congruent mod M, and their next residues agree despite taking opposite comparisons. The local rule from the [common-driver straddle](https://github.com/eliottcassidy2000/abstract-structures/blob/dfcefbbd4ad3329481bc6098359aa2dfaa4f14e7/cards/marked-ray-escape/gilbreath-common-driver-straddle-budget.md) is 2(b_i−F_i(x))≡0 mod M. Pulling back the unique tie gives an address c strictly between the two seeds with 2(c−a)≡0 mod M.

For odd M the tie lies on the seed coset, so the strictly separating distance of two seed addresses is at least 2M. For even M their distance is at least M by the seed coset alone. In both cases the first possible tie strictly to the right of a seed is at least K/2 away. This gives the seed range bounds.

All positive drivers are required for the full bank; the all-falling word occurs precisely for seeds x>B, where B=sum b_i. It is the rightmost word. Let x_* be the second largest selected seed and let i be its first disagreement with that final word. Since the earlier comparisons in the final word all fall, the intermediate tie is c=b_0+···+b_i≤B. The preceding argument gives B≥x_*+K/2≥a+K(N−2)+K/2. This avoids assuming that every breakpoint is visited by a selected seed.

## Construction that spends the minimum

With δ=a−K/2, take the right half-gap tape

    g_j=K·2^(r−1−j)·3^j + δ,       0≤j<r.

It is positive and increasing. A forward absolute difference shortens the geometric progression and halves its leading unshifted value, removing δ. The driver list is K2^(r−1)+δ, followed by K2^(r−2),...,K if r≥2. For seeds x_j=a+Kj, the first driver is centered between the two halves. The first output maps each half bijectively onto K/2+K{0,...,N/2−1}, in reverse order on the left. Induct on the remaining dyadic list: each next fold halves this set and gives both first-letter alternatives, producing the reflected Gray recursion. All comparisons are strict. In every row after the first, the output class is K/2 mod M, and every terminal integer is K/2. Thus the tape realizes a full comparison bank with both the residue record and the integer apex fixed.

## Exact depth-two prime fixture

For M=3 and selected seed span 18, the following actual prime blocks (matched position by position mod 6) have left half-gaps 3,9,15,21 and identical right half-gaps (12,6):

    (894067,894073,894097,894109)
    (351079,351097,351121,351133)
    (682153,682183,682207,682219)
    (964981,965023,965047,965059)

Common drivers (12,6) give words 01,00,10,11, where 1 denotes left height above the driver, and the final height is always 3. Every row reads zero mod 3. This realizes all three minima for the positive seeds divisible by 3. Trial division checks that the primes in each block are consecutive.

At arbitrary depth, in the special centered construction a=K/2 (so δ=0), the [geometric-offset prime palette](https://github.com/eliottcassidy2000/math/blob/13e878f8be1a0e1d24378c162bc7cb8f9ac481a9/research/gilbreath_geometric_codebook_exact_primitive_root_prime_palette_20261214.md) gives the same local obstruction test for r≥2: K must contain 3 and every p between 5 and r+2 for which 3/2 is primitive mod p. Indeed at p not dividing K the suffix is the same affine geometric orbit and the 2^r consecutive seed indices hit every potential obstructing residue; at p dividing K all offsets are zero mod p (for odd p), so none obstructs there. This admissibility statement does not produce actual primes at arbitrary depth. Conditional on Dickson, apply the same CRT guard construction to force consecutivity after choosing a common admissible prime-label vector modulo 2M. For even M the centered seeds are M/2 mod M, so within each block the initial and suffix forms give at most two classes at each odd prime divisor of M; for odd M the seeds are zero mod M.

This is a lower bound on how much modular records can fail to distinguish in exact shared-tail comparisons, not a bound on the parity or divisibility run of the actual prime array. It uses the Gray-address construction, the [append-preserves-old-drivers rule](https://github.com/eliottcassidy2000/abstract-structures/blob/d9991d98eb574c1a8b9c8da64543ba3bdf414a13/abstract-concepts/gilbreath-fixed-right-tail-controllability-and-modular-return-budget.md) for interpreting prefixes, and the odd-multiplier palette for separating wheel admissibility from prime realization.

## Exact replay

```js
function audit() {
 let cases=0;
 for(let M=2;M<=29;M++)for(let a=1;a<=M;a++)for(let r=1;r<=8;r++){
  const K=M*(M%2+1),N=2**r,delta=a-K/2,g=Array.from({length:r},(_,i)=>K*2**(r-1-i)*3**i+delta),B=[];
  let y=g;while(y.length){B.push(y[0]);y=y.slice(1).map((q,i)=>Math.abs(q-y[i]));}
  const words=new Set(),phase=B.map(()=>new Set());
  for(let t=0;t<N;t++){
   let x=a+K*t,w="";
   for(let j=0;j<r;j++){let d=x-B[j];if(!d)throw Error("tie");w+=Number(d>0);x=Math.abs(d);phase[j].add(x%M);}
   words.add(w);
  }
  if(words.size!==N||phase.some(P=>P.size!==1)||B.reduce((z,u)=>z+u,0)!==a+K*(N-2)+K/2)throw Error("construction");
  cases+=N;
 }
 return cases;
}
function finiteLower(){
 let ct=0;
 for(let M=2;M<=12;M++)for(let a=1;a<=M;a++)for(let B0=1;B0<=32;B0++)for(let B1=1;B1<=32;B1++){
   const B=[B0,B1],K=M*(M%2+1),bmin=a+2*K+K/2;
   const map=new Map();
   for(let x=a;x<=B0+B1+M;x+=M){
      let y=x,w="",key="";for(const b of B){if(y===b){w="";break;}w+=Number(y>b);y=Math.abs(y-b);key+=y%M+",";}
      if(w.length!==2)continue;
      if(!map.has(key))map.set(key,new Map());const bank=map.get(key);if(!bank.has(w))bank.set(w,x);
   }
   for(const bank of map.values())if(bank.size===4){
     const seeds=[...bank.values()];if(B0+B1<bmin||Math.max(...seeds)-Math.min(...seeds)<3*K)throw Error("lower");
   }
   ct++;
 }
 return ct;
}
console.log(audit(),finiteLower()); // 221340 78848
const P=[
 [894067,894073,894097,894109],[351079,351097,351121,351133],
 [682153,682183,682207,682219],[964981,965023,965047,965059]];
function prime(x){if(x<2)return false;for(let i=2;i*i<=x;i++)if(x%i===0)return false;return true;}
for(const [j,p] of P.entries()){
 const q=[];for(let k=p[0];k<=p.at(-1);k++)if(prime(k))q.push(k);
 const g=p.slice(1).map((x,k)=>(x-p[k])/2);
 if(q.join()!==p.join()||p.some((x,k)=>(x-P[0][k])%6)||g.join()!==[3+6*j,12,6].join())throw Error("fixture");
}
```
