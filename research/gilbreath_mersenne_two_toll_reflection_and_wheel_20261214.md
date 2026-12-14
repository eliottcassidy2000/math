# The two-lit Mersenne rib: exact reflection, a sharp wheel cutoff, and the lift that escapes it

**Proved locally; actual-prime exclusion in the two-height model.** Ramanujan’s [Mersenne threshold](https://github.com/eliottcassidy2000/math/blob/1b4b99c2a2916fa8219a59eac2327c84a0c480f3/research/ramanujan_gilbreath_bilateral_single_columns_and_integer_pareto.md) gives simultaneous minimum (3,3) for nonconstant positive odd-total tapes at length n=2^k−1. Here classify **all** minimizers in the {1,2} model, not just the XORs of two bilateral one-hot columns. Then compare the identical parity data with a larger integer lift.

## All two-height minimizers

Let N=2^k, n=N−1, k≥2. Use the complement w_i=g_i−1 of the divided gap parity, i.e. g_i=1+w_i, w_i binary. The sum of the g_i is odd exactly when w has even weight. Since after depth zero the absolute-difference rows are binary, a bill is 1 plus the weight of the corresponding XOR edge of w. Pad w by one zero at index N−1; the Pascal edge there is also zero by even total weight. Thus bills (3,3) mean that the two edges of the unpadded word have two ones each, and reversing and then zero-padding respects the same relation.

Name the two left edge addresses A−1 and B−1, with A,B positive and distinct, A,B<N. Over F₂ encode the top word by W(x)=Σw_i x^i. The Pascal involution gives
```
W(x) = x^(A−1)(1+x)^(N−A) + x^(B−1)(1+x)^(N−B).
```
The degree N−1 terms cancel. Reverse the actual word at degree N−2, then invert Pascal using z/(1+z) and the normalizing factor (1+z)^(N−1). The opposite edge polynomial E(z) satisfies
```
z E(z) = (1+z)^A + (1+z)^B.
```
Its weight is the size of the symmetric difference of the binary-submask sets of A and B. If u=popcount(A), v=popcount(B), c=popcount(A & B), that size is 2^u+2^v−2^(c+1).

If the masks are incomparable, u,v≥c+1, so size two forces c=0 and u=v=1. If one mask strictly contains the other, say u<v, the size is 2^v−2^u, which equals two only for u=1,v=2. Conversely both possibilities give size two. **For each pair P<Q of binary powers below N, the possible pairs are (P,Q), (P,P+Q), and (Q,P+Q).** Thus there are exactly 3·binom(k,2) tapes. Only the (P,Q) tapes are palindromic; the other two are exchanged by reversal. The actual word is w_i=1_{A−1 ⊆ i} XOR 1_{B−1 ⊆ i}, with subset meaning binary bit containment. This proves the classification independently of any primality assumptions.

## Sharp two-height wheel exclusion

Assume the actual inside half-gaps are m or 2m with gcd(m,35)=1 and all marked primes exceed 7. Normalizing positions by (2m)^−1 modulo 5 and 7, such a word is possible only if its prefix sums fail to fill at least one residue at each prime. At n=7 the nine words from the classification leave one survivor on 5 and five on 7, but no common survivor.

For n≥15 inspect the first 15 gaps. If both A,B≤15, this prefix is one of the 18 tapes at n=15, none of which passes both primes. If an address mask is ≥16 it contributes zero to the first 15 sites (its threshold A−1 or B−1 is at least 15). A remaining address below 16 must be a single power of two by the classification. The resulting prefix is therefore all ones, all twos, or periodic from the single column of A in {2,4,8}. The all-one, all-two, A=2 and A=8 words fill all residues mod 5; A=4 has consecutive blocks of mass 5 and fills all residues modulo 7 within the first 15 gaps, as direct prefix sums verify. This closes every k≥3 in the two-height case with a finite certificate.

The length cutoff is sharp on **actual** primes. For m=3, consecutive primes (1493,1499,1511,1523) give divided gaps (1,2,2), bills (3,3), and odd total. This is a local exclusion of bill equality, not a wall-intersection theorem. It uses the same common-tape principle as the depth-one joint-wheel work, but the length is Mersenne and two marks need not be adjacent.

## Same edge bits and bills; unbounded heights escape

Let K=2^(k−1)−1. The palindromic word g=(2,3,…,K+2,…,3,2) has n=2K+1, all first differences one and all later differences zero. Its bills remain (3,3), its total is odd, and its parity pattern is identical to the excluded binary-height lift for (A,B)=(1,2). The positive maximum grows.

Let f(j)=j(j+3)/2 and S=(K+2)^2−2. Its divided marked positions are f(j) and S−f(j) for 0≤j≤K. Scaling by 2m and translating, primes dividing 2m can be avoided by a coprime translation. At any other odd prime p, use 8f(j)=(2j+3)^2−9. For a normalized translation c, it is enough that U=9−8c and V=9+8(c+S) are both nonzero nonsquares. Their sum D=8(K+2)^2+2 is fixed. If D≠0, the number of such ordered choices over F_p is (p−χ(−1)−2+2χ(D))/4, by expanding the two character indicators away from 0 and D and the quadratic character sum. This is positive for all p≥7. If D=0 then −1 is a square, since (2(K+2))²=−1, and any nonsquare U paired with −U works. Thus with m=15 the ramp is admissible at every prime for every k. In fact m=3 works for every k≥2 except k≡3 mod 4: the nonresidue sums modulo 5 are {0,1,4}, and D takes 2 exactly in the excluded case; when k≥4 the indicated j range covers every residue modulo 5, and k=3 is checked directly. These are modeled positions. No large consecutive-prime realization is asserted. In particular even on the same m=3 wheel the palette hypothesis cannot be discarded.

## Archived transfer and exact replay

- [March’s tournament metagraph spectral walk](https://github.com/eliottcassidy2000/math/blob/995c9b635e8d6576eb99cbc96dc4d94b3c8384ab/04-computation/spectral_creative_s269.py) distinguishes the walk law from its observable. Here two edge weights do not determine the gap-height walk.
- [September’s Mahler terminal reset](https://github.com/eliottcassidy2000/math/blob/ea15e743620a2f4823930fde4fae9689459113c1/05-knowledge/results/continuing8_20260906_mahler_reset_cost.md) retains the actual terminal coordinate instead of a padded proxy. Here reflection at N−2, not N−1, gives the essential factor z in the edge equation.
- [November’s framed Gaussian switching lattice](https://github.com/eliottcassidy2000/math/blob/5ba0eb048b56e5211d5e221b5cfe6f6899c81f10/05-knowledge/results/chanpak_moonshine_prime_blocks_20261118/LATTICE.md) preserves the switching class but not the Hamiltonian count. Here the paired Pascal frame preserves both edge bits under the ramp lift but not arithmetic admissibility.

Replay classifies 10,548 address pairs through length 127, checks the 5/7 test and the five truncated single-column cases, and checks 308 ramp/prime combinations and the consecutive-prime example.

```js
const admissible=(w,p)=>{let s=0,seen=new Set([0]);for(const x of w){s=(s+x)%p;seen.add(s);}return seen.size<p;};
function pairs(k){const L=[];for(let r=0;r<k;r++)for(let s=r+1;s<k;s++){let a=2**r,b=2**s;L.push([a,b],[a,a+b],[b,a+b]);}return L;}
function tape(n,A,B){return Array.from({length:n},(_,i)=>1+Number(((i&(A-1))===A-1)!==((i&(B-1))===B-1)));}
function check(k,ps){const n=2**k-1;return pairs(k).filter(([a,b])=>ps.every(p=>admissible(tape(n,a,b),p)));}

function L(w){let e=[];while(w.length){e.push(w[0]);w=w.slice(1).map((x,i)=>x^w[i]);}return e;}
function intCosts(w){let a=0,b=0;while(w.length){a+=w[0];b+=w.at(-1);w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}return [a,b];}
function expected(k){const n=2**k-1,out=new Map(pairs(k).map(([a,b])=>[[a,b].sort((i,j)=>i-j).join(),true]));let total=0;for(let A=1;A<=n;A++)for(let B=A+1;B<=n;B++){const w=tape(n,A,B).map(v=>v-1);const val=L(w.reverse()).reduce((x,y)=>x+y,0)===2;if(val!==out.has([A,B].join()))throw Error([k,A,B]);total++}return total;}
function ramp(k){const K=2**(k-1)-1;return Array.from({length:2*K+1},(_,j)=>2+Math.min(j,2*K-j));}
function rampReplay(){let c=0;for(let k=2;k<=8;k++){
 if(intCosts(ramp(k)).join()!=="3,3")throw Error(k);
 for(let p=5;p<=199;p+=2){let prime=true;for(let z=2;z*z<=p;z++)if(!(p%z)){prime=false;break;}if(!prime)continue;
 const got=admissible(ramp(k),p);
 if(!got&&(p>5||k%4!==3))throw Error([k,p]);if(p===5&&(got===(k%4===3)))throw Error([k,p,got]);c++;}}
 return c;}
function primeEx(){const P=[];for(let i=2;i<=200000;i++){let ok=true;for(const p of P){if(p*p>i)break;if(i%p===0){ok=false;break;}}if(ok)P.push(i);}for(let j=1;j+3<P.length;j++){const R=P.slice(j,j+4),w=R.slice(1).map((p,i)=>(p-R[i])/6);if(w.every(x=>x===1||x===2)&&w.reduce((a,b)=>a+b,0)%2&&intCosts(w).join()==="3,3")return [R,w];}throw Error("no example");}

console.log({
 pairs:[2,3,4,5,6,7].map(expected), checks:rampReplay(), ex:primeEx(),
 high:[0,1,2,4,8].map(A=>{
  const w=Array.from({length:15},(_,i)=>1+Number(A>0&&(i&(A-1))===A-1));
  return [A,admissible(w,5),admissible(w,7)];
 }),
 low:[2,3,4].map(k=>[k,check(k,[5,7])])
});
```
