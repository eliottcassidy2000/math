# Exact edit distance for a constant dyadic Gilbreath band

Take consecutive odds (in particular consecutive odd primes), end with a chosen half-gap, and write x_i for the parity of the half-gap i positions back from that endpoint. Let c_t be the parity at depth t on its right antidiagonal. Adjacent absolute differences reduce to adjacent sums mod 2, so c_t = XOR_{i submask t} x_i. The same statement uses normalized half-gaps at all positive depths.

**Claim.** Let P be any power of two and Q any integer ≥2. Making the entire depth band P ≤ t < QP constant, of either color, has exact cost in physical raw gap-parity flips
```
sum_{r=1}^{P-1} min(w_r,Q-w_r) + min(w_0,Q-1-w_0),
w_r = sum_{b=0}^{Q-1} x_(bP+r)   (r>0),
w_0 = sum_{b=1}^{Q-1} x_(bP).
```
There is no assumption on the raw tape. The band fits if QP input bits are available; edits outside those bits have no effect. In particular, a band starting at P is already monochromatic iff these Q length-P raw blocks agree down every lane, with at most the newest coordinate x_0 excepted. This is a statement about parity of the integer differences. Making the actual integer cells constant can be harder.

## Undo the low transform before charging edits

Write depth aP+u with 0≤u<P. Lucas's factorization says that the output block a is the low Pascal transform of the lane-by-lane XOR of input blocks b submask a. The low transform is an involution: over F₂ the (u,r)-entry of its square counts intermediate submasks, even unless u=r. So the inverse image of a constant block of value z is z on lane zero, and zero on every other lane.

For each lane r, the Q×Q lower triangular high Pascal matrix (including row a=0) is invertible, with unit diagonal. Dropping row a=0 leaves kernel spanned by the all-ones vector: row a≥1 has an even number of submasks. This holds for non-dyadic Q too. For r>0 all retained high outputs must vanish, so the lane can be made constant by changing its minority bits, optimally. In lane zero the desired high output is the common color z. Flipping x_0 switches all of that lane's retained high outputs, so allowing either color leaves x_0 unrestricted: the other Q−1 bits must agree. The two choices of color are not separately free at different depths. If the color z is prescribed, its lane-zero cost is instead the minority of the Q bits after first XORing the first bit with z. This proves necessity and attainability, with disjoint charges for each physical lane.

## Fair raw bits versus a genuine finite prime check

On independent fair input bits the cost distribution is the convolution of P−1 copies of min(B_Q,Q−B_Q) and one copy of min(B_(Q−1),Q−1−B_(Q−1)), where B_m ~ Binomial(m,1/2). For Q=4 an ordinary lane costs 0,1,2 with probabilities (1,4,3)/8. In particular an untouched band is monochromatic with probability exactly 2^(1−(Q−1)P). For budget m the lower tail is the coefficient sum through degree m of the product of these probability generating polynomials. On an N-bit fair tape a union bound over its endpoints multiplies that exact probability by at most N, with no independence of endpoints required. This is an iid benchmark, **not** the [sieved Granville model](https://arxiv.org/html/2612.17568v1) and not a probabilistic model of actual primes.

For actual consecutive odd primes through 1,000,000 (78,496 half-gaps, last prime 999,983), the table gives the minimum number of raw parity edits over **all eligible endpoints**. It is an exact finite sieve, not an asymptotic.

| Q \\ P | 8 | 16 | 32 | 64 | 128 | 256 |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 0 | 0 | 5 | 17 | 42 | 92 |
| 4 | 2 | 9 | 23 | 54 | 125 | 274 |
| 8 | 10 | 31 | 68 | 151 | 314 | 658 |

In particular no depth band [256,2048) at an eligible endpoint is constant even after 657 arbitrary raw parity flips; 658 is attained. There are 710 and 6 unedited monochromatic bands in the two zero cells. This is not a bound for all intervals of those lengths, all endpoints, odd-modulus differences, or the prime-2 wall. The arithmetic target exposed by the identity is control of exact or near repetitions of **rank-spaced consecutive gap-parity blocks**, not simply counts of residue classes or average prime-gap bias.

Three reused mechanisms: [the curried Pascal register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) supplies the invertible low read; [the Collatz same-address budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md) supplies the discipline of aligning the address before testing compatibility; and [the valuation-shell edit forest](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-valuation-shell-exact-raw-edit-distance.md) supplies the physical minority cost (here the components come from deleting exactly one row of a whole Pascal bank, not from valuation shells). The [pair-weighted wheel result](https://github.com/eliottcassidy2000/math/blob/89238e7b047e4b920349ef181dc09ef633bf105f/research/gilbreath-granville-pair-weighted-drift-and-adaptive-edit-rate.md) prices a different observable, aggregate word counts. Near-normal total counts alone need not prohibit any particular long monochromatic band.

## Replay (JavaScript)

```js
function census(B=1000000){
 const c=new Uint8Array(B+1), g=[]; let p=0;
 for(let i=2;i<=B;i++){if(c[i])continue;if(i*i<=B)for(let j=i*i;j<=B;j+=i)c[j]=1;
 if(i>2){if(p)g.push(((i-p)/2)&1);p=i;}}
 const out=[];
 for(const Q of [2,4,8])for(const P of [8,16,32,64,128,256]){
   let min=P*Q,hits=0,first=-1,zero=0;
   for(let n=Q*P-1;n<g.length;n++){
     let a=0;for(let r=0;r<P;r++){
       const base=(r===0)?1:0;let ones=0;
       for(let k=base;k<Q;k++)ones+=g[n-r-k*P];
       a+=Math.min(ones,Q-base-ones);
     }
     if(!a)zero++;
     if(a<min){min=a;hits=1;first=n;}else if(a===min)hits++;
   }out.push([Q,P,min,hits,first,zero]);
 }return [g.length,p,out];}
function test(){
 const minor=(a,b)=>Math.min(a,b-a);let tests=0;
 for(const [Q,P] of [[2,1],[2,4],[3,2],[4,1],[4,2],[5,1],[8,1]]){
  const M=Q*P,L=(1<<M);let legal=[];
  for(let x=0;x<L;x++){
    let word=0;for(let t=P;t<M;t++){let z=0;for(let i=0;i<=t;i++)if((i&t)===i)z^=(x>>i)&1;word=(word<<1)|z;}
    if(word===0||word===(1<<(M-P))-1)legal.push(x);
  }for(let x=0;x<L;x++){let m=0;
   for(let r=0;r<P;r++){let s=0;for(let k=r===0?1:0;k<Q;k++)s+=(x>>(k*P+r))&1;m+=minor(s,Q-(r===0?1:0));}
   let b=M;for(const y of legal){let z=x^y,u=0;while(z){z&=z-1;u++;}b=Math.min(b,u);}if(m!==b)throw Error([Q,P,x,m,b]);tests++;}
 }return tests;}

if(test()!==884) throw Error("check exhaustive case count");
const [n,p,rows]=census();
if(n!==78496||p!==999983||String(rows.map(r=>r[2]))!==
"0,0,5,17,42,92,2,9,23,54,125,274,10,31,68,151,314,658") throw Error("census");
console.log(rows); // Q, P, minimum, number attaining it, first zero-based gap end, number of clean constant bands
```
