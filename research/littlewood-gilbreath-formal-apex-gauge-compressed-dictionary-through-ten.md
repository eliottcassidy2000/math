# Formal Gilbreath apex dictionary: exact backward gauge recursion through ten gaps

Dec 22, 2026. Further restriction of the [quadratic-bit full linear palette](https://github.com/eliottcassidy2000/math/commit/a7ce67f55150a8e0a73f5f2da5096d713b904dd0) to actual formal coefficient outputs. This is a census of independent *formal* signs, not a claim that every sign board is realized by positive gaps or consecutive primes.

Let A_n be the number of distinct signed apex coefficient vectors on the n oriented input gap variables after n-1 signed adjacent differences, each comparison allowed its own independent sign. At n=1 the input gap is oriented, A_1=1. Conversion to the n+1 prime coordinates by incidence is injective, since the linear map from gap coefficients (x_1,...,x_n) to (-x_1,x_1-x_2,...,x_n) is injective.

The exact counts are
```
n      1  2  3  4   5   6    7      8       9        10
A_n    1  2  4  12  64  540  9024   283632  18574848 2163272732
```
The first seven agree with Parmenides's independent sign-board census. Ten-gap exact formal apex count is **2,163,272,732** (versus 2^45 distinct sign boards).

## 1. Gauge-compressed backwards recurrence

Propagate the coefficient vector backward from the apex (1). At a stage with k coefficients, sign choices on its k sites replace x_j by any signed value s_j with |s_j|=|x_j|. The next coefficient vector is
```
D(s)=(s_1,s_2-s_1,...,s_k-s_(k-1),-s_k).
```
The map D is injective, since prefix sums recover s. Sign choices having zero input coefficient are irrelevant. Therefore only the absolute vector v=|x| matters for the next iteration; its future possible signed vectors are the distinct 2^(number of nonzeros of v) signings, all recoverable from D(s). For different v these output sets are disjoint by injectivity. The absolute next vector has endpoints 1 and, between them, for every adjacent pair (a,b) in v the independent choice |a-b| or a+b. If ab=0 these coincide. All independent choices are realizable: on the path of consecutive nonzero coefficients choose relative sign across each edge, then start a new sign origin at any zero. No cycle compatibility is needed.

Consequently a complete exact recursion is
```
V_1={(1)}
V_(k+1)= union over v in V_k of all (1,w_1,...,w_(k-1),1),
   w_j in {|v_j-v_(j+1)|, v_j+v_(j+1)}.
A_(k+1)=sum_(v in V_k) 2^nnz(v).
```
For k=1 the displayed construction gives the pair (1,1) (empty interior). Endpoint absolutes stay one. It is essential to keep the **whole absolute vector** in V_k, not just the number of zeros: their ordered locations and magnitudes determine the next reachable set. This is a finite gauge quotient of the actual signed coefficient propagation, not a parity approximation.

The computed absolute-state counts at lengths 1..9 are
```
1,1,2,4,26,164,2839,72558,5497081.
```
At length 9 the exact histogram by nnz=2..9 is
```
1,7,222,3928,52924,422132,1810252,3207615.
```
Multiplying by the appropriate powers of two gives A_10. At length 8, Lucas parity of row 7 makes all entries odd and nonzero, regardless of sign choices, so all 72558 absolute states contribute 256 distinct signed successors.

## 2. Integer replay

The packed base-128 keys below store only interior absolute coefficients, since endpoints are always 1. Through length9 the coefficients are <=binom(8,4)=70, and the seven stored positions use 49 bits, exactly representable in JS Number. We compute the signed count at length10 without storing its billion-element signed dictionary. The recurrence only branches when adjacent nonzero coefficients give distinct choices.

```js
let states=new Set([0]),counts=[1],sizes=[];
for(let n=1;n<=9;n++){
 let count=0,dist=Array(n+1).fill(0),next=new Set();
 for(let key of states){
  let x=key,v=[1];
  for(let i=1;i<n-1;i++){v.push(x%128);x=Math.floor(x/128)}
  if(n>1)v.push(1);
  let nnz=v.filter(Boolean).length;
  count+=2**nnz;dist[nnz]++;
  if(n===9)continue;
  let opts=[];
  for(let i=0;i<n-1;i++)opts.push([Math.abs(v[i]-v[i+1]),v[i]+v[i+1]]);
  function gen(i,k,p){
   if(i===opts.length){next.add(k);return}
   let [l,h]=opts[i];gen(i+1,k+l*p,p*128);
   if(h!==l)gen(i+1,k+h*p,p*128);
  }
  gen(0,0,1);
 }
 sizes.push(states.size);counts.push(count);
 if(n===9&&dist.slice(2).join()!=="1,7,222,3928,52924,422132,1810252,3207615")throw Error("histogram");
 states=next;
}
if(counts.join()!=="1,2,4,12,64,540,9024,283632,18574848,2163272732")throw Error("count");
if(sizes.join()!=="1,1,2,4,26,164,2839,72558,5497081")throw Error("gauge");
```

## 3. Consequence for the restricted actual-prime palette

With M palette labels and maximum gap depth N, every formal signed cell is determined by a consecutive interval of k gaps in some selected prime list and its k-gap coefficient vector. Overcount by all ordered (k+1)-subsets of the palette, allowing intervals that may not extend to a full list. Then the exact available dictionary size upper bound is
```
D_N <= 1 + sum_(k=1)^N binom(M,k+1) A_k.
```
We can use this bound in Parmenides's global pair-separation argument instead of counting *all complete sign boards for every cell*. In particular the top-depth formal count at N=10 is reduced from 2^45 to 2,163,272,732 before selecting the unknown prime labels; lower depths are counted independently. Distinct sign boards can produce the same physical coefficient read; this is not a full decoder of all intermediate comparisons. The prime-residue guarantee uses Lau's primary Theorem 1.5 at r=2 as in the previous palette paper. The asymptotic growth rate of A_N and sharp lower bound for this restricted dictionary are still open; the leading 2N² lower bound for general bounded sparse vectors does not automatically apply.

## Archive routes

- [All-order signed tensor and live-run gauge](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-all-order-signed-tensor-stabilizer-and-live-run-gauge.md): sign gauge kernels are conditional on the actual preceding layer. Here the quotient uses exact absolute coefficients instead of formal mod2 signs.
- [Frobenius probe fibers, Gram and fractal tensor budgets](https://github.com/eliottcassidy2000/math/blob/main/research/frobenius-probe-fibers-gram-and-fractal-tensor-budgets.md): whole marked fiber data is needed before computing its count. In the present recurrence adjacent magnitudes are the retained marks.
- [Tournament recursion and integral symmetry price of old cycles](https://github.com/eliottcassidy2000/math/blob/main/research/tournament-recursion-integral-symmetry-price-of-old-cycles.md): quotienting by independent relabelings changes physical representative counts; the signed backward gauge likewise preserves the reachable representative while collapsing unneeded ancestral choices.

Finite local coefficient complexity, not the distinguished prime-3 wall.
