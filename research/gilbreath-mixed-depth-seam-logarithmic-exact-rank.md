# Exact mixed-depth seam rank with two numbers per scale

**Proved, binary finite-row model.** The [mixed-depth overlap theorem](https://github.com/eliottcassidy2000/math/blob/c40b857ed85875d4080385eb78962d1014663d49/research/erdos-gilbreath-mixed-depth-overlap-exact-retirement.md) gives a whole interval of independent bits at the merged depth. At any later depth, the exact number of named noiseless reads needed to certify an all-cold row is its Pascal image rank. This rank can be evaluated in logarithmically many scalar arithmetic operations, without constructing the matrix. The archive's [two-scale phase split](https://github.com/eliottcassidy2000/math/blob/ca0445b292372efd35992a9baee402487df36fce/05-knowledge/results/lagrange_gilbreath_all_dyadic_parity_phase_exact_decoding_20261212.md) concerns cyclic kernel decoding; here the interval boundaries are physical and there is no cyclic wraparound.

Let D be the adjacent XOR difference. The input is length N, freely supported on [A,R); take 0≤A≤R≤N and 0≤s≤N. Keep (r,c), the rank of the restricted D^s and whether its image contains the all-one word of length N−s. The zero-dimensional empty output has (0,true); at s=0 on a nonempty row use (R−A, A=0 and R=N).

For s=2t or 2t+1, compute two child pairs (r_e,c_e) and (r_o,c_o), both at depth t: round N/2,A/2,R/2 all up for the even-address child and all down for the odd-address child. Then

```
s even: r = r_e + r_o,                   c = c_e AND c_o
s odd:  r = r_e + r_o − (c_e AND c_o),   c = c_e OR  c_o.
```

Indeed D²=XOR at offset two, so before the last odd fold the image is the direct product of the two child images, interleaved. If there is a last fold, its kernel consists exactly of constant words. Zero is always present and the nonzero constant is present iff both children admit all ones; subtract that one dimension. The preimages of an all-one output under the last fold are exactly the two alternating words, so either child admitting all ones is sufficient and one is necessary. This proves both recurrences.

At recursion level j, each original interval boundary is rounded either up or down after division by 2^j. This gives at most 2³ different triples at each level, for the one depth floor(s/2^j). Memoizing the four integer parameters gives logarithmically many states and arithmetic operations. An arbitrary **contiguous** output clip [U,V) is also covered: restrict input to [U,V+s), intersect its support with [A,R), and translate by −U. This is a count, not a logarithmic-size explicit list of named reads.

## Hostile example

Start with length 5 and free sites [1,4). At depth 2 the output is (b,a XOR c,b). All three input pulses survive individually and three output cells exist, yet the exact read budget is only two. At the next odd depth the output is (a XOR b XOR c,a XOR b XOR c): rank one, not two. The missing dimension was the constant component, not retirement of another individual pulse. This separates pulse lifetime from simultaneous certificate rank.

## Independent replay

```js
const memo=new Map;
function f(N,A,R,s){
 const k=[N,A,R,s].join();
 if(memo.has(k))return memo.get(k);
 let z;
 if(N===s)z=[0,true];
 else if(s===0)z=[R-A,A===0&&R===N];
 else {
  const t=Math.floor(s/2),u=f(Math.ceil(N/2),Math.ceil(A/2),Math.ceil(R/2),t),
    v=f(Math.floor(N/2),Math.floor(A/2),Math.floor(R/2),t);
  const both=u[1]&&v[1];
  z=s%2?[u[0]+v[0]-Number(both),u[1]||v[1]]:[u[0]+v[0],both];
 }
 memo.set(k,z);return z;
}
let checked=0;
for(let N=1;N<=41;N++)for(let s=0;s<=N;s++)for(let A=0;A<=N;A++)for(let R=A;R<=N;R++){
 const M=N-s, B=Array(M).fill(0n);
 const reduce=v=>{for(let i=M-1;i>=0;i--)if((v>>BigInt(i))&1n){
  if(B[i])v^=B[i];else {B[i]=v;return false;}
 }return true;};
 for(let k=A;k<R;k++){
  let v=0n;for(let i=0;i<M;i++){const j=k-i;if(j>=0&&(j&s)===j)v|=1n<<BigInt(i);}
  reduce(v);
 }
 const r=B.filter(Boolean).length,c=reduce((1n<<BigInt(M))-1n),z=f(N,A,R,s);
 if(r!==z[0]||c!==z[1])throw Error([N,A,R,s]);checked++;
}
if(checked!==420496)throw Error(checked);
```

For certified {0,2} rows, scaling by two transfers this binary statement exactly. Arbitrary prime-gap rows need not be in that alphabet; the calculation is not a prime entrance, gap or wall theorem.
