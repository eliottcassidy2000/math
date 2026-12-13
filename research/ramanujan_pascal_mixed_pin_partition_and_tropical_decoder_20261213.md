# A prime-field Pascal decoder for arbitrary mixed pins

The [weighted fault-tolerant guard](https://github.com/eliottcassidy2000/math/commit/0dd9bf658031e980f61d355836d07be76bdd2e16) chooses reads in advance, with one trusted odd pin and otherwise predicted zeros. A different problem is whether an already-read bank survives arbitrary conflicting reports. That second problem, including mixed pins, repeated physical reads, and any prime alphabet, has an exact digit-folding algorithm.

## Carrier and theorem

Set P=p^m. Let C_p(P,H) be the evaluation code on the m base-p digits of the first H monomials, ordered by the integer encoded by the exponent digits. Every exponent is in [0,p−1]. Lucas's formula gives the same prefix span if one uses the digitwise Newton basis. Let w_i(a) be an arbitrary local weight for symbol a at code position i, taking values in a commutative semiring. Then
```
Z(P,H,w) = sum over f in C_p(P,H) of product over i of w_i(f(i))
```
can be computed in O(P p^p) semiring operations for fixed p, with O(Pp) weight storage. No screening of p^H whole words is needed. The linear-in-P claim is a semiring-operation count, not bit complexity for symbolic coefficients.

Put B=P/p and H=qB+r with 0≤r<B. At each lower address x, all coefficients a_0(x),…,a_(q−1)(x) are entirely free and can be chosen independently across x. This is because a complete lower digit box evaluates bijectively onto all functions on F_p^(m−1). If r>0 the next coefficient g(x) is in C_p(B,r); if r=0 it is absent. For a given a=g(x), replace the p local symbol-weight lists by
```
W_x(a) = sum_{v in F_p^q} product_{b in F_p}
         w_(x+B b)( v_0 + v_1 b + … + v_(q−1) b^(q−1) + a b^q ).
```
If r=0, use a=0 and multiply these scalar local weights. Otherwise recurse with the lists W_x on C_p(B,r). For H=0 only the zero word is possible; for H=P all symbols are independent. In the remaining cases the worst local loop uses p choices of a and p^q tuples v, each visiting p symbols, over P/p addresses. Address counts decrease geometrically down the recursion. This proves the algorithm and its complexity. Choosing minimizing coefficients and backtracking in the min-plus version returns an actual minimizing word, not only its cost.

## Three exact uses

1. **Fixed-bank verification.** In min-plus, give each code symbol the sum of the costs of inconsistent physical replies at that residue. Use infinite cost for a wrong truly trusted pin. The result is the exact fewest contradictions, for any mixture and any number of pins. A bank rules out the competing Pascal family if this number exceeds the allowed errors. Inconsistent trusted pins produce infinity.
2. **All low-cost witnesses.** Use local monomials t^cost, assigning zero to forbidden values. The coefficient of t^j counts words with exactly j contradictions. For a fault threshold K one can truncate modulo t^(K+1) throughout. A semiring tracking (least cost, multiplicity) combines the two summaries without a full polynomial.
3. **Exact mixed-pin example.** Take p=3, P=9, H=5, raw reports (1,0,1,2,2,0,0,1,2), and trust the symbols at positions 0 and 4. With unit mismatch costs, the result is 5t²+7t⁴+4t⁵+9t⁶+2t⁷. Thus no one-error explanation exists; five distinct words explain it with exactly two errors. Two trusted pins leave 27 words, agreeing with the coefficient sum.

The transferable move is to eliminate truly free digit layers while retaining the one constrained response. The [archived erased-staircase fiber census](https://github.com/eliottcassidy2000/math/blob/8d95e20771bf661453400527fdce62303fe704c2/05-knowledge/results/staircase_fibonacci_seams_even_orientation.md) also evaluates a product of local choices with a marked seam, but its path matchings are not these coefficients. The [older Fano list](https://github.com/eliottcassidy2000/math/blob/86829f7d4168e7e56ef492bfd87c0093e182f640/05-knowledge/results/matroid_fibonacci_88.out) supplies circuit obstructions to partial linear reads; the recurrence here instead computes the full weighted minimum or enumerator. Choosing a cheapest robust bank under arbitrary mixed pins is a different optimization. A prime-residue walk makes neighboring gaps dependent, so it is not automatically representable by unary weights. This verifies a supplied Pascal constraint in the height-two lane; it neither forces the full 32-phase pattern out of actual primes nor proves Gilbreath.

## Replay

700 comparisons with full word enumeration, including arbitrary nonbinary symbols, hard exclusions, and multiplicative weights.

```js
function PZ(p,H,w,S){
 const P=w.length;
 if(H===0)return w.reduce((a,row)=>S.mul(a,row[0]),S.one);
 if(H===P)return w.reduce((a,row)=>S.mul(a,row.reduce(S.add,S.zero)),S.one);
 const B=P/p,q=Math.floor(H/B),r=H%B;
 const top=r?p:1, Y=[];
 function coeff(t,j){let x=1;while(j--)x=x*t%p;return x;}
 for(let x=0;x<B;x++){
  const costs=Array(top).fill(S.zero);
  for(let a=0;a<top;a++)for(let i=0;i<p**q;i++){
   let d=i,v=Array.from({length:q},()=>{const e=d%p;d=(d-e)/p;return e;});
   let m=S.one;
   for(let b=0;b<p;b++){
     let z=a*coeff(b,q);
     for(let j=0;j<q;j++)z+=v[j]*coeff(b,j);
     m=S.mul(m,w[x+B*b][z%p]);
   }
   costs[a]=S.add(costs[a],m);
  }
  Y.push(costs);
 }
 return r?PZ(p,r,Y,S):Y.reduce((s,c)=>S.mul(s,c[0]),S.one);
}
function brute(p,H,w,S){
 const P=w.length;let out=S.zero;
 for(let i=0;i<p**H;i++){
  let d=i,v=Array.from({length:H},()=>{let e=d%p;d=(d-e)/p;return e;});
  let m=S.one;
  for(let x=0;x<P;x++){
   let f=0;
   for(let j=0;j<H;j++){
    let X=x,J=j,M=1;
    while(J){const e=X%p,k=J%p;for(let u=0;u<k;u++) M=M*e%p;X=(X-e)/p;J=(J-k)/p;}
    f=(f+M*v[j])%p;
   }
   m=S.mul(m,w[x][f]);
  }
  out=S.add(out,m);
 }
 return out;
}
const T={zero:Infinity,one:0,add:(a,b)=>Math.min(a,b),mul:(a,b)=>a+b};
const Q={zero:0n,one:1n,add:(a,b)=>a+b,mul:(a,b)=>a*b};
let seed=7689,n=0;
const rng=k=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return (seed>>>4)%k;};
for(const [p,m] of [[2,1],[2,2],[2,3],[2,4],[3,1],[3,2],[3,3],[5,1],[5,2],[7,1]]){
  const P=p**m;
  for(let H=0;H<=P&&p**H<=10000;H++)for(let j=0;j<5;j++){
   const w=Array.from({length:P},()=>Array.from({length:p},()=>rng(5)));
   const costs=w.map(row=>row.map(v=>v===4?Infinity:v));
   const probs=w.map(row=>row.map(BigInt));
   if(PZ(p,H,costs,T)!==brute(p,H,costs,T)||PZ(p,H,probs,Q)!==brute(p,H,probs,Q))
     throw [p,H,w];
   n+=2;
  }
}
console.log(n);
const sample=[1,0,1,2,2,0,0,1,2], base=1000n;
const w=sample.map((v,i)=>[0,1,2].map(a=>(i===0||i===4)&&a!==v?0n:(a===v?1n:base)));
let z=PZ(3,5,w,Q), out=[];
while(z){out.push(Number(z%base));z/=base;}
if(out.join()!=="0,0,5,0,7,4,9,2")throw out;
```

## Closed counts for the lightest one-pin obstructions

The same split extends the [binary minimum-support classification](https://github.com/eliottcassidy2000/abstract-structures/commit/599b01c6588de885c62c2b4833afdd7594bad97f) to all p. With any one prescribed nonzero pin, let (d,M) be the lightest support and number of words attaining it. Translation in the digit vector and nonzero scalar multiplication preserve this code and make the minimum independent of the actual pin.

Use H=qB+r as above. The branch in which the highest coefficient g vanishes has minimal weight A=p−q+1 if q≥1, and is unavailable if q=0. All weight must be in the one lower address of the pin; it is a degree q−1 polynomial with q−1 distinct roots among the other p−1 upper symbols. Hence the branch contributes binom(p−1,q−1) words. This is also the answer if r=0. If r>0 and g is nonzero, let (d′,M′) be the smaller pinned problem. The minimum in this branch is B′=(p−q)d′. A minimum must have the pinned lower address in supp(g): if not, the pin would require a separate nonzero lower-degree fiber and pay strictly extra. Each active fiber uses q distinct roots. At the pinned fiber choose its q roots away from the pin, and the required value determines the leading coefficient there. That fixes the subproblem's pinned value; there are M′ choices by scalar invariance. At each of the remaining d′−1 active fibers choose any q roots. Thus the second branch contributes exactly
```
binom(p−1,q) · binom(p,q)^(d′−1) · M′
```
words. Keep the cheaper branch, or sum counts upon a tie. The base at P=1,H=1 is (1,1). In particular d is the minimum of the digit products product_i(p−j_i) over 0≤j<H: the complete lower-digit blocks and the incomplete top block realize the two branches just proved. The count is about a single nonzero pin; the semiring recurrence above covers arbitrary mixed pins with different local prices.

Append this independent enumeration of 60 small cases to the replay:
```js
function choose(n,k){
 let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z;
}
function D(p,P,H){
 if(H===0)return [Infinity,0n];
 if(P===1)return [1,1n];
 let B=P/p,q=Math.floor(H/B),r=H%B;
 let a=q?p-q+1:Infinity,A=q?choose(p-1,q-1):0n;
 if(!r)return [a,A];
 let [d,N]=D(p,B,r),b=(p-q)*d;
 let K=choose(p-1,q)*choose(p,q)**BigInt(d-1)*N;
 return a<b?[a,A]:b<a?[b,K]:[a,A+K];
}
let tests=0;
for(const [p,m] of [[2,1],[2,2],[2,3],[2,4],[3,1],[3,2],[3,3],[5,1],[5,2],[7,1]]){
  const P=p**m;
  for(let H=1;H<=P&&p**H<10000;H++){
   const base=BigInt(p**H+1);
   const w=Array.from({length:P},(_,i)=>Array.from({length:p},(_,j)=>i===0&&j!==1?0n:j?base:1n));
   let z=brute(p,H,w,Q),d=0;while(z%base===0n){z/=base;d++;}
   const a=D(p,P,H);
   if(d!==a[0]||z%base!==a[1])throw [p,P,H,a,d,z%base];
   tests++;
  }
}
console.log(tests);
```
