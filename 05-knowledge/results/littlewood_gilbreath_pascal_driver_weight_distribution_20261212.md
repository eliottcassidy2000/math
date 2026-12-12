# The exact transient distribution of Pascal-driven Gilbreath spikes

2026-12-12. [Shannon's binary-driver theorem](https://github.com/eliottcassidy2000/math/blob/5629e3671a9c4333175bf35c7ceb962edeb856ba/05-knowledge/results/shannon_gilbreath_optimal_pascal_driver_all_binary_suffixes_20261212.md) identifies a slowest driver for every time cutoff. The same decomposition evaluates the entire weighted distribution without enumerating the 2^r possible tails. This is the zero-boundary binary-suffix model, not the prime inputs.

## Linear-arithmetic-size weight recursion

Fix width n≥2 and let r=n−2, P=2^ell the least power of two strictly greater than r. The bit stream in one period is
```
b(t) = sum_(j=0)^r a_j binom(t,j) mod 2, with a_r=1.
```
For each position t assign zero-bit weight A_t and one-bit weight B_t. Sum the products of these weights over all tails. The following recursion evaluates that sum using O(P) additions and multiplications in any commutative semiring.

At P=1 the answer is B_0. Otherwise let h=P/2. If r<h, the word has two identical halves, so replace each paired position i,h+i by weights (A_i A_(h+i), B_i B_(h+i)) and recurse with unchanged r. If r≥h, Lucas's split gives the two halves U, U xor V, where U ranges over every h-bit word exactly once, independently of V, which is a Pascal driver on the half-period with top index r−h. Indeed the small Pascal matrix is triangular with unit diagonal, and the upper coefficients only contribute in the second half. Sum over the two values of each U_i, using weights
```
A'_i = A_i A_(h+i) + B_i B_(h+i)
B'_i = A_i B_(h+i) + B_i A_(h+i).
```
Recurse on r−h with these weights. This leaves only one call per level.

For a time cutoff T, set all A_t=1 and B_t=z raised to the number of visits to position t before T. The output coefficient of z^j counts the tails firing exactly j times by that cutoff. If the spike starts at M≥c and needs k=ceil(M/c)−1 firings to enter its eventual cycle, its transient exceeds T exactly when j<k. This gives the full histogram for any M,c, including ties. It gives a joint law at several cutoffs if their weights use one variable per cutoff. BigInt replay below evaluates at radix 2^r+1, so the coefficients are read off with no carries; the operation count is arithmetic, not a claim of linear bit complexity.

## Minimum period weight and number of minimizers

The least firing count in one period is 2^(ell−popcount(r)). The exact number of tails attaining it is
```
2^E, where E = sum over set bits j of r of 2^(j−popcount(r mod 2^j)).
```
A zero high bit doubles the period weight and does not change how many tails minimize it. A one high bit preserves the minimal weight w of V, forces U_i=0 where V_i=0, and leaves either choice where V_i=1, multiplying the count by 2^w. Iterate down the bits to get both formulas.

The 89-site tape has period 128, minimum four firings, and **512** minimizing tails. The 144-site tape has period 256, minimum sixteen, and **4,194,304** minimizing tails. These are *period-count* ties, not necessarily ties at every prefix. For dyadic n−1 the slowest transient in this binary-suffix class is unique whenever k≥1: the minimum-period driver of weight one ties at the latest kth firing only if its 1 is the final tick. A different driver with weight at least three has at least 3k−1 firings even before that tick, so finishes earlier. No statement about nonbinary drivers is made.

## Replay

Compares all prefix distributions for r≤10 with brute force (67,431 tail/cutoff pairs), then extracts the two large exact period counts.

```js
function sum(r,a,b){
  if(a.length===1)return b[0];
  const h=a.length/2, A=[],B=[], high=r>=h;
  for(let i=0;i<h;i++){
    A.push(a[i]*a[i+h]+(high?b[i]*b[i+h]:0n));
    B.push(high?a[i]*b[i+h]+b[i]*a[i+h]:b[i]*b[i+h]);
  }
  return sum(high?r-h:r,A,B);
}
function weights(r,T){
  let P=1;while(P<=r)P*=2;
  const radix=(1n<<BigInt(r))+1n;
  const a=Array(P).fill(1n);
  const b=a.map((_,i)=>radix**BigInt(Math.floor(T/P)+(i<T%P?1:0)));
  let packed=sum(r,a,b),out=[];
  while(packed){out.push(packed%radix);packed/=radix}
  return out;
}
function minFormula(r){
  let exp=0,w=0,k=0;
  for(let j=0;(1<<j)<=Math.max(1,r);j++){
    if((r>>j)&1){exp+=1<<(j-w);w++;}
    if(r>>j)k=j+1;
  }
  return [1<<(k-w),1n<<BigInt(exp)];
}
let cases=0;
for(let r=0;r<=10;r++){
  let P=1;while(P<=r)P*=2;
  const h=Array.from({length:2*P+3},()=>[]);
  for(let a=1<<r;a<1<<(r+1);a++){
    let N=0;
    for(let T=0;T<h.length;T++){
      h[T][N]=(h[T][N]??0n)+1n;
      let t=T%P,bit=0;
      for(let j=0;j<=r;j++)if((t&j)===j)bit^=(a>>j)&1;
      N+=bit;cases++;
    }
  }
  for(let T=0;T<h.length;T++){
    const actual=weights(r,T);
    for(let j=0;j<=Math.max(actual.length,h[T].length);j++)
      if((actual[j]??0n)!==(h[T][j]??0n))throw Error([r,T,j]);
  }
}
for(const n of [89,144]){
  const r=n-2;let P=1;while(P<=r)P*=2;
  const d=weights(r,P),k=d.findIndex(x=>x>0n),[w,m]=minFormula(r);
  if(k!==w||d[k]!==m)throw Error("minimum");
  console.log({n,P,min:w,minimumTails:String(m)});
}
console.log({cases});
```
