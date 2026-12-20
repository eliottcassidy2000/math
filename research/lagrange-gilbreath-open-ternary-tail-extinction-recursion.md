# Exact extinction counts for open ternary tails of arbitrary width

The [cyclic ternary clock](https://github.com/eliottcassidy2000/math/blob/4fc6efdb55d14a755a8220ba55bb4921562708a9/research/hadamard-gilbreath-ternary-tail-exact-rule90-lifetime.md) gives an exact census on dyadic rings. Real gap windows have clipped ends. The following two-number recursion counts open synthetic tails for **every** width, without wrapping or padding the row.

Start with n cells in {0,1,2}, take open adjacent absolute differences, and count the empty row as extinct. Put D=1+shift on binary open rows. For 0≤d≤n, a parity input in ker D^d is uniquely

    p_i = Σ_(0≤j<d) c_j binom(i,j) mod 2   (0≤i<n).

The first d rows of the Newton evaluation matrix are triangular; each basis column is killed by D^d, which proves this parametrization. For d>0 define W_t(n,d) to sum 2^(n−wt(p)) over coefficient lists with c_(d−1)=t. Extend the definition to n<d by counting coefficient lists rather than distinct restrictions; this makes the subproblems valid even with an uneven split. Put W(n,0)=(2^n,0), W(n,1)=(2^n,1).

Let a=ceil(n/2), b=floor(n/2). For d=2e or 2e+1 put f=ceil(d/2), A=W(a,f), B=W(b,f). Then

    W(n,2e)   = (A0 B0+A1 B1, A0 B1+A1 B0),
    W(n,2e+1) = (A0 B0, A1 B1).

Indeed Lucas splits the even-position rail into the even Newton coefficients, and the odd-position rail into the sum of the even and odd Newton coefficients. At even d the two rails are free, and the highest original coefficient is the XOR of their highest coefficients. At odd d they share exactly that highest coefficient. Independent zero-position weights multiply across the rails. With memoization there are at most four width/degree combinations per recursion level, since repeated floor/ceiling halvings leave at most two values for each coordinate.

The exact cumulative number of ternary inputs extinct by depth d is

    F(n,d) = W_0(n,d)+W_1(n,d)−2^n+2^d.

The first all-zero parity row of a nonzero input parity tape coincides with integer extinction: its previous parity row is constant and thus entirely one, forcing each actual cell to be one. If the first all-zero row is empty there is no extra condition to prove. Zero initial parity instead requires the high-bit tape to lie in the same binary kernel. Subtract the 2^n lifts of zero parity and put back its 2^d qualifying lifts. This is the open analogue of the ring census.

## The last two nonempty rows

Under uniform ternary input, parity bits are independent with P(1)=1/3, so a parity check on w sites is satisfied with probability (1+3^(−w))/2. Let b_j=2^popcount(j). At d=n−1 the probability of zero parity is (1+3^(−b_(n−1)))/2. At d=n−2 it is (1+2·3^(−b_(n−2))+3^(−b_(n−1)))/4: the two rows have the same support size and their XOR is the next Pascal row. To obtain the actual extinction probability subtract (2/3)^n and add 2^d/3^n. In particular the last-nonempty extinction probability tends to 1/2 for widths n=2^k, but to 5/9 for n=2^k+1. Changing the width by one has a macroscopic effect through clipping alone.

This is uniform on synthetic ternary words, not a distribution statement for actual consecutive primes or for Gilbreath's first column.

```js
const out=(()=>{
const memo=new Map();
function W(n,d){
 const key=n+","+d;if(memo.has(key))return memo.get(key);
 let R;
 if(d===0)R=[2n**BigInt(n),0n];
 else if(d===1)R=[2n**BigInt(n),1n];
 else{
  const a=(n+1)>>1,b=n>>1,e=(d+1)>>1;
  const A=W(a,e),B=W(b,e);
  R=d%2?[A[0]*B[0],A[1]*B[1]]:[A[0]*B[0]+A[1]*B[1],A[0]*B[1]+A[1]*B[0]];
 }
 memo.set(key,R);return R;
}
function cumul(n,d){return W(n,d).reduce((x,y)=>x+y,0n)-2n**BigInt(n)+2n**BigInt(d);}
function brute(n){
 const H=Array(n+1).fill(0n);
 for(let k=0;k<3**n;k++){
  let t=k,r=Array(n);for(let j=0;j<n;j++){r[j]=t%3;t=Math.floor(t/3);}
  let d=0;
  while(r.some(Boolean)){r=r.slice(1).map((v,i)=>Math.abs(v-r[i]));d++;}
  H[d]++;
 }
 let seen=0n;for(let d=0;d<=n;d++){seen+=H[d];if(seen!==cumul(n,d))throw Error(n+":"+d);}
 return H.map(String);
}
for(let n=1;n<=9;n++)brute(n);
return {n6:brute(6),n9:brute(9),n67:[63,64,65,66,67].map(d=>String(cumul(67,d)))};

})();
if(JSON.stringify(out)!=="{\"n6\":[\"1\",\"2\",\"18\",\"40\",\"116\",\"160\",\"392\"],\"n9\":[\"1\",\"2\",\"50\",\"100\",\"476\",\"400\",\"1352\",\"2704\",\"5594\",\"9004\"],\"n67\":[\"7948342176464687578377384588081\",\"15896684353076949109344445589063\",\"24035786741936906928162686315271\",\"46927012210590550314029099347043\",\"92709463147897837085761925410587\"]}")throw Error("extinction ledger");
```
