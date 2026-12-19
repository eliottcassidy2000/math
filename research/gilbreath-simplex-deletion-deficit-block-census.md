# Exact deficit census for simplex deletion-block budgets

The [exact simplex packing rule](https://github.com/eliottcassidy2000/math/blob/a3e824ad945aa6fed4c39afb0f7d7fa5ac00d1aa/research/gilbreath-reporting-exact-simplex-block-packing.md) tells whether one specified binary deficit fits. The distribution over **all** deficits has a closed generating polynomial. In dimension seven the 64 deficits need 0,1,2,3 blocks in counts **1,21,30,12**. Hence two available blocks suffice for 52 of 64 residues, even though three blocks are necessary in the worst case. This counts opportunities for the deletion construction, not the optimal lengths of all binary codes.

Let h=floor(k/2), b=k−1−h, and C_k(z)=Σ z^B over the 2^(k−1) binary deficits, with B the minimum number of packed deletion blocks. Then

    C_k(z) = 1 + (2^h−1)z
             + sum_(j=0)^(b−1) z(1+z)^j [2^(j+1) + (2^h−2^(j+1))z].

The empty-large part has either no deletions or one block of small deletions. Otherwise take the smallest large dimension m and set j=k−1−m. The higher large dimensions independently contribute (1+z)^j; dimension m uses its own block. The complement of the m-space has dimension k−m=j+1, hence exactly 2^(j+1) small subsets fit in a large block without opening another. Every other small subset uses precisely one more. This partitions the deficits.

## Exact and limiting consequences

* For even k=2h, precisely 2^(h−1) of the deficits need the maximum h blocks. They contain all h−1 large dimensions and the largest small dimension h.
* For odd k=2h+1 with h≥1, precisely 3·2^(h−1) deficits need h blocks. Either they contain all h large dimensions (any small subset), or omit only the smallest large dimension and include the largest small dimension. For k=3 this also includes the case with no large dimension left. The degenerate k=2 maximum count is one.
* For a uniform deficit and a nonempty large part, the probability of needing an additional block, counted unconditionally over all deficits, is

      1 − 2^(−b) − 2(4^b−1)/(3·2^(h+b)).

  The third term counts hostable small subsets in all nonempty-large cases: for a given j it contributes 2^j·2^(j+1). As k grows, the extra-block probability tends to **2/3 in even dimensions but 1/3 in odd dimensions**.
* B equals a Binomial(b,1/2) large-block count plus a bit. Therefore the leading fluctuation scale is sqrt(b)/2 and the normalized distribution tends to a standard normal. The exact constant offset in the mean is the extra-block probability above plus (2^h−1)/2^(h+b), for a nonempty small subset when all large dimensions are absent.

A code with s available simplex blocks reaches the advertised Griesmer deletion length at exactly the deficits counted by the coefficients through z^s. This is a constructive, distance-residue count for the reporting reduction, not a new coding lower bound.

```js
const d=(()=>{
function census(k){
 const h=k>>1,b=k-1-h,p=Array(b+2).fill(0n);p[0]=1n;p[1]+=(1n<<BigInt(h))-1n;let row=[1n];
 for(let j=0;j<b;j++){
  const hosted=1n<<BigInt(j+1),loose=(1n<<BigInt(h))-hosted;
  for(let i=0;i<row.length;i++){p[i+1]+=hosted*row[i];p[i+2]+=loose*row[i];}
  const q=Array(row.length+1).fill(0n);row.forEach((v,i)=>{q[i]+=v;q[i+1]+=v;});row=q;
 }
 return p;
}
let checks=0;for(let k=2;k<=16;k++){
 const h=k>>1,b=k-1-h,p=Array(b+2).fill(0n);
 for(let d=0;d<(1<<(k-1));d++){
  let big=0,min=0;
  for(let i=h;i<k-1;i++)if(d>>i&1){if(!big)min=i+1;big++;}
  const sm=d&((1<<h)-1),t=big?big+(sm>=(1<<(k-min))):+(sm>0);
  p[t]++;checks++;
 }
 if(p.join()!==census(k).join())throw Error(k);
}
return {checks,k7:census(7).map(String),k8:census(8).map(String)};
})();
if(d.checks!==65534||d.k7.join()!=="1,21,30,12,0"||d.k8.join()!=="1,29,54,36,8")throw Error("census");
console.log(d);
```
