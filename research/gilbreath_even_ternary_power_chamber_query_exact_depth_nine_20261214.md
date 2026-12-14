# Even ternary powers have a smaller physical chamber budget through depth nine

The [exact mod-three chamber budget](https://github.com/eliottcassidy2000/math/blob/9545ec3ca89cc53037f5ad999dc30e658003a234/research/gilbreath_mod_three_exact_physical_chamber_read_budget_20261214.md) is \(2r-2\), including odd powers of 3. The even-exponent case is genuinely different: at every modulus \(3^{2a}\), \(a\ge1\), the exact budget is **\(r+1\) for \(3\le r\le9\)** (and 2 at \(r=2\)). Banks of genuine comparison chambers already work modulo 9 and can be reused at every even power. For arbitrary \(r\ge3\), the following lower bound holds even for adaptive reads:
\[
 \text{queries at }3^{2a}\ \ge\ r+\left\lceil \frac{r-1}{8}\right\rceil .
\]
Thus one extra read above rank is already impossible at depth ten. This decides agreement of symbolic apex squares; it is not a prediction of the prime chamber or of an orange height.

## Lower bound: on the all-one transcript, do not discard the mod-nine carries

It suffices to work modulo 9: for exponent \(2a\), scale inputs by \(3^{a-1}\) and their squares identify exactly with residues mod 9. For a primitive input modulo 9, universal squared agreement is precisely an endpoint axis. This follows by the previously proved comparison bank modulo 3 and its lift up the unit read, or by the lifting argument below with that bank. An input divisible by 3 has all squares zero mod 9.

Consider the deterministic all-one transcript at \(e_1\). Orient each row to make its first coefficient 1, which does not change a squared read. The rows on this transcript must have rank \(r\) modulo 3: otherwise a nonzero kernel vector \(v\) there gives \(e_1+3v\) the same transcript mod 9. Such \(v\) cannot be supported at the first endpoint, since all first coefficients are units, and the resulting input is not either endpoint axis. Take \(r\) independent rows from anywhere on the transcript; their matrix is invertible mod 9. Requiring their read values before squaring to be signs gives an \(r\)-dimensional sign cube of candidate inputs, all primitive.

Write the remaining \(k\) queries in this basis, with coefficient matrix \(A\) over \(\mathbf Z/9\); every row sum is 1 by the chosen normalization. A subset of signs flipped from all plus preserves **all remaining raw reads** at 1 when its column sum in \((\mathbf Z/9)^k\) is zero. There can be at most one nonempty such subset: only the four inputs \(\pm e_1,\pm e_r\) are universal square-one inputs (here \(r\ge2\)); the full subset cannot be zero if \(k\ge1\), and the two other subsets are complements, hence cannot both have zero sum. Also \(k=0\) is impossible for \(r\ge3\), since the rank-\(r\) cube has more than four corners. Delete one column from the exceptional nonempty zero-sum subset if it exists. The remaining sequence of at least \(r-1\) columns is zero-sum-free.

For a self-contained Davenport bound, in \(\mathbf F_3[(\mathbf Z/9)^k]\) write \(z_j=X_j-1\); then \(z_j^9=0\). Each factor \(1-X^v\) is in the augmentation ideal. A product of more than \(8k\) such factors is zero. On a zero-sum-free sequence the coefficient of the identity in that same product is one, since only the empty subset contributes. Therefore \(r-1\le8k\), as claimed. The argument is applied to the actual transcript and so does not assume queries were selected in advance.

## All-even-power lift

Suppose a fixed full-rank physical bank accepts only primitive endpoint axes modulo 9. Given exponent \(2a\), first strip a common factor \(3^b\) from the input. If \(2b\ge2a\) the squares all vanish. Otherwise the residual comparison exponent \(2a-2b\) is at least two. Reducing to mod 9 locates a primitive input on one endpoint mod 3. At that endpoint all physical coefficients are literally \(\pm1\) before reduction; normalize the signs there. The compared read values are congruent nonzero mod 3, so equality of their squares forces equality of the read values at the entire remaining precision. Full rank then gives exactly the same endpoint axis at that precision. Conversely an endpoint axis plainly passes every chamber. This is why a mod-nine bank need not also solve the smaller mod-three decision problem to solve **every even power**.

## Explicit physical banks

Each digit string is one row modulo 9. Rows for depths 4–9 below are exact certificates. At depth three use the four-read bank from the mod-three theorem, which lifts; depth two is trivial with the two physical rows.

| Depth | Read rows modulo 9 |
|---:|---|
| 4 | `1638 1338 1631 1188 1118` |
| 5 | `17741 17571 14678 14701 12001 17551` |
| 6 | `185068 182088 110018 110211 182288 165568 187018` |
| 7 | `1080108 1280808 1064378 1546228 1734308 1784678 1734521 1210628` |
| 8 | `11152741 13577761 11662831 11607361 11131661 18831111 18361631 14033688 12333881` |
| 9 | `172044071 153275471 170775721 127440201 177432831 177405001 148634301 155865401 127007478 116126881` |

For verification, a target row with first coefficient 1 and last coefficient a unit sign has a genuine chamber if one can recursively synthesize a predecessor \(b\) of length one less, beginning at 1, with each successive difference equal to the target interior entry up to sign. The last predecessor coefficient and the required last coefficient must both be \(\pm1\). By induction this follows exactly from the backwards difference construction; its prescribed strict signs are realizable by choosing sufficiently large cumulative parent offsets, as in the mod-three theorem. A modulo-nine chamber proof yields one fixed integer chamber for the lift to higher powers.

After choosing any invertible \(r\)-row subbank, express the extra row as \(u\) in that basis. In each of the displayed certificates there is a choice for which **exactly two** subsets of \(u\) sum to 0 modulo 9. Because the row sum is 1, complements give exactly two subsets summing to 1. Thus exactly four signs on the cube pass the extra squared read; they already include the four endpoint inputs. Any common unit square can be reduced to the square-one case by scaling the input by the inverse of its first read. If the common square is zero mod 9, full rank forces the input divisible by 3. This verifies exactly the intended test.

### Exact replay (JavaScript)

```js
const data=[["1638","1338","1631","1188","1118"],["17741","17571","14678","14701","12001","17551"],["185068","182088","110018","110211","182288","165568","187018"],["1080108","1280808","1064378","1546228","1734308","1784678","1734521","1210628"],["11152741","13577761","11662831","11607361","11131661","18831111","18361631","14033688","12333881"],["172044071","153275471","170775721","127440201","177432831","177405001","148634301","155865401","127007478","116126881"]].map(B=>B.map(w=>[...w].map(Number)));
const q=x=>(x%9+9)%9, memo=new Map();
function physical(c){
 if(c.length===1)return c[0]===1;
 if(c[0]!==1||![1,8].includes(c.at(-1)))return false;
 const key=c.join("");if(memo.has(key))return memo.get(key);
 let b=[1];
 function walk(j){
  if(j===c.length-1)return physical(b);
  for(let e of c[j]===0?[0]:[c[j],-c[j]]){
   b.push(q(b.at(-1)+e));if(walk(j+1))return true;b.pop();
  }
  return false;
 }
 const ans=walk(1);memo.set(key,ans);return ans;
}
function inverse(A){
 let n=A.length,M=A.map((r,i)=>r.concat(Array.from({length:n},(_,j)=>+(i===j))));
 for(let i=0;i<n;i++){
  let j=i;while(j<n&&M[j][i]%3===0)j++;if(j===n)return null;
  [M[i],M[j]]=[M[j],M[i]];
  let u=[0,1,5,0,7,2,0,4,8][M[i][i]];
  for(let l=i;l<2*n;l++)M[i][l]=q(M[i][l]*u);
  for(let j=0;j<n;j++)if(j!==i){let a=M[j][i];for(let l=i;l<2*n;l++)M[j][l]=q(M[j][l]-a*M[i][l]);}
 }
 return M.map(v=>v.slice(n));
}
for(let B of data){
 if(!B.every(physical))throw Error("nonphysical");
 let n=B[0].length,done=false;
 for(let k=n;k>=0;k--){
  let A=inverse(B.filter((_,j)=>j!==k));if(!A)continue;
  let u=Array.from({length:n},(_,j)=>q(B[k].reduce((s,x,i)=>s+x*A[i][j],0)));
  let z=0;for(let m=0;m<1<<n;m++)if(u.reduce((s,x,i)=>s+((m>>i&1)?x:0),0)%9===0)z++;
  if(z===2){done=true;console.log(n,u);break;}
 }
 if(!done)throw Error("rank or sign-cube count");
}
```

Archive routes: [append-only Fermat quotient probes](fermat_phase_append_only_quotient_and_local_one_error_20261214.md) price only physical added reads; [Paley odd-moment descent](../05-knowledge/results/cauchy_paley_coordinate_decoder_and_signed_trace_descent_20261211.md) keeps the unit sign before descending the squared read; [circulant Boolean degree](../05-knowledge/results/circulant_boolean_degree_20261020/BOOLEAN_DEGREE_BOUNDARY.md) motivates an augmentation-ideal obstruction when the visible finite report is much smaller than its hidden preimage.
