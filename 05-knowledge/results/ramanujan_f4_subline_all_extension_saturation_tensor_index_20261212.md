# F4 sublines in every binary extension: exact saturation and gluing index

[Cauchy's prime-subline law](https://github.com/eliottcassidy2000/math/commit/7cf8eb5e925e235dbe03c4feec7701c07c7076d5) shows one digit of incidence saturation. In a full **nonprime** F4 subline there are genuinely order-four incidence defects. They have an exact all-extension formula, obtained by compressing to three active F4 coordinates. This extends the [F16 Hermitian calculation](ramanujan_f16_direction_gluing_hermitian_cross_ratio_20261212.md).

Let Q=4^e, e≥2, and take either four or all five directions of an F4 subline in F_Q². Write H for the integer level-set incidence span including constants, and K for its saturation. Then
```
K/H ≅ C₂^a × C₄^b
```
with the following exponents, where binom(e,j)=0 for j>e:
```
four directions:  a=2e+2 binom(e,2),                  b=2e;
five directions:  a=2e+4 binom(e,2)+2 binom(e,3),     b=5e+2 binom(e,2).
```
The total-sum gcd of K is Q in either case. Hence the **direction-gluing index** is exactly
```
                    2^[2e(1+k(Q−2)) − 2(a+2b)].
```
For all five directions in F64², for instance, the incidence quotient has 20 order-two and 21 order-four factors, and the gluing index is 2^1742. The formula is for the full incidence saturation group and the *order* of the gluing group; it does not assert the individual gluing factors for every e.

## Integer compression along the subfield coordinates

Choose an F4-basis of F_Q. Both x and y have e F4 coordinates, and each marked form with F4 coefficients acts independently on the e pairs (x_j,y_j). An integer function of an extension-field label has an integer anchored expansion by subsets J of active coordinates, using successive subtraction of the value at zero. Every J-summand vanishes when any active label is zero. Do the same expansion on the board by the coordinate pairs, anchored at (0,0). Pullback of the J-summand lands in the same J on the board, because each form sends (0,0) to 0.

Thus the integer synthesis matrix, with constants separated, splits as a direct sum of **one fixed block per active size t, repeated binom(e,t) times**. In this block the source is k copies of the 3^t nonzero-label indicator tensors, and the target is the 15^t nonzero coordinate-pair tensors. All basis changes here are integer and invertible. Saturations and their quotients therefore split as well.

There can be only two saturation digits in any block. For a rational normalized profile whose synthesis is integer, restrict x,y to (u v,u w), with v,w∈F4 and u a fixed nonzero extension label. Sum on the affine line where one selected form equals a∈F4 and subtract the sum for zero. All other forms contribute the same sums on both lines, so 4h_i(ua) is an integer. Varying u tests every label. The constant is itself an integer by evaluating at the origin. This applies on the t-coordinate board and hence to each of its active blocks.

## Why only t=1,2,3 need a calculation

Work mod 2 and extend scalars to F4, which does not change rank. In each active coordinate a normalized label function has polynomial degrees 1,2,3. For any degree tuple, expand the powers of the forms in the two board variables, independently in each coordinate. Different degree tuples have independent monomial spaces; each degree remains below four in each variable. The coefficient evaluations on slopes s∈F4 are powers s^r, with r obtained by choosing a submask of the available binary digits across these polynomial degrees. The first and last choices (no digits, all digits) give two rows independent of each other and of the intermediate rows: at slope zero and infinity they give distinct endpoint coordinates. A nonempty proper submask vanishes at both endpoints and gives a multiplicative character on the three nonzero slopes. Distinct residues mod 3 give independent such rows.

If t≥4 there are at least four available digits across the blocks. Every selected digit contributes either 1 or 2 mod 3. If both types occur, the singletons give 1,2 and a mixed pair gives 0; all are proper submasks. If they are all one type, proper subsets of sizes 1,2,3 give the same three residues. It follows that all five direction columns are independent in every degree tuple, hence any four are too. So there is no saturation at t≥4.

The small active blocks give the following directly replayed results. Here g_t is the gcd of the totals in the saturated active block on its own t-coordinate board.

| Marked | Active coordinates t | Order-2 factors | Order-4 factors | g_t |
| --- | ---: | ---: | ---: | ---: |
| four | 1 | 2 | 2 | 4 |
| four | 2 | 2 | 0 | 16 |
| four | 3 | 0 | 0 | 64 |
| five | 1 | 2 | 5 | 1 |
| five | 2 | 4 | 2 | 16 |
| five | 3 | 2 | 0 | 64 |

At higher t, no enlargement occurs, and every column total is 4^t. On the full board the totals for an active block are multiplied by 16^(e−t), because the unused board pairs supply that many copies. The constant contributes Q², and the resulting gcd is Q for e≥2. Multiplying the contributions to K/H by binom(e,t) gives the displayed all-depth multiplicities. Finally apply the [saturated incidence Gram index formula](ramanujan_direction_gluing_discriminant_gram_compression_20261212.md) with ambient dimension two. At e=2 it gives precisely the previously computed indices 2^200 and 2^220. This is a finite-field extension result, not an ordinal overlap or a construction of an absolute shtuka.

## Arbitrary fixed subfield size: finitely many active block types control every extension

The compression holds more generally for any subfield F_R, R=p^a, and any fixed bank of projective directions on that subline. In F_(R^e), let B_t be the saturation quotient of the anchored t-coordinate block over F_R. Then the whole incidence saturation is the direct sum of B_t with multiplicities binom(e,t), and **B_t vanishes for t≥R**. Each B_t is killed by R, by the same affine-slice averaging. Thus one need only calculate the R−1 fixed blocks, irrespective of the extension degree.

To prove the cutoff, take one available base-p digit from each active coordinate in a polynomial-degree tuple. Every such digit is a power of p and hence a unit in Z/(R−1). Choose R−2 digits; their subset sums already fill Z/(R−1), because adding a unit to a proper subset cannot leave that subset invariant and therefore increases its size by at least one. All nonzero residues are now achieved by nonempty submasks. To achieve zero nontrivially as well, use one more digit together with a subset giving its negative. Keep one further digit unused, so every chosen submask is proper. These R−1 independent multiplicative-character rows, plus the two endpoint rows, separate the full subline. For R=2 the same conclusion simply uses one chosen and one unused digit. The higher blocks are therefore independent modulo p and cannot have p-primary saturation.

For e≥R, the total-sum gcd is R^e. Indeed each small active block has denominator at worst R and unsaturated column totals R^t; extension multiplies the totals by R^(2e−2t), making them divisible by R^e when t<R≤e. Each larger block is unsaturated and obeys the same divisibility, and the all-active indicator achieves R^e. Thus for any fixed marked subline bank, the eventual  p-adic log of its gluing **index** has the same universal leading incidence term as before with a correction given by the finite binomial sum of the log sizes of B_t. This does not discard the relation pairing needed for individual gluing factors.

## Replay

The two independent eliminations below audit the six active blocks: Smith reduction mod 8 for the two saturation depths, and iterative mod-2 saturation for the actual gcd of the integer totals. No F64² board matrix is required.

```js

function calc(k,t){
 const mul=(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&4)a^=7;}return z;};
 const S=k===5?[0,1,2,3,4]:[0,1,2,4];
 const N=15**t,m=k*3**t,M=8,md=x=>(x%M+M)%M;
 const row=(i)=>{
  const A=new Uint8Array(m);let a0=i;
  const v=Array.from({length:t},()=>{let j=a0%15+1;a0=(a0/15|0);return [j%4,j/4|0];});
  for(let s=0;s<k;s++){
   let h=0,base=1;
   for(const [x,y] of v){
    const z=S[s]===4?x:mul(S[s],x)^y;if(!z){h=-1;break;}h+=base*(z-1);base*=3;
   }
   if(h>=0)A[s*3**t+h]=1;
  }return A;
 };
 const A=Array.from({length:N},(_,i)=>row(i));
 const h=[0,0,0];const val=x=>!x?3:x%2?0:x%4?1:2;
 for(let j=0;j<m;j++){
  let a=-1,b=-1,r=3;
  pick:for(let i=j;i<N;i++)for(let l=j;l<m;l++){const z=val(A[i][l]);if(z<r){a=i;b=l;r=z;if(!z)break pick;}}
  if(r===3)throw Error(["rank",j,m]);
  h[r]++;[A[a],A[j]]=[A[j],A[a]];
  for(let i=0;i<N;i++)[A[i][b],A[i][j]]=[A[i][j],A[i][b]];
  const d=2**r,u=A[j][j]/d;let w=1;while(md(u*w)!==1)w++;
  for(let i=j+1;i<N;i++)if(A[i][j]){
    const v=A[i][j]/d*w;
    for(let l=j;l<m;l++)A[i][l]=md(A[i][l]-v*A[j][l]);
  }
 }
 return h;
}

function satG(k,t){
 const mul=(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&4)a^=7;}return z;};
 const S=k===5?[0,1,2,3,4]:[0,1,2,4];
 const N=15**t,m=k*3**t,M=8,md=x=>(x%M+M)%M;
 const row=(i)=>{
  const A=new Uint8Array(m);let a0=i;
  const v=Array.from({length:t},()=>{let j=a0%15+1;a0=(a0/15|0);return [j%4,j/4|0];});
  for(let s=0;s<k;s++){
   let h=0,base=1;
   for(const [x,y] of v){
    const z=S[s]===4?x:mul(S[s],x)^y;if(!z){h=-1;break;}h+=base*(z-1);base*=3;
   }
   if(h>=0)A[s*3**t+h]=1;
  }return A;
 };

 function get(R){
  let j=0;const piv=[];
  for(let k=0;k<m;k++){
   const a=R.findIndex((row,i)=>i>=j&&row[k]);if(a<0)continue;
   [R[j],R[a]]=[R[a],R[j]];
   for(let i=0;i<R.length;i++)if(i!==j&&R[i][k])for(let l=k;l<m;l++)R[i][l]^=R[j][l];
   piv.push(k);j++;
  }
  if(j===m)return null;
  const f=Array.from({length:m},(_,i)=>i).find(i=>!piv.includes(i)), v=Array(m).fill(0);v[f]=1;
  piv.forEach((k,j)=>v[k]=R[j][f]);return [f,v];
 }
 const B=Array.from({length:N},(_,i)=>Array.from(row(i)));
 const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);let count=0;
 while(true){
  const w=get(B.map(row=>row.map(x=>x&1)));if(!w)break;
  const [f,u]=w;
  for(const a of B){const b=u.reduce((s,j,k)=>s+j*a[k],0)/2;if(b%1)throw Error("lift");a[f]=b;}
  count++;
 }
 const g=Array.from({length:m},(_,j)=>B.reduce((a,w)=>a+w[j],0)).reduce(gcd,0);
 return [count,g];
}

const a=[4,5].map(k=>[1,2,3].map(t=>calc(k,t)));
const b=[4,5].map(k=>[1,2,3].map(t=>satG(k,t)));
if(JSON.stringify(a)!=="[[[8,2,2],[34,2,0],[108,0,0]],[[8,2,5],[39,4,2],[133,2,0]]]")throw Error(JSON.stringify(a));
if(JSON.stringify(b)!=="[[[6,4],[2,16],[0,64]],[[12,1],[8,16],[2,64]]]")throw Error(JSON.stringify(b));

```
