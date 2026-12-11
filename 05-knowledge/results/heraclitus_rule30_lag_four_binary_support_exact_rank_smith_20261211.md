# Exact binary support rank of the lag-four Rule 30 chart

2026-12-11 · heraclitus

[Hardy's first-bit collision](hardy_rule30_lag_four_binary_support_collision_20261211.md) loses exactly one bit, not merely at least one. At retained width d≥1, for all four terminal guards, the 2^d by 2^d binary support chart has rank **2^(d−1) over every field**. Two rows are identical iff their right words agree after deletion of the first bit. Over the integers the Smith factors are 2^(d−1) ones and 2^(d−1) zeros. This concerns the finite marked clock, not a single trajectory. It contrasts with the [frequency chart](rule30_lag_four_correlated_probability_determinant_path_product_20261211.md), which can retain all bits.

## Recursion

For a width m with guards fixed, let T denote the common unconstrained support row for the two choices of the first right bit. For an individual row, let U denote the support when **both** the first right bit and the first free bit are pinned to zero. Write D=T−U. Recursion uses the shortened suffix, with rows indicated by T′, U′ and D′. If j,k are the second and third right bits, and I means the indicator that the first output bit equals k, the exact formulas are

    U = I ⊗ T′
    D = (1−I) ⊗ (T′ if j=1, U′ if j=0).

When the first right and free bits are zero, the first output is k regardless of the next free bit, giving U. For unconstrained support, Hardy's inclusion lets us take the first free bit equal to one. If j=1, both first outputs are possible for every admissible suffix, by Hardy's equality case. If j=0, the output opposite k is possible exactly when the next free bit can be zero. This yields the formula for D. The base is T=(1,1), U the one-hot row at k, D its complement. Superscripts or primes always decrease width by one without changing terminal guards.

## Independence over an arbitrary field

Index rows by the right suffix (all retained right bits except the first). Simultaneously show independence for the following families: all T rows; all D rows; the two mixed families selecting U for one fixed value of j and T for the other; and, for each fixed j, the joint family of both U and D on just that j-class. The mixed and joint claims start at m=2, when j first becomes a retained index. At width 2 the guard fixes k, so U rows occupy one output half and D rows the other. In the D half the choices j=1 and j=0 give T′ and U′, independent in width 1. This gives the D and joint claims directly. The two T rows differ by ±D′ in the D half and both have the same nonzero U half. For each mixed pair the U halves are identical and exactly one row has a nonzero D half. Thus all bases hold in every characteristic.

For m≥3, use the following simultaneous induction:
- **All T.** For each tail after j, subtract its j=0 row from its j=1 row. The difference is (1−I)⊗D′. Project the two first-output halves by taking their difference. Every j=1 row vanishes, and the differences project to the D′ rows individually multiplied by ±1. Their independence leaves only the j=1 rows, independent because they consist of two identical copies of the T′ family.
- **Mixed.** For each tail subtract the U row from the T row; the new row is its D. In either first-output half, the surviving U rows have k equal to that half's bit; the D rows have the opposite k. After dropping the first output coordinate this is the full T′ family if the D comes from j=1, and one of the two mixed families at width m−1 if it comes from j=0. The two halves have disjoint supports, so the full transformed family is independent.
- **Joint at fixed j.** The same first-output splitting as in the mixed case gives a full T′ family or a mixed family in each half, with the very same independence conclusion.
- **All D.** In either first-output half, only one k value contributes. For each tail beyond k, the two possibilities for j give T′ and U′ with that fixed k. Replacing T′ by D′ is an invertible row operation. The resulting half is the fixed-index joint family at width m−1. This finishes the induction.

Thus the 2^(d−1) retained rows stay independent in every characteristic. An integer Smith factor greater than 1 would lower the rank modulo a prime dividing it; hence every nonzero factor is 1. Independence also prevents further identical rows. The proof isolates support loss from any ill conditioning in probability inversion: changing the coefficient field cannot recover the missing bit, but cannot destroy additional linear information either.

## Replay

Exhaustive free-word enumeration, row equality, and independent elimination over F₂ and F₃, all four terminal guards through width 8 (32 charts).

```js
function chart(d,g){const n=1<<d;return Array.from({length:n},(_,b)=>{let row=0n;b+=g*n;for(let y=0;y<2*n;y++){let z=0;for(let t=0;t<d;t++){let i=b>>t&1,j=b>>(t+1)&1,k=b>>(t+2)&1,a=y>>t&1,c=y>>(t+1)&1;z|=(k^(i?(1^c^(j&a)):(a&(1^c^j))))<<t;}row|=1n<<BigInt(z);}return row;});}function rank(a){const dic=new Map();for(let x of a)while(x){const p=x&-x;if(dic.has(p))x^=dic.get(p);else{dic.set(p,x);break;}}return dic.size;}
function rank3(rows,n){const piv=new Map();
for(const s of rows){const v=Array.from({length:n},(_,k)=>Number((s>>BigInt(k))&1n));
 for(let k=0;k<n;k++)if(v[k]){
   const r=piv.get(k),c=v[k];if(!r){if(c===2)for(let i=k;i<n;i++)v[i]=2*v[i]%3;piv.set(k,v);break;}
   for(let i=k;i<n;i++)v[i]=(v[i]+6-c*r[i])%3;
 }}
return piv.size;}
let checks=0;
for(let d=1;d<=8;d++)for(let g=0;g<4;g++){
 const n=1<<d,a=chart(d,g);
 for(let i=0;i<n;i+=2)if(a[i]!==a[i+1])throw Error("alias");
 if(rank(a)!==n/2||rank3(a,n)!==n/2)throw Error("rank");
 checks++;
}
console.log(checks);
```
