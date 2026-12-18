# Every marked cap-three lift of the single left gate

For T≥2 put a single gate 1 at the left endpoint, followed by T−1 zeros. Prescribe initial height parities p_0,…,p_T. The [fixed-parity many-peak example](https://github.com/eliottcassidy2000/math/blob/0068c54d478b3779c3906f1d857e47e39fcf47e9/research/gilbreath-cap3-fixed-parity-unbounded-peak-support.md) uses one specific parity word. Here all 2^(T+1) words can be classified.

**Exact test.** Take the two length-T windows of the parity word and apply the order-(T−1) Pascal XOR to each. A hot cap-three lift exists iff both XORs equal 1. In that case there are exactly two lifts: the positive-index heights are forced to be h_i=3p_i for every i≥1, and h_0 is either p_0 or p_0+2. The fewest hot starting inputs is the Hamming weight of (p_1,…,p_T).

## Why there are exactly two lifts

The gate row remains a single one at the left at every step. The final gate gives a hot output only for parents 1 and 3 in either order. The left parent has seen an active gate at its preceding step, since T≥2, so its height is at most two; it must be 1. The right parent lies above the entirely ungated cone of initial heights h_1,…,h_T and must attain the full maximum 3.

For an ungated cone of cap M, attaining M forces every input to be 0 or M. Induct on the cone depth: one parent attains M and its cone fixes all but one initial endpoint to extrema. The other parent has value zero. In its cone, the last free endpoint x propagates through one boundary cell at each row, whose other parent is always 0 or M, so that cell is x or M−x until the final zero; hence x also is extreme. On such a cone the whole evolution is the scaled Pascal XOR. This proves the necessity of h_i=3p_i for i≥1 and of the right parity check. The left parity is its ordinary Pascal XOR under any gate (the integer update differs from absolute difference only by an even subtraction), and an odd height of at most two is 1. Hence both parity checks suffice. The first height has no effect beyond its parity.

## Distribution of the minimum support over marked words

Write s=2^popcount(T−1), the size of the Pascal support in the right length-T window. The right test asks for odd weight on those s positions, and the left test then solves uniquely for p_0 because its coefficient is 1. Consequently exactly 2^(T−1) marked words lift. Their minimum-support generating polynomial is

    (1+z)^(T−s) [(1+z)^s − (1−z)^s]/2.

The largest minimum support is T−1, realized by exactly s marked words (omit one right-side site in the support; s is even). For dyadic T, s=T and the support histogram is exactly the odd binomial coefficients. At T=8 there are 8,56,56,8 marked words requiring 1,3,5,7 peaks respectively. This quantifies the difference between an unrestricted one-peak lift and a parity-constrained lift; neither asserts a realization on actual prime gaps.

```js
function apex(T,a){a=a.slice();for(let n=T;n>0;n--){
 a[0]=Math.abs(Math.abs(a[0]-1)-Math.abs(a[1]-1));
 for(let j=1;j<n;j++)a[j]=Math.abs(a[j]-a[j+1]);
}return a[0];}
for(let T=2;T<=9;T++){
 const S=Array.from({length:T},(_,i)=>i).filter(i=>(i&(T-1))===i);
 const H={};let lifts=0;
 for(let w=0;w<4**(T+1);w++){
  const h=Array.from({length:T+1},(_,i)=>(w>>(2*i))&3),p=h.map(x=>x&1);
  const good=[0,1].every(j=>S.reduce((v,i)=>v^p[i+j],0)===1)
    && h.slice(1).every((v,i)=>v===3*p[i+1]);
  if((apex(T,h)>1)!==good)throw Error('marked lift');
  if(good){lifts++;const k=p.slice(1).reduce((a,b)=>a+b,0);H[k]=(H[k]||0)+1;}
 }
 if(lifts!==1<<T)throw Error('lift count');
 if(H[T-1]!==2*S.length||H[T])throw Error('maximum support');
}
```
