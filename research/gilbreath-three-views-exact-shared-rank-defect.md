# Three marked views constrain the full-block rank defect

The [one missing direction](https://github.com/eliottcassidy2000/math/blob/c9f77567f6310506d7047c97a38f1c245bedbdc9/research/gilbreath-whole-width-steinhaus-rank-before-the-ragged-block.md) and the [recursive ranked exterior](https://github.com/eliottcassidy2000/math/blob/2319a4d548c228036e34ef03274aa105b9142d23/research/gilbreath-sierpinski-ranked-exterior-collar.md) leave open whether two views of the same complete window can lose unrelated coordinates. Splitting complete width-P blocks into alternating pairs gives an exact negative answer.

Let B be the marked degree-s Newton polynomial in the terminal coordinate, put s=2PH+n0 with 0≤n0<2P, and form the actual corrected terminal bits. Group each complete 2P-block into two length-P rows x_q and y_q (0≤q<H). Define three P-column matrices by rows x_q, y_q and x_q+y_q over F₂. The last of these is the exact age-P Rule 90 read on the first half, since P is a power of two. Keep all three marks; the paired row (x,y) is the fourth object, not a fourth independent signal.

For a residue u<2P, Lucas makes B(2Pq+u) a Newton polynomial in q of degree ≤H. Write it as I(v_u)+α_u binom(q,H) with v_u the complete terminal column and I interpolating on q=0,…,H−1. This uses one **common** direction across the pair of rows. Let a and b be the P-coordinate coefficient vectors on the two halves, so the mixed phase has coefficient a+b. Whenever actual anchored rows span F₂^P separately in all three views, each terminal matrix has nullity at most one. If a view is deficient, its unique nonzero null vector must pair to 1 with its coefficient vector (a, b, or a+b respectively). In particular:
- The three deficient views cannot all lose the same nonzero vector, because its first two coefficients would sum to zero.
- If the two pure views lose the same vector, the mixed view retains it. Equivalently, whenever any two deficient views have equal kernel, the third does not have that kernel.
- If the three views share a common annihilator at all, a, b and a+b would all pair to 1 with it, which is impossible. Thus the stacked pure terminal matrices already have full column rank, even without demanding full anchored width 2P.

This is the four-vertex XOR gluing test on **linear relations**, not on whether a residue is present. It gives a directional certificate that survives repeated comparison; it does not force any single view to have rank P.

## Actual prime-prefix receipt

At P=256 the three anchored views have full rank in every alignment modulo 512. The exact maximum required prefix is 135373 bits. Hence every hypothetical first failure at depth at least 135373 obeys the common-kernel exclusion above, independently of its ordinary larger-parent route. Any evaluation at a shifted block index only changes the sampling of the common Newton term; the rank argument is unaffected. This is a finite certificate for a structural constraint on all later hypothetical first failures, not a computational verification of the wall.

```js
const P=256,R=P+40,N=P*(2*R+4),cap=Math.ceil((N+2)*(Math.log(N+2)+Math.log(Math.log(N+2))+2)),c=new Uint8Array(cap+1),b=[];
for(let p=3;p*p<=cap;p+=2)if(!c[p])for(let i=p*p;i<=cap;i+=2*p)c[i]=1;
let last=3;for(let p=5;p<=cap&&b.length<N;p+=2)if(!c[p]){b.push(((p-last)/2)&1);last=p;}
if(b.length!==N||last!==2052899)throw Error("prime receipt");
const sh=Array.from({length:P},(_,i)=>1n<<BigInt(i)), A=Array(N-P+1);
for(let i=P-1;i>=0;i--)A[0]=(A[0]??0n)*2n+BigInt(b[i]);
for(let i=1;i<A.length;i++)A[i]=(A[i-1]>>1n)|(b[i+P-1]?sh[P-1]:0n);
let worst=[0];
for(let a=0;a<P;a++)for(let type=0;type<4;type++){
 let piv=Array(P).fill(0n),rank=0,q=0;
 for(;q<R&&rank<P;q++){
  const start=a+(2*q+(type&1))*P;
  let x=A[start];if(type&2)x^=A[start+P];
  for(let j=P-1;x&&j>=0;j--)if(x&sh[j]){if(piv[j])x^=piv[j];else{piv[j]=x;rank++;break;}}
 }
 if(rank<P)throw [a,type,rank];
 const raw=a+(2*(q-1)+(type&1)+1+Boolean(type&2))*P;
 if(raw>worst[0])worst=[raw,a,type,q];
}
if(worst.join()!=="135373,205,2,264")throw worst;
console.log(worst);
```
