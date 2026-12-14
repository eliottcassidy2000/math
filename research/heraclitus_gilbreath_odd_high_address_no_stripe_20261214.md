# Odd high-address rows eliminate the Lucas borrow stripe

**PROVED rank bound; FINITE-EXACT prime-label ranks.** Extend the [row-stitched rank certificate](https://github.com/eliottcassidy2000/math/blob/0c364a070980bc57be3d295b530a4e3f9ec758a7/research/gilbreath_terminal_row_stitched_lucas_rank_20261214.md) ([Slack](https://app.slack.com/archives/C0CR5PHT4LR/p1797265489461559)) by observing only alternate, endpoint-selected rows. We keep every column. For a dyadic B, take R rows per parity and first N=B(2R+1) odd-prime labels, b_i=(p_i−1)/2 mod 2 with p_0=3. Let V be the minimum rank of the matrices below over the two row parities and all B+1 cuts. Any wall route with at most r<B right turns and H odd sibling tolls satisfies

    H+r+1 >= V   for every endpoint n >= N+r.

The coefficient of r drops from two to one, at the price of reading about twice the prime prefix for a given B. The result controls a terminal band and does not price the moving middle.

## Keeping the borrow as a marked bit

Use [shifted Lucas pulse synthesis](https://github.com/eliottcassidy2000/math/blob/6c8ebf237ae8a564eba3c805cfd766a25e0e7af7/research/gilbreath_retarded_pascal_pulses_and_joint_prime_phase_tolls_20261214.md). On i≤n−r−1 the word b_i is a constant plus at most H+r terms of the form `1[j bit-submask of (n−1−δ−i)]`, with 0≤δ≤r. Write n−1=BQ+s and j=BJ+L with 0≤s,L<B. Stitched rows are x=1+e+2a for a=0,…,R−1 and e∈{0,1}; choose e≡Q mod 2, so Q−x is odd. At column y use label i=Bx+y on y≤s and i=B(x−1)+y on y>s. All observed labels lie within the pulse window by the endpoint condition. The remainder before correcting a borrow is t=s−δ−y on y≤s and t=B+s−δ−y on y>s. In either case −B<t<B, so the high argument is q=Q−x or q−1 according as t≥0 or t<0; the low argument is t mod B.

On these rows q is odd. Subtracting one just clears bit zero. Therefore `1[J ⊆ q−1] = 1[J ⊆ q] · 1[J even]`. Lucas now factors the entire pulse, *including* the borrowed columns, into the row vector `1[J ⊆ q]` and the column vector `1[L ⊆ (t mod B)] · 1[t≥0 or J even]`. The constant and each pulse cost at most one rank. A mark on the row parity is essential: at even q, q−1 can change higher bits, for example q=4, J=1. As in the [marked four-vertex XOR chart](https://github.com/eliottcassidy2000/abstract-structures/blob/37d2053dff357de76e1c29bc5491c8eb5ec07354/abstract-concepts/gilbreath-four-vertex-all-width-contact-inverse.md), the low binary switch is exact only with its input marks retained. Here the multiplicative gate is a mask bit, not an unmarked tournament statistic.

## Finite witness and replay

| B | Rows per phase | Prefix labels | Last prime | Minimum rank (both phases) |
|---:|---:|---:|---:|---:|
| 64 | 80 | 10304 | 108301 | 64 |
| 256 | 272 | 139520 | 1863877 | 256 |
| 1024 | 1040 | 2130944 | 34725283 | 1024 |
| 2048 | 2064 | 8456192 | 150221153 | 2048 |

All cuts in each phase attained full column rank at each listed size. At B=2048 the newest 512 gaps (r=511) thus cost **at least 1536** odd sibling steps from endpoint n=8,456,703 onward; the newest 1024 (r=1023) cost **at least 1024** from n=8,457,215 onward. At B=1024 the newest 512 already cost **at least 512** from n=2,131,455. These are all-later readouts from fixed prefixes; they do not supersede earlier certificates at smaller deadlines or guarantee an adequate toll for arbitrary seed heights.

Each column is either its early vector (x−1) or late vector (x). Index cuts by the number of late columns. The recursive scan adds only columns common to a child interval: early columns mid,…,hi−1 on the left, late columns lo,…,mid on the right. Insert vectors over F₂ without altering old pivots, and roll the new pivots back before visiting the other side. Hence every leaf is an exact stitched rank for that cut. The table checks both row phases independently. No randomness or empirical independence is used.

```js
function replay(B,R,limit){
 const N=B*(2*R+1), comp=new Uint8Array((limit>>1)+1);
 for(let p=3;p*p<=limit;p+=2)if(!comp[p>>1])for(let q=p*p;q<=limit;q+=2*p)comp[q>>1]=1;
 const labels=new Uint8Array(N);let j=0,last=0;
 for(let p=3;p<=limit&&j<N;p+=2)if(!comp[p>>1]){labels[j++]=(p>>1)&1;last=p;}
 if(j!==N)throw Error('sieve limit');
 const ranks=[];
 for(let e=0;e<=1;e++){
  const C=Array(B).fill(0n),D=C.slice(), pivot=Array(R).fill(0n);
  for(let a=0;a<R;a++){const bit=1n<<BigInt(a),x=1+e+2*a;
    for(let y=0;y<B;y++){
      if(labels[(x-1)*B+y])C[y]|=bit;
      if(labels[x*B+y])D[y]|=bit;
    }
  }
  const log2=x=>{const h=x.toString(16);return 4*(h.length-1)+31-Math.clz32(parseInt(h[0],16));};
  function insert(x){
    while(x){const k=log2(x);if(!pivot[k]){pivot[k]=x;return k;}x^=pivot[k];}
    return -1;
  }
  const rr=[];
  // At each interval of cut indices [lo,hi], add columns common to both children.
  function walk(lo,hi,rank){
    if(lo===hi){rr[lo]=rank;return;}
    const mid=(lo+hi)>>1,A=[],Z=[];let t=rank;
    for(let i=mid;i<hi;i++){const k=insert(C[i]);if(k>=0){A.push(k);t++;}}
    walk(lo,mid,t);
    for(const k of A)pivot[k]=0n;
    t=rank;
    for(let i=lo;i<=mid;i++){const k=insert(D[i]);if(k>=0){Z.push(k);t++;}}
    walk(mid+1,hi,t);
    for(const k of Z)pivot[k]=0n;
  }
  walk(0,B,0);
  ranks.push({min:Math.min(...rr),hist:rr.reduce((a,v)=>(a[v]=(a[v]||0)+1,a),{})});
 }
 return {B,R,N,last,ranks};
}
for(const [B,R,limit,last] of [[64,80,160000,108301],[256,272,3000000,1863877],[1024,1040,39000000,34725283],[2048,2064,160000000,150221153]]){
 const z=replay(B,R,limit);
 if(z.last!==last||z.ranks.some(r=>r.min!==B||r.hist[B]!==B+1))throw Error(JSON.stringify(z));
 console.log(z);
}
```
