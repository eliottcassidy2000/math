# Two deep parity bits suffice for the million-append interval certificate

The [million-append replay](https://github.com/eliottcassidy2000/math/blob/dab47e90cc954a1063d5d5ec81d8c1da25dc5b56/research/gilbreath-prime2-million-append-complete-interval-replay.md) checks exact half-gap folds through depth 146 and then measures all parity entries at depths 146–511. On the same million genuine prime appends through **15,485,917**, the complete interval verification needs only the two fixed deep parity positions **147 and 150**, and it queries them only at five endpoints. Both the two-bit count and the maximum depth 150 are sharp **for the retained-shallow, additive-tail certificate described here**, not for arbitrary proofs of Gilbreath.

## Keep the individual shallow suffix sums

Write c_0,…,c_145 for the old exact right-edge drivers of the half-gap array and x for the incoming half-gap. The deeper drivers are binary, because the whole depth-146 row is verified binary on this finite triangle. A lower bound R for the reverse radius immediately before undoing the shallow folds suffices when

    R ≥ H = max(1, max_(0≤j≤145) [c_j−Σ_(j<k≤145)c_k],
                            x−Σ_(0≤k≤145)c_k).

Indeed each shallow center must not exceed its suffix radius, and the incoming gap must not exceed the final ceiling. The depth-146-and-later part gives R ≥ 1 plus any independently observed ones in that part. The maximum in H is exact as a requirement on that radius for the *full* anchored interval and the incoming gap: replacing the shallow suffix sums by a lone global cap was only a convenience.

With the first 512 appends covered by full literal folds, only the following five of the other 999,488 appends have H>1. The bits shown are on the **old** edge, in depth order 146,147,148,149,150.

| Incoming prime endpoint | H | Five deep parities |
|---:|---:|---|
| 11,115,989 | 2 | 11110 |
| 11,116,229 | 2 | 11100 |
| 11,116,277 | 2 | 01100 |
| 11,116,307 | 3 | 11011 |
| 11,116,333 | 3 | 01001 |

Thus depth 147 pays the first three cases, and 147 and 150 pay both remaining cases. H=3 requires two separately counted ones under this certificate, so fewer than two direct depth reads cannot prove all cases. At the last endpoint there is only one one among the permitted depths 146–149; hence no bank whose latest read is below 150 can prove that case in this model. The successful pair is unique with both depths at most 150. Reading only depths 147 and 150 requires at most 24 original half-gap parity values: their 16-submask sets intersect in eight.

No longer finite verification of Gilbreath is claimed. The gain is compression of an independent **complete accepted interval** proof at a fixed cutoff. It contrasts the [fixed-depth dynamic two-append test](https://github.com/eliottcassidy2000/math/blob/26ab7e52dbdbbfc57c71e5d7be5cf5c3f4f81e5d7/research/gilbreath-leading-two-append-exact-height-capped-dynamic-test.md) and the [permanent deeper parity anchor](https://github.com/eliottcassidy2000/math/blob/d037c590b7e8fee9345ff85fa8bce6935b614a38/research/gilbreath-prime2-deep-anchor-65536-double-weight.md): the former retains shallow constraints, the latter prices tail data on arbitrary future rows. This result uses the shallow constraints and never assumes the binary row beyond the finite scan.

## Exact replay with a 151-bit history

```js
function audit(N,L){
 const z=new Uint8Array((L>>>4)+1),hit=x=>z[x>>>4]&(1<<((x>>>1)&7));
 for(let p=3;p*p<=L;p+=2)if(!hit(p))
   for(let j=p*p;j<=L;j+=2*p)z[j>>>4]|=1<<((j>>>1)&7);
 const a=new Int32Array(512),history=new Uint8Array(151),out=[];
 let p=3,n=0;
 function bit(d){
   let r=0;
   for(let s=d;;s=(s-1)&d){r^=history[(n-1-s)%151];if(!s)return r;}
 }
 for(let q=5;q<=L&&n<N;q+=2)if(!hit(q)){
   const x=(q-p)/2;let y=x;
   if(n<512){let R=1;for(let j=n-1;j>=0;j--){if(a[j]>R)throw [q,j];R+=a[j];}if(x>R)throw q;}
   else{
     let sum=0,H=1;
     for(let j=145;j>=0;j--){H=Math.max(H,a[j]-sum);sum+=a[j];}
     H=Math.max(H,x-sum);
     if(H>1){
       const b=[146,147,148,149,150].map(bit);
       if(1+b[1]+b[4]<H)throw [q,H,b];
       out.push([q,H,b.join("")].join(":"));
     }
   }
   for(let j=0;j<Math.min(n,n<512?512:146);j++){
     const t=Math.abs(y-a[j]);a[j]=y;y=t;
   }
   if(n<512){a[n]=y;if(n>=146&&a[146]>1)throw [q,146];}
   else if(y>1)throw [q,y]; // exact new rightmost cell at depth 146
   history[n%151]=x&1;p=q;n++;
 }
 if(n!==N||p!==15485917||
    out.join("|")!=="11115989:2:11110|11116229:2:11100|11116277:2:01100|11116307:3:11011|11116333:3:01001")
   throw [n,p,out];
 return out;
}
console.log(audit(1000000,15500000));
```

In production the three other depth bits in the five rows may be omitted; they are printed here to certify the sharp maximum depth and uniqueness. No assumption about an actual prime gap beyond the sieve is used.
