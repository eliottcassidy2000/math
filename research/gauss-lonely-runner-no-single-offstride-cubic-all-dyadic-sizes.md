# A single fixed cubic fails even off stride, at every widened 64-clock

The [64-phase no-two theorem](https://github.com/eliottcassidy2000/math/blob/18deef86b9a8c81c175170257baea5033d45720b/research/lonely-runner-64-phase-no-fixed-two-cubic-bank.md) gives a common characteristic-193 counterexample to any two named cubics. [Shannon's exact transfer](https://github.com/eliottcassidy2000/math/blob/3a25cbbc2a696a04b67c67f4e2fd8eae85a392d1/research/lonely-runner-strided-fixed-bank-exact-transfer.md) only needs strided tests. Here a dyadic relabeling makes an *arbitrary* single physical cubic project to at most two genuine short cubics, proving that one mask-independent cubic never suffices at any dyadic full length ≥64 at this characteristic. The adaptive theorem is unaffected, and this does not rule out two arbitrary off-stride cubics at larger sizes.

## Copied masks and the three carry corners

Write the long half-length as 32H with H a power of two. For a short sign word g with g_(j+32)=−g_j, copy it across all lanes: f_(Hj+r)=g_j for 0≤r<H. Long offsets a,b give in lane r the short offsets
```
A_r=floor((a+r)/H),   B_r=floor((b+r)/H).
```
At a primitive long root ζ, the long half-cubic is the sum over r of ζ^r times the short half-cubic at ζ^H with offsets (A_r,B_r). The singleton similarly copies. Both carry bits start at zero and jump once, so only a staircase of at most three short pairs can occur. Any pair with a repeated site modulo 32 is a signed singleton translate and needs no cubic test.

## Odd relabeling makes one corner free

If both offsets are multiples of H, only one short pair occurs. Otherwise choose one off-stride offset a. Write a=2^v a₀ with a₀ odd and 2^v<H. Multiply the time indices by any odd unit u satisfying u a₀≡1 mod (64H/2^v). The shift a becomes 2^v mod 64H under this permutation; the other shift can be arbitrary. Multiplying and changing the target from ζ to the corresponding primitive power is legitimate: the half-cubic at a primitive target is half of its full cyclic sum, and the full sum is simply permuted. The permutation is also legitimate at a prescribed root, by choosing the short witness at the adjusted root; every primitive 64th root has the no-two property by the same permutation argument on the short clock.

Now A_r is 0 or 1. Every lane with A_r=0 reads a singleton translate, since the first two factors coincide. In all remaining lanes B_r takes at most two consecutive values. There are therefore at most two genuine short tests. The 64-phase theorem supplies one short g killing the singleton and both tests. Copy g, then undo the odd relabeling to kill the prescribed physical cubic. This requires no inference from the failure of one modular reading to the continuous runner inequality.

The same carry argument without relabeling gives a separate joint restriction: a fixed menu of k arbitrary long cubics can probe at most 3k short translation classes on copied masks, or at most 2k if H=2. One cannot apply a different odd permutation to each long probe and still claim a shared witness for the whole bank.

## Exact structural replay (Node.js)

Checks the reduction after relabeling for every physical two-shift choice through H=16. The linked no-two verifier supplies the short counterexample for each of the reduced pairs.
```js
let checked=0;
for(const H of [1,2,4,8,16]){
 const M=32*H,N=2*M;
 const unit=Array(N);for(let a=1;a<N;a+=2)for(let u=1;u<N;u+=2)if((a*u)%N===1){unit[a]=u;break}
 for(let a=1;a<M;a++)for(let b=a+1;b<M;b++){
  let x=a,y=b;
  if(x%H===0&&y%H!==0)[x,y]=[y,x];
  if(x%H){const g=x&-x,u=unit[x/g];x=x*u%N;y=y*u%N;if(x!==g)throw Error("normalization");}
  const T=new Set;
  for(let r=0;r<H;r++){let A=Math.floor((x+r)/H)%32,B=Math.floor((y+r)/H)%32;if(A&&B&&A!==B)T.add([A,B].sort((a,b)=>a-b).join(","));}
  if(T.size>2)throw Error([H,a,b,...T]);
  checked++;
 }
}
if(checked!==173109)throw Error(checked);
```
