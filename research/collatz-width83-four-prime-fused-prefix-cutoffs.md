# Four-prime fusion reaches prefix 75 on the second fixed-count tape

Intersect the two [linked suffix gates and the exact dyadic guard](https://github.com/eliottcassidy2000/math/blob/8103fb80f6d8f1e75625f3f460f1568c363f8d57/research/collatz-fixed-ascent-83-shortest-two-prime-prefix-vetoes.md) with [Lagrange's dyadic-only phase gates at 131071 and 51199](https://github.com/eliottcassidy2000/math/blob/ac44c8e400a6e98ef3fc556376e5bc8c32949c54/research/collatz-fixed-83-residual-sharp-prime-and-dyadic-carry-prefilter.md). This leaves the following sharp cutoff grid for this relaxation.

| Final odd count | First tape | Second tape |
|---|---|---|
| 54 | depth 78; previous suffix 001011 | depth 75; previous suffix 101101011 |
| All meeting the slope bound | depth 79; previous suffix 01000 | depth 79; previous suffix 01011 |

The gain is asymmetric. At depth 75 the second fixed-count prefix has 28 formal completions; two pass the exact dyadic guard, but neither passes the four-prime intersection. At depth 74 there are 84 completions and seven clear the dyadic guard; two pass the four primes. Thus the surviving exponent marks cannot simply be converted into a promise of a uniform gain for every prefix or count profile. The witnesses are only passes of the relaxation, not integer joins; the overall length cap does not change.

Replay: insert the following in the linked replay immediately after the definition of the array `pow3`. Replace its last leaf condition by `if(G1(h,c)&&G2(h,c)&&check(B2,83,h,c)[2])`.

~~~js
function simple(p,d,ys){
 let sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 const q=BigInt(p);return (h,c)=>{
 const H=pow3[h],ca=27n*(2n**83n+H),co=c-7n*H,F=16n*H*P;
 const u=Number(v_mod(F*8n*J*ca,q)),v=Number(v_mod(F*(ca*K+16n*co*P),q));
 return ys.some(y=>sq[(u*y+v)%p]);};
}
const G1=simple(131071,131072,[70302,92265]),G2=simple(51199,51200,[16494,10296]);

~~~
