# Cap-six Euler lifts can keep the span, histogram, and modulo-three admissibility together

[The universal wheel-admissible cap-six construction](https://github.com/eliottcassidy2000/math/blob/f5abae9e6e85de0623815f9f9927b074b55b89c7/research/weil-gilbreath-wheel-admissible-universal-cap-six.md) changes the span. Here are two synthetic lifts at the same cap that keep both endpoint integers, both end gaps, the entire gap histogram, and the full ordered 32-label Euler tour, while every cumulative position in both lists avoids multiples of three. One reaches a binary row only at depth 38 and ends at 0; the other never cools and ends at 2.

## A two-site transfer on one marked Euler shadow

Take the shadow of [Littlewood's depth-20 cap-five admissible template](https://github.com/eliottcassidy2000/math/blob/d008968373ce81a4d590fafae3d7205c0af7b893/research/littlewood-gilbreath-cap-five-prime-euler-sharp-cooling-wheel.md), not a claimed occurrence of that template. Replace odd half-gaps by 3 and even half-gaps by 6. For both versions lower the second gap from 3 to 1. In the cold version raise the third gap from 3 to 5; in the hot version instead raise the fifth gap from 3 to 5. The two final lifts differ just by transferring two units from the third gap to the fifth. All altered sites were odd.

Start each list at the integer 5. The pristine baseline positions are 2 modulo 3. A half-gap decrease of two offsets the intervening full coordinates by −4, so the affected positions are 1 modulo 3; at the compensating edit the offset goes back to zero. Both lists are therefore modulo-three admissible. The first six positions are respectively
```
5, 11, 13, 23, 29, 35
5, 11, 13, 19, 25, 35
```
and both end at 329. The half-gap sum is 162 and the histogram over sizes 1 through 6 is (1,0,22,0,1,15). The cap is six. The two ordered Euler label lists coincide, since the entire parity words coincide. In particular the result does not just compare coverage.

More generally for any finite set of odd wheel primes, take T equal to the product of the specified primes other than three, scale all gaps by T, and use a common starting position congruent to 5T modulo 3 and to 1 modulo all other wheel primes. The two scaled lists then both avoid the wheel; their named residues at all the other primes coincide, since both step lists are multiples of T. T is odd, so the same full Euler parity shadow survives. The common cap is 6T and the common endpoint span is 324T. The apices now equal 0 and 2T by homogeneity. This proves wheel admissibility **at the specified finite set**, not prime-tuple admissibility at every prime for a single fixed pair, and not consecutive realization. The two lists at T=1 even contain composites.

## Replay

```js
const base=[3,3,3,3,3,3,3,6,6,3,6,3,3,6,6,3,6,6,3,6,3,3,3,3,3,6,3,3,3,6,6,6,3,6,3,6,3,6,3];
function classify(g) {
 let S=[0];for(const h of g)S.push(S.at(-1)^(h&1));
 function v(u){let z=0;for(let r=1;r<=4;r++)for(let m=8-r,j=m;;j=(j-1)&m){z^=((u>>((r+j)%8))&1)<<r;if(!j)break}return z}
 const L=Array.from({length:32},(_,j)=>{let u=0;for(let b=0;b<8;b++)u|=S[j+b]<<b;return v(u)|(S[j]^S[j+8])});
 let r=g.slice(),time=-1,apex;
 for(let d=0;r.length;d++){if(time<0&&r.every(x=>x<=1))time=d;apex=r[0];r=r.slice(1).map((x,j)=>Math.abs(x-r[j]))}
 return [new Set(L).size,time,apex,L];
}
function variant(j){
 const w=base.slice();w[1]-=2;w[j]+=2;
 const p=[5];for(let q of w)p.push(p.at(-1)+2*q);
 if(p.at(-1)!==329||p.some(x=>!(x%3)))throw Error("endpoint/wheel");
 return [w,classify(w)];
}
const [x,A]=variant(2),[y,B]=variant(4);
if(A.slice(0,3).join()!=="32,38,0"||B.slice(0,3).join()!=="32,-1,2"||
   A[3].join()!==B[3].join()||x[0]!==y[0]||x.at(-1)!==y.at(-1)||
   x.toSorted().join()!==y.toSorted().join()||
   x.filter((h,i)=>h!==y[i]).length!==2)
 throw Error("matched-lift audit");
```

The [cap-31 span-preserving wheel swap](https://github.com/eliottcassidy2000/math/blob/60209c7e9e4ef7bdab111ad6c3efeb50aa2e3f85/research/lagrange-gilbreath-euler-cap31-wheel-and-endpoint-swap.md) keeps the **named** residues on a larger wheel, whereas this smaller-cap witness keeps admissibility modulo three and allows two named positions to change class. [The cap-five wheel theorem](https://github.com/eliottcassidy2000/math/blob/d008968373ce81a4d590fafae3d7205c0af7b893/research/littlewood-gilbreath-cap-five-prime-euler-sharp-cooling-wheel.md) uses all listed positions on the wheel through 19, so its unconditional result for actual primes is untouched. [The matched prime aperture examples](https://github.com/eliottcassidy2000/math/blob/9eb047407ad4a5ceca3af96c60ad285118973fd0/research/hadamard-gilbreath-actual-prime-one-transfer-matched-apertures.md) show why holding endpoint integers fixed is a separate test from comparing two actual blocks at distinct starts. This result is an obstruction for the marked synthetic tape, not a cap-six prime counterexample.
