# Six fixed signed shell reads are sharp at every triangular dimension m≥10

The [six-read complement-bank theorem](https://github.com/eliottcassidy2000/math/blob/299f970268d010e404347466090d6af0709fba72/research/krawtchouk-six-fixed-complement-pair-one-error-shell-reads.md) establishes all triangular dimensions except possibly odd squares m for which 3m−2 is also a square. In that remaining class use **{0,1,4,7,m−1,m}**. It has distance at least three for every shared nonzero signed amplitude. It is not necessary to decide which dimensions satisfy both square conditions.

As in the original theorem, write u=m−2j, ε=(−1)^j. Up to known, nonzero degree normalizations the four exterior reports are a, au, εau, εa, and the two interior ones are a P₄(u), a P₇(u) with P_d=d!K_d. Since m is odd, every u is odd and in particular nonzero. Distinct amplitudes at the same u already disagree on all four exterior reports. For distinct u,v with opposite ε, the exterior reports disagree on at least two slots. To have exactly two disagreements the amplitudes must be equal or opposite and v=−u. Then the odd interior read distinguishes equal amplitudes, and the even one distinguishes opposite amplitudes: neither degree 4 nor degree 7 has a noncentral zero on an odd square triangular cube, by the [quartic classification](https://github.com/eliottcassidy2000/math/blob/378815c3e28be43b37169393d5e0720f3027797c/research/krawtchouk-quartic-triangular-shell-unique-five-blind-slots.md) (its only triangular hole is at nonsquare 66) and the [degree-seven classification](https://github.com/eliottcassidy2000/math/blob/783f2322262d19125726f205057606c1c5cee3cf/research/krawtchouk-triangular-shell-six-seven-rigidity.md).

## Same shell parity: the quartic alone supplies the third difference

If ε is equal, u≡v mod 4. If both exterior groups differ there are already four differences, so consider the other cases. Write P₄(u)=u⁴−A u²+B, A=6m−8, B=3m(m−2), and H=u²+v², w=uv.

1. If the constant exterior group agrees, the amplitudes agree. Since m is odd and ε agrees, the distinct addresses cannot be reflections. A tie on the quartic would force H=A. Modulo 16, odd squares give H=2 or 10, whereas an odd square m gives A=14.
2. If the linear exterior group agrees, equality of the quartic would imply P₄(u)/u=P₄(v)/v. Dividing by u−v gives w(H+w−A)=B. Now w≡1 mod 4, H≡2+8t and w²≡1+8t mod 16 for some bit t; the latter two identities follow by multiplying the odd squares u²,v². Thus the left side is
```
w² + w(H−A) ≡ 1+8t + w(4+8t) ≡ 5 mod 16,
```
whereas B≡13 since m≡1 or 9 mod 16. No tie is possible.

Thus every distinct pair of hypotheses differs in at least three reports. The lower bound from the [original bank theorem](https://github.com/eliottcassidy2000/math/blob/299f970268d010e404347466090d6af0709fba72/research/krawtchouk-six-fixed-complement-pair-one-error-shell-reads.md) remains: equal and opposite signed amplitudes on reflected shells require three odd and three even weights. This completes the sharp six-read result for arbitrary fixed distinct weights at every triangular m≥10, in the same nonzero shared signed-amplitude model. There is no claim about uncalibrated amplitudes per weight, unlabeled tournaments, or Gilbreath's prime-2 wall.

```js
for(const m of [1,9])for(let u=1;u<16;u+=2)for(let v=1;v<16;v+=2){
 if((u-v)%4)continue;
 const A=6*m-8,B=3*m*(m-2),H=u*u+v*v,w=u*v;
 if((H-A)%16===0||(w*(H+w-A)-B)%16===0)throw Error([m,u,v]);
}
```
