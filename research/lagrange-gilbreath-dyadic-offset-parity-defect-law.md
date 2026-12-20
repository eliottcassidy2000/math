# Exact dyadic-offset parity-defect law

The [adjacent-swap observation](https://github.com/eliottcassidy2000/abstract-structures/blob/69b68a471cd70e188fe76bcd05445ca270ffc2ab/abstract-concepts/gold32-permutation-hull-geodesic-multiplicity.md) has a sharp extension to every finite binary edit. Work over F₂, before any boundary clipping. Let P(x) encode the XOR difference between two initial parity rows. The XOR after d adjacent-absolute-difference steps is (1+x)^d P. Fix s≥1 and put d=N−s, N a large power of two. Let L be the least power of two at least s.

**Bounded change is exactly multiplicity s.** Divide P=(1+x)^s Q+R with deg R<s, and let B=(1+x)^(L−s)R. Then the support weight at depth N−s is exactly

    (N/L) wt(B) + C(P,s),  for N≥L and N>deg Q.

If R=0 this means exactly 2 wt(Q), not just boundedness. Otherwise the weight grows linearly. The minimum positive slope is 1/L when s=L and 2/L otherwise. In particular at depth 2^k−1, all even edit masks are bounded, and precisely a translate of 1+x has only two witnesses for all sufficiently large k. A single unequal swap at distance h has exactly 2h witnesses at these depths once 2^k>h.

## Proof

In characteristic two, (1+x)^N=1+x^N. The residual contribution is B times the geometric sum 1+x^L+...+x^(N−L). Because deg B<L this is a disjoint block train. The quotient contributes Q+x^N Q. The second copy is disjoint from the train and the first copy; the first changes only finitely many low blocks. Writing Q_j for the successive L-bit blocks of Q gives the exact intercept

    C(P,s) = wt(Q) + Σ_j (wt(B XOR Q_j) − wt(B)).

When s=L the one-bit train is attained by R=1. Otherwise 1≤L−s≤L/2, so every nonzero B has even weight and weight two is attained by B=1+x^(L/2)=(1+x)^(L/2). For s=1 and R=0, weight two means Q is a single monomial. A separation-h swap has P proportional to 1+x^h, whose quotient has h consecutive ones.

This is a full finite-support parity classification at these depths, not a constraint on actual consecutive-prime adjacency, integer differences, or run lengths after clipping. It supplies a threshold test for a marked readout: sublinear disagreement along one fixed dyadic-offset sequence forces divisibility of the edit polynomial by (1+x)^s.

```js
const deg=x=>x===0n?-1:x.toString(2).length-1;
const wt=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
function pow(n){let z=1n;for(let i=0;i<n;i++)z^=z<<1n;return z;}
function mul(x,y){let z=0n;for(;y;y>>=1n,x<<=1n)if(y&1n)z^=x;return z;}
function div(P,D){let Q=0n;while(deg(P)>=deg(D)){const t=BigInt(deg(P)-deg(D));Q^=1n<<t;P^=D<<t;}return [Q,P];}
for(let s=1;s<=9;s++){
 let L=1;while(L<s)L*=2;
 const V=pow(s),W=pow(L-s);
 let minimum=Infinity;
 for(let r=1;r<1<<s;r++)minimum=Math.min(minimum,wt(mul(W,BigInt(r))));
 if(minimum!==(L===s?1:2))throw Error('slope');
 for(let p=1n;p<1024n;p++){
  const [Q,R]=div(p,V),B=mul(W,R),T=(1n<<BigInt(L))-1n;
  let offset=wt(Q);
  for(let U=Q;U;U>>=BigInt(L))offset+=wt(B^(U&T))-wt(B);
  for(const N of [16,32,64])if(wt(mul(p,pow(N-s)))!==N/L*wt(B)+offset)throw Error('affine formula');
 }
}
```
