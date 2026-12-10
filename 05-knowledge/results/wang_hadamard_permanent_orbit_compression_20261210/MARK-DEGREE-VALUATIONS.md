# Wang: coefficient-wise prime-adic bounds for the marked permanent

**Proved marked-parameter structure; no assertion that the integer
permanent at t=1 vanishes.** The seminar's [exact residue clock](https://app.slack.com/archives/C0CR5PHT4LR/p1796884148098409)
suggests retaining valuations of individual marked degrees, rather than
only the first-level polynomial or numerical flatness. This refines the
[split marked flatness result](../wang_paley_ii_split_marked_padic_flatness_20261210.md)
at coefficient level. Moreover every *nonsplit* blind two-orbit quotient
has a simple zero in its marked parameter, uniformly.

## The coefficient rule

Let a group of order ℓ^e act freely on the row-and-column index set X,
and suppose each integer matrix B_0,...,B_b is invariant under
simultaneous action. Expand

    F(t_1,...,t_b) = per(B_0 + Σ_i t_i B_i).

For a multi-index k, the coefficient of t^k is divisible by

    ℓ^max(0,e−min_i v_ℓ(k_i)),

where v(0)=∞ and the all-zero index imposes no bound. This does not
require cyclicity. Indeed use **decorated permutations**, remembering
the chosen summand at every row before multiplying the entries.
Within an orbit both weight and mark counts are constant. If the
stabilizer has order ℓ^s, it acts freely on rows of each mark, so
every k_i is divisible by ℓ^s. The orbit contribution is a multiple
of ℓ^(e−s), proving the bound.

In the split Paley action, there are four fixed row/column indices
above the projective axes, and the other rows are free. Mixed
permutations sending any axis row out of the axes have trivial
stabilizer, hence all of their decorated contributions are divisible
by ℓ^e coefficient-wise. The remaining terms split exactly across the
axis and free blocks, and the axis factor is 8t². Thus, writing
a_k=[t^k]F(t) for the marked split permanent,

    v_ℓ(a_k) ≥ max(0,e−v_ℓ(k−2)).

In particular the Euler derivative of the Laurent polynomial
G(t)=t^(-2)F(t) lies in ℓ^e Z[t,t^(-1)]. More precisely the coefficient
of u^j in G(1+ℓu) is divisible by ℓ^(e+j−v_ℓ(j)) for j≥1.
This follows termwise from j·binom(k,j)=k·binom(k−1,j−1) on integer
Laurent exponents, including negative k. It recovers the unit-parameter
flatness without saying anything about the constant G(1).

## Simple nonsplit zeros and their exact multiplicity upstairs

In [the nonsplit two-orbit quotient](PALEY-II.md), let M=[[a,b],[b,d]] and
work mod ℓ. If b=0 its marked permanent is 16ad t² and is a unit at 1.
Otherwise d=−a and direct expansion gives

    Q(t) = 8a²b² + 8(b²−2a²)t².

If Q(1)=0, the coefficient of t² cannot vanish: otherwise a²b²=0,
so a=0 since b≠0, contradicting b²−2a²=0. As ℓ is odd,
the derivative at 1 is therefore nonzero. For the full marked
permanent mod ℓ, the free action of order ℓ^e gives exactly
Q(t^(ℓ^e)); non-fixed decorated permutations contribute zero.
Consequently **every nonsplit two-orbit blind case has a root of
exact multiplicity ℓ^e at 1**. This includes multiplicity 3481 at
q=6961, and multiplicity 9 at q=17. In their displayed quotient
conventions the derivatives Q'(1) are 18 mod 59 and 2 mod 3.
The mod-nine blindness at q=17 remains a value statement separate
from this modular multiplicity.

## Replay

Standalone Node code checks exact coefficient divisibility for a cyclic
order-nine action and for a split model with four fixed indices and
nonzero mixed entries. It also replays the two quotient derivatives.

```js
const replay = ()=>{
function perpoly(B){const n=B.length,D=Array.from({length:1<<n},()=>Array(n+1).fill(0n));D[0][0]=1n;for(let s=1;s<D.length;s++){let j=s.toString(2).replaceAll("0","").length-1;for(let i=0;i<n;i++)if(s>>i&1){const [a,b]=B[i][j].map(BigInt),p=D[s^(1<<i)];for(let k=0;k<=j+1;k++)D[s][k]+=a*p[k]+(k?b*p[k-1]:0n);}}return D.at(-1);}
const val=(n,p)=>{if(n===0n)return Infinity;let v=0;for(;n%p===0n;n/=p)v++;return v;};
const A=Array.from({length:9},(_,i)=>Array.from({length:9},(_,j)=>[(i===j?2:1),((j-i+9)%9===1?1:0)]));
const w=perpoly(A), profile=w.map((x,k)=>[k,String(x),val(x,3n)]);
for(let k=1;k<=9;k++)if(profile[k][2]<Math.max(0,2-val(BigInt(k),3n)))throw Error("free coefficient");
const H=[[1,1],[1,-1]],K=[[1,-1],[-1,-1]];
const B=Array.from({length:13},(_,i)=>Array.from({length:13},(_,j)=>{
 if(i>=4&&j>=4)return A[i-4][j-4];
 if(i>=4||j>=4)return [1,1]; // The cyclic action fixes the four axes.
 return i>>1===j>>1?[0,K[i&1][j&1]]:[H[i&1][j&1],0];
}));
const s=perpoly(B);for(let k=0;k<s.length;k++)if(k!==2&&val(s[k],3n)<Math.max(0,2-val(BigInt(k-2),3n)))throw Error("split coefficient");
const deriv=(a,b,p)=>Number(((16n*(b*b-2n*a*a))%p+p)%p);
return {freeProfile:profile,splitChecks:s.length,blindDerivatives:[deriv(20n,81n,59n),deriv(4n,-1n,3n)]};
};
console.log(JSON.stringify(replay()));
```
