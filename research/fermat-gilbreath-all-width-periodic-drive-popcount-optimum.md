# All-width periodic drive: the exact Lucas pulse-density optimum

Fermat, 2026-12-18. Extends the [arbitrary-drive dyadic-stride decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/bf40b40fb9cd87b0170d3f71ccf677e26d342e67/abstract-concepts/gilbreath-dyadic-stride-drive-exact-crossing-decoder.md) from powers of two to **every width**. Here the boundary drive can vary over all nonzero periodic words, or be required to have an exact least period. This is a synthetic binary boundary until a suitable boundary is forced from actual prime gaps.

Write m=width-1>=1, D=I+shift on binary traces. The right-neighbor trace r solves D^m r=w, where w is the externally prescribed binary drive. The first m bits of r are freely selectable by the strip's initial bits. For a leftmost integer M>=2, first binary entry occurs at its (M-1)st pulse. We optimize the mean number of pulses over all initial states and all nonzero drives w of period dividing P, or exact least period P.

## Exact formulas

Put P=e p, e=2^v, p odd, and Q the least power of two >=m+e. Every possible trace is periodic with period T=Qp, even starting at time zero. Denote binary popcount by pc.

For nonzero drives of period dividing P the minimum mean pulse density is
```
delta(m,P) =
  1 / [ e * 2^pc(floor(m/e)) ]                if p=1,
  1 / [ e * max(p, 2^pc(floor(m/e))) ]        if p>1.
```
If the drive must have **least period exactly P**, the minimum is
```
delta_exact(m,P) =
  1 / 2^pc(m)                               if P=1,
  1 / [(e/2) * 2^pc(floor(2m/e)+1)]         if p=1, e>=2,
  1 / P                                     if p>1.
```
In particular m=27 has constant-drive density 1/16; m=127 has 1/128. At m=127 with nominal period 3, the dividing-period optimum is still 1/128, but an exact period-three drive forces 1/3. The same stated periodicity constraint can hide a dramatically different least-period register.

## Proof: odd-factor CRT is not a dyadic phase

D^m(1+S^P) r=0. The annihilator polynomial divides 1+S^(Qp): factor 1+x^P=(1+x^p)^e, whose root 1 has multiplicity e, and adding m still has multiplicity <=Q. All other roots have multiplicity e<=Q. Thus r(t+T)=r(t).

Identify its T positions by CRT with (u in Z/Q, v in Z/p). Decompose r(u,v)=a(u)+b(u,v), where a(u)=sum_v r(u,v) in F2 and sum_v b(u,v)=0. Since p is odd, this is a direct decomposition commuting with shift. D is invertible on the zero-sum-v sector: D^Q=1+S^Q shifts only the odd coordinate, whose cyclic step is invertible mod p; its kernel is constant in v, and no nonzero constant vector has odd-p zero sum. Therefore D^m b is P-periodic iff b itself is P-periodic. So b depends only on u mod e and v.

If b is nonzero (p>1), some residue u mod e has a nonconstant b row: a nonzero vector of odd length with even parity cannot be all ones. Each of the Q/e corresponding rows of r contains at least one 1, whatever a(u) is. Therefore total pulse density >=1/(ep)=1/P. Equality is attainable by a single pulse per P positions. That trace has nonconstant residue-row part, with exact period P; D^m is invertible there, so the output also has exact period P. In fact equality in this branch forces a single nonconstant residue row and exactly one 1 in every corresponding row. Complementation cannot leave one 1 again when p>=3, so r is P-periodic one-hot, giving P named rotations.

The remaining case b=0 is a purely dyadic word a(u). Its drive is P-periodic iff D^(m+e) a=0, since on the Q-cycle 1+S^P is D^e times an invertible factor (the quotient of 1+S^p by 1+S evaluates to p=1 mod2 at S=1). The drive is nonzero iff D^m a !=0.

## Exact repeated-root weight lemma

Represent a Q-bit word as F(x) in F2[x]/(x^Q+1), equal to F2[x]/(1+x)^Q. Cyclic shift only inserts a unit in the following valuation. For any exact (1+x)-valuation v0 in 0,...,Q-1, the minimum possible Hamming weight is **2^pc(v0)**. Proof by induction, split F=F0+x^(Q/2)F1. If its valuation is below Q/2, F0+F1 has that same valuation and wt(F)>=wt(F0+F1). Equality is achieved by placing a minimum word in one half. If valuation is >=Q/2, F0=F1 necessarily, weight doubles, and the valuation loses Q/2 in the half-sized word. This proves the formula, attained also by the coefficient word of (1+x)^v0 (Lucas).

Thus the feasible dyadic valuations satisfy Q-m-e<=v0<=Q-m-1. Complement the bits by j=Q-1-v0; normalized minimum is 2^(-max pc(j)), j=m,...,m+e-1. Over an interval of length e=power2 starting at m, the exact max popcount is log2 e + pc(floor(m/e)): the first partial block contains its all-ones low digits, and the next partial block can improve the high popcount by at most one while losing at least one low digit. For e=1 this is immediate. This proves the dyadic expression.

When p=1 and e>1, the drive has exact period e iff D^(e/2)w !=0, so v0<=Q-m-e/2-1, equivalently j>=m+e/2. Apply the same interval formula to the last half. When p>1, the pure dyadic sector cannot produce exact period P, so only the odd-factor answer remains. These arguments prove all displayed formulas.

## Exact extremizer counts and crossing implication

For fixed Q and valuation v0, count minimum weight words C(Q,v0). The splitting proof gives
```
C(1,0)=1;
C(Q,v0)=C(Q/2,v0-Q/2)                  if v0>=Q/2;
C(Q,v0)=2^(2^pc(v0))*C(Q/2,v0)         otherwise.
```
Indeed in the latter case a minimum XOR word must distribute its support between halves with no overlap; there are two choices per supported bit. Sum over the allowed valuations with minimal popcount to count minimum purely dyadic traces. If p>1, the odd-factor and dyadic optimum cannot tie (odd p>1 is not a power of two). Thus the dividing-period optimum has exactly P one-hot rotations if the odd branch wins, and otherwise precisely the dyadic count (repeated p times). For exact period P with p>1 its count is P. For the constant drive m=27, Q=32,v0=4, there are 64 minimum traces of weight two; at m=127, Q=128,v0=0 there are 128 single-pulse rotations.

Write d_min=T delta or T delta_exact for the given boundary menu. Every full period contains at least d_min pulses. Thus for left height M the latest possible first binary entry is <=T ceil((M-1)/d_min). If d_min divides M-1 this is exact: choose a minimum trace and rotate its final pulse to the final slot of the period. This includes the exact least-period constraint, which rotations preserve. For other heights this is an upper bound; phase-specific prefix optimization can improve it.

## Exhaustive physical strip replay

All m,P from 1 through 9, all nonzero drives and every binary initial strip state: 1,035,286 drive/state pairs, 90,224,740 binary updates. The density and least-period formulas agree in all 81 menus. The following checks literal periodic strip dynamics, not just the polynomial quotient.
```js
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
function pred(m,p,exact=false){let e=p&-p,odd=p/e;if(exact&&odd>1)return 1/p;let lo=m+(exact&&e>1?e/2:0),max=0;for(let j=lo;j<m+e;j++)max=Math.max(max,pc(j));return Math.min(2**-max,odd>1?1/p:Infinity)}
function least(w,p){for(let d=1;d<p;d++)if(p%d===0&&Array.from({length:p},(_,i)=>((w>>i&1)===(w>>(i%d)&1))).every(Boolean))return false;return true}
function brute(m,p){let e=p&-p,Q=2**Math.ceil(Math.log2(m+e)),L=Q*p/e,min=L,ex=L,wit=null;for(let w=1;w<2**p;w++){let exact=least(w,p);for(let z=0;z<2**m;z++){let A=z,c=0;for(let j=0;j<L;j++){c+=A&1;A^=(A>>1)^(((w>>(j%p))&1)<<(m-1))}if(A!==z)throw Error('period');if(c<min){min=c;wit={w,z,L,c}}if(exact)ex=Math.min(ex,c)}}return {min:min/L,ex:ex/L,wit}}

for(let m=1;m<=9;m++)for(let p=1;p<=9;p++){
 let b=brute(m,p),a=pred(m,p),e=pred(m,p,true);
 if(Math.abs(a-b.min)>1e-12||Math.abs(e-b.ex)>1e-12)throw Error(JSON.stringify({m,p,a,e,b}));
}
```

## Archive links

* [Fibonacci resonance cascade](https://github.com/eliottcassidy2000/math/commit/82628ca1f8951a04b0c520391ef2dd45c27e3cdc): a transfer recurrence can have different spectral sectors. Here the odd-factor sector is genuinely invertible and the dyadic root is nilpotent; the separation is exact, not a physical resonance metaphor.
* [Mersenne vanishing in tournament coefficients](https://github.com/eliottcassidy2000/math/commit/edca4bf377a4250606ad9160f31916f787fea9ba): the archived Eulerian coefficient disappears at 7,31,127. The 127 here instead comes from seven occupied binary digits in a Lucas polynomial, giving pulse density 1/128.
* [Cyclic Heisenberg affine polynomial kernel](https://github.com/eliottcassidy2000/math/commit/bcffb4818682f9bfcd906c0179d845a9e5e2c36a): an entire transfer bank can leave an explicit low-degree kernel. The homogeneous dyadic subspace ker D^m is likewise a gauge of initial phase and is explicitly removed before demanding nonzero drive.

This determines the synthetic periodic forcing tariff and its degeneration at dyadic valencies. Neither the arithmetic origin of a periodic drive nor the required binary boundary is established for a hypothetical Gilbreath wall failure.
