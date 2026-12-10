# The first ternary jet vanishes in the order 8 mod 12 class

**Result.** If a real sign Hadamard H has order n≡2 mod 3,
then every first permanental cofactor is divisible by 3.
More strongly, after normalizing at any removed row and column,
the remaining core C obeys

    per(C+tJ) = 0 as a polynomial in F_3[t].

In particular, for any integral matrix E of the same size as H,

    per(H+3E) ≡ per(H)  (mod 9).

There is no claim that the common mod-9 residue is nonzero.
This develops the blind branch of the [ternary order law](TERNARY-ORDER-LAW.md).
The [Paley I sign-average argument](https://github.com/eliottcassidy2000/math/commit/0230120b830c20faeaf84c7f80a7589cc4fe76a2)
suggested using output support as one of the three tests, and
the seminar's [puncture calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796887804740519)
suggested looking directly at cores. Neither Paley structure
nor a group action is required below.

## Three evaluations of a quadratic

Normalize the chosen row and column to all +1, then delete them.
Write m=n−1. The m by m core C has row and column sum −1,
and CᵀC=CCᵀ=nI−J. Over F_3, m=1 and n=−1. The polynomial
F(t)=per(C+tJ) has degree at most two: selecting k entries
from the rank-one term gives a factor k! after fixing the
selected row and column sets.

Drop to F_3 for the evaluation at t=1. The Gram matrix of C+J is
−I+J. For any sign vector ε, the squared norm of (C+J)ε is
−m+(Σ ε_i)^2, which is −1 or 0 in F_3, never m=1.
A full-support vector over F_3 has all its entries ±1 and
therefore squared norm m. Thus every term in the full
sign-average permanent formula for C+J is zero.

For the other evaluations, adjoin i with i²=−1 and take
t=1+i or t=1−i. For each of these values, the J coefficient
in (C+tJ)ᵀ(C+tJ) is −1−2t+t²=0. Thus U=i(C+tJ) is orthogonal.
Its entrywise cube U^[3] gives

    U+U^[3] = i(t−t³)J,

of rank at most one. Since m>1 for a Hadamard of this order,
the [characteristic-three squared formula](TERNARY-ORDER-LAW.md#check-on-the-squared-identity)
per(U)^2=det(U+U^[3])det(−U) gives zero. The three roots
1, 1+i and 1−i are distinct, so F is identically zero.
In particular per(C)=0 in F_3. Undoing normalization
changes each cofactor by at most a sign.

In the integer permanent of H+3E, terms with at least two
selected entries of 3E vanish modulo 9. The terms selecting
just one carry a factor 3 times a first cofactor, so they
also vanish modulo 9.

## Limits and exact controls

The replay verifies all first cofactors at Paley order 8 and
six at Paley order 20. In the skew convention used there,
the permanents are 21 and 27 modulo 81 respectively, so their
3-adic valuations are 1 and 3. In particular nonzero modulo 9
does not hold universally even in the Paley I subclass.
Changing the first diagonal entry of the order-8 control by
3 changes its permanent by 18 modulo 27, so arbitrary integral
lift-independence stops at modulo 9. The lifted comparison is
not another Hadamard. Also, an order-8 Sylvester control has a
second permanental cofactor equal to 1 mod 3. Thus the
first-derivative vanishing does not extend automatically to
the entire second jet.

```js
const mod=(x,p)=>(x%p+p)%p;
const per=(A,p)=>{
  const n=A.length,D=new Uint8Array(1<<n);D[0]=1;
  for(let s=1;s<1<<n;s++){
    let i=-1,sum=0;for(let x=s;x;x&=x-1)i++;
    for(let x=s;x;x&=x-1){const b=x&-x;sum+=A[i][31-Math.clz32(b)]*D[s^b];}
    D[s]=mod(sum,p);
  }
  return D.at(-1);
};
const paley=q=>{
  const sq=new Set(Array.from({length:q-1},(_,i)=>(i+1)**2%q));
  return Array.from({length:q+1},(_,i)=>Array.from({length:q+1},(_,j)=>
    i===j?1:i===0?1:j===0?-1:sq.has(mod(i-j,q))?1:-1));
};
const puncture=(A,I,J)=>A.filter((_,i)=>!I.includes(i)).map(r=>r.filter((_,j)=>!J.includes(j)));
const vals=[];
for(const q of [7,19]){
  const H=paley(q),n=H.length;
  if(H.some((r,i)=>H.some((s,j)=>r.reduce((z,x,k)=>z+x*s[k],0)!==n*(i===j))))throw Error("Gram");
  for(let i=0;i<(q===7?n:2);i++)for(let j=0;j<(q===7?n:3);j++)
    if(per(puncture(H,[i],[j]),3)!==0)throw Error("cofactor");
  vals.push(per(H,81));
}
if(vals[0]!==21||vals[1]!==27)throw Error("valuation controls");
const H=paley(7),H1=H.map(r=>[...r]); H1[0][0]+=3;
if(per(H1,9)!==per(H,9)||mod(per(H1,27)-per(H,27),27)!==18)throw Error("first lift");
const S=Array.from({length:8},(_,i)=>Array.from({length:8},(_,j)=>
  [1,-1][((i&j).toString(2).replace(/0/g,"").length)%2]));
if(per(puncture(S,[0,1],[0,2]),3)!==1)throw Error("second jet");
console.log({perMod81:vals,firstLiftDifferenceMod27:18,secondJetMod3:1});
```
