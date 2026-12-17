# Exact extremes of every exceptional Artin–Hasse block below degree p²

Extend the [marked Artin–Hasse splitting](https://github.com/eliottcassidy2000/math/blob/c63411482b421c86199b281ace4c3fd8e7c6056c/research/project03-artin-hasse-residue-block-relative-smith.md) and the [five-grade profiles](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d19fa03d4be6341c576e1e30859aef32ebfa2215/sources/heraclitus-project03-artin-hasse-five-grade-overlap.md). At *any* truncation N<p², this gives the worst cost in each direction separately for each named residue block, and the number of channels attaining that cost. Unlike a whole-bank maximum it locates the exceptional classes that control the earliest asymmetry. The middle factors are not claimed beyond the previous closed cases.

Let h=p−1. A nontrivial block of length n>=2 has representative j in {1,...,h} and grades j,j+h,...,j+(n−1)h. Write its extreme relative Smith exponents as −D_minus and D_plus. Then

    generic j >= n−1:     D_minus = D_plus = n−1;
    exceptional j < n−1: D_minus = max(j,n−3),   D_plus = n−2.

The positive extreme has multiplicity one in every nontrivial block. The negative extreme has multiplicity two exactly when j=n−3>=1, and otherwise multiplicity one. This includes the shell n=p+1 (still possible below degree p²), where the top inverse formula must retain the p in p!. In a ramified DVR all the displayed exponents scale by v_R(p).

## Forward frame

Below degree p², L(z)=z(1+z^h/p). At column c, shift k>=0, the entry is p^(−k) binom(j+ch,k), with c+k<=n−1. When c=0 this is integral binomial data with largest nonzero shift j. When 1<=c<=j and k<p, the residue of j+ch is j−c. For k<=j−c the binomial is a unit. For k>j−c precisely one numerator factor is divisible by p, and it is cp, of valuation one. If c>j, the residue is p+j−c, at least the largest permitted k, so the binomial is a unit. The case k=p can only occur for c=0,n=p+1 and then the numerator binomial is zero.

For generic j the top corner is a unit after clearing p^(n−1). For exceptional j, the possible maxima are the first-column cost j, the c=1 loss n−3 from its last row, and at most n−j−2 among c>j. The last number is no bigger than n−3. This yields D_minus. After multiplying the whole block by p^D_minus, the nonzero mod-p entries at the extremal level are as follows:
- If j>=n−1, only the top-displacement corner; if j=n−2, only shift j in column zero.
- For j<=n−3, column 1 in the last row always contributes. When j=1, column 2 can also contribute, but in that **same** last row. The only contribution on a different row is shift j in column zero when j=n−3.

Hence the scaled leading matrix has rank two exactly at the stated exceptional boundary and rank one otherwise. Its rank is the multiplicity of the most negative exponent, since integral invertible Smith changes preserve reduction rank.

## Inverse frame

For input grade m=j+ch and output grade t=m+kh, formal Lagrange inversion gives, for k>0,

    [w^t] inverse_L(w)^m
      = (−1)^k p^(−k) · m (t+1)...(t+k−1) / k!.

At top shift k=n−1, c=0. For k<p the numerator after m includes exactly one multiple of p if j<k, namely kp, and none if j>=k. If k=p, necessarily n=p+1 and j<k; the multiple is p² and the denominator p! removes one digit. Thus the corner gives loss n−1 generically and n−2 in the exceptional case. Every lesser shift has loss at most its shift: the factor divided by k! is integral for k<p. This establishes D_plus.

In an exceptional block, only the corner and the positions of shift n−2 can contribute to the leading rank. In column zero the shift n−2 has a unit numerator only for j=n−2, hence adds at most another entry in the same column. In column one this shift is not a unit: either m=p when j=1, or the consecutive factors include a multiple of p when j>=2. This leaves leading rank one. For a generic block only the highest shift is relevant.

This is separate from the [whole-jet extrema at arbitrary degrees](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b44f87c9df8f4a0b91790e71e0a52e452e45e22a/sources/weil-project03-extreme-normalized-logarithmic-smith-multiplicities.md) and from [support tests for mixed-grade torsion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/37a72ae17d24e16ad4be1f74e0352ee554870d0f/research/project03-mixed-grade-exact-order-support-criterion.md). For example the four-digit threshold of the five-grade note is recovered at j=4 in a length-five block. The source [Project 03 Lean declaration](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-03/src/P/M35734.lean#L88-L130) supplies the affine offset and powered-root contraction, not this integral model or a gluing theorem. The reading edition [main revision checked in this pass](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/commit/ec7d4a3024773785c58f0df750c826f779a2b979) is unchanged.

## Exact replay

Checks 1,456 residue-block matrices over nine primes and all the valid lengths through p+1.

```js

const mod=(x,Q)=>(x%Q+Q)%Q;
const choose=(n,k)=>{if(k<0||k>n)return 0n;let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z;};
function vals(A,p,H=15){let Q=p**BigInt(H);A=A.map(row=>row.map(x=>mod(x,Q)));const v=x=>{let a=0;if(!x)return H;while(x%p===0n)x/=p,a++;return a;};
const inv=x=>{let a=Q,s=1n,t=0n;while(a){let q=x/a;[x,a]=[a,x-q*a];[s,t]=[t,s-q*t];}if(x!==1n)throw Error("unit");return mod(s,Q);};let ans=[];
for(let g=0;g<A.length;g++){let best=H,i0,j0;for(let i=g;i<A.length;i++)for(let j=g;j<A.length;j++)if(v(A[i][j])<best){best=v(A[i][j]);i0=i;j0=j;}if(best===H)throw Error("precision");ans.push(best);let b=p**BigInt(best);
[A[g],A[i0]]=[A[i0],A[g]];for(const row of A)[row[g],row[j0]]=[row[j0],row[g]];let y=inv(A[g][g]/b);
for(let i=g+1;i<A.length;i++){let z=A[i][g]/b*y%Q;for(let j=g+1;j<A.length;j++)A[i][j]=mod(A[i][j]-z*A[g][j],Q);}
}return ans;}
function block(p,j,n){const P=BigInt(p), k=n-1;let A=Array.from({length:n},(_,r)=>Array.from({length:n},(_,l)=>r<l?0n:choose(j+l*(p-1),r-l)*P**BigInt(k-r+l)));return vals(A,P,2*n+8).map(x=>x-k);}

let count=0;
for(let p of [2,3,5,7,11,13,17,19,23])for(let n=2;n<=p+1;n++)for(let j=1;j<p;j++){
 const all=block(p,j,n), ax=j>=n-1, neg=ax?n-1:Math.max(j,n-3), pos=ax?n-1:n-2;
 const negCount=!ax&&j===n-3?2:1;
 if(all[0]!==-neg||all.at(-1)!==pos||all.filter(z=>z===-neg).length!==negCount||all.filter(z=>z===pos).length!==1)throw Error([p,n,j,all,neg,pos,negCount]);
 count++;
}
console.log(count);
```
