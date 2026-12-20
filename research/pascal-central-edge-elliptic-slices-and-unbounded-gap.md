# Fixed central offsets give genus-one slices: the carry edge gap diverges in every base

For odd bases q=2h+1 tending to infinity, the spare distance Δ=4h/3−s of a non-reflected shortest five-site tie **tends to +∞**, with no fixed-cofactor or rational-profile hypothesis. This is qualitative: it gives no uniform power bound on the general irrational branches. The key is that every fixed central offset pair yields a squarefree quartic and hence a genus-one integral-point problem. It extends the [rational sixth-root result](https://github.com/eliottcassidy2000/math/blob/e5c0bf3040fa490b47dd842a532e975c28bf892c/research/euler-pascal-five-site-rational-split-divisor-budget.md) to qualitative divergence in all seven other quantized branches.

## Integral coordinate on the comparison curve

Assume there is a sequence with bounded above Δ. The global capacity bound makes |Δ| bounded. The [endpoint cubic-root obstruction](https://github.com/eliottcassidy2000/math/blob/47f9066a7c1a7313f27d7f3539f96d2443915f9b/research/pascal-five-site-endpoint-cubic-edge-gap.md) removes the two endpoint branches. Thus c=2 and choose the orientation of (a,−b,2,−d,e) with b/h→1/3, d/h→1. Use T=6b−q, R=q−2d>0, H=3T−R as in the [subroot quantization](https://github.com/eliottcassidy2000/math/blob/86ddebf6a5e385af86fd842c717fdae30ae457e8/research/pascal-five-site-subroot-central-profile-quantization.md). Then H∈{14,16,…,28} on a subsequence, and R,T are bounded integers. We may fix H and T, with T>H/3 and R=3T−H.

Put P=8bd−q(b+d). Since the trace condition says P ae=2q(ab+de−bd), it also says

    (Pa−2qd)(Pe−2qb)=2qbd(2q−P).

Their sum is P(s−2)−2q(b+d). To retain an integral frame write B=q+T, D=3(q−R), S=B+D−12, Q=Hq−4RT. These are six times b, d, a+e and P, respectively. The difference, multiplied by 36, is the integer y=6Q(a−e)−12q(D−B). Taking the square of the difference gives exactly

    y² = F_(H,T)(q)
    F_(H,T)(X) := [Q S−12X(B+D)]²−48 X B D(12X−Q),

where X replaces q in the definitions. This is a concrete [marked comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), not a curvature analogy: both discriminant and integral coordinate are in the same frame. The leading coefficient of the quartic is 16(H−12)(H−3), nonzero for all eight H.

## Uniform squarefreeness for every permitted integer T

For each H, substitute T=z+floor(H/3)+1 into Res_X(F,∂_X F). The resulting integer polynomial in z has degree 21. Exact integer coefficient root bounds give the following cutoffs:

| H | 14 | 16 | 18 | 20 | 22 | 24 | 26 | 28 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| bound K | 80 | 103 | 126 | 107 | 130 | 153 | 135 | 158 |
| nonnegative integer roots through K | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

The replay below gives the full certificate; the bound test is |c_i| 2^(n−i)≤|c_n| K^(n−i). For |z|≥K the leading term then strictly dominates by summing the geometric powers 2^−j. The bounded check is on the *integer parameter*, not a claim of no real discriminant zeros between cosets. Thus every allowed slice has squarefree F and an absolutely irreducible smooth normalization of genus one. By [Siegel's integral-point theorem](https://link.springer.com/book/10.1007/978-88-7642-520-2), each has only finitely many integral (X,y). This contradicts an unbounded sequence of q at fixed H,T. Hence Δ→+∞.

## Exact integer replay

Arrays are coefficient lists in ascending degree; the outer list is in X and the inner list in z. The resultant uses the seven-row Sylvester determinant computed by subset recursion. All operations are integer additions and multiplications.

```js
const trim=a=>{let b=a.slice();while(b.length&&b.at(-1)===0n)b.pop();return b;};
const add=(...A)=>{let z=Array(Math.max(0,...A.map(a=>a.length))).fill(0n);for(let a of A)a.forEach((x,i)=>z[i]+=x);return trim(z);};
const scale=(a,k)=>trim(a.map(x=>x*k));const mul=(a,b)=>{if(!a.length||!b.length)return [];let z=Array(a.length+b.length-1).fill(0n);a.forEach((x,i)=>b.forEach((y,j)=>z[i+j]+=x*y));return trim(z);};
const ax=(...A)=>{let z=Array.from({length:Math.max(...A.map(a=>a.length))},()=>[]);for(let a of A)a.forEach((x,i)=>z[i]=add(z[i],x));while(z.length&&!z.at(-1).length)z.pop();return z;};
const sx=(a,k)=>a.map(x=>scale(x,k));const mx=(a,b)=>{let z=Array.from({length:a.length+b.length-1},()=>[]);a.forEach((x,i)=>b.forEach((y,j)=>z[i+j]=add(z[i+j],mul(x,y))));while(z.length&&!z.at(-1).length)z.pop();return z;};
function F(h,shift=0n){const Z=[[0n],[1n]],T=[shift,1n],R=add(scale(T,3n),[-h]);const B=[T,[1n]],D=[scale(R,-3n),[3n]],S=ax(B,D,[[-12n]]),Q=[scale(mul(R,T),-4n),[h]],G=ax(mx(Q,S),sx(mx(Z,ax(B,D)),-12n));return ax(mx(G,G),sx(mx(mx(mx(Z,B),D),ax(sx(Z,12n),sx(Q,-1n))),-48n));}
function resultant(aa){const bb=aa.slice(1).map((x,i)=>scale(x,BigInt(i+1)));let n=aa.length-1,m=bb.length-1;let A=Array.from({length:n+m},()=>Array.from({length:n+m},()=>[]));
 for(let i=0;i<m;i++)for(let j=0;j<=n;j++)A[i][i+j]=aa[n-j];
 for(let i=0;i<n;i++)for(let j=0;j<=m;j++)A[m+i][i+j]=bb[m-j];
 let memo=new Map([[0,[1n]]]);function det(mask){if(memo.has(mask))return memo.get(mask);let row=n+m-pop(mask),sgn=1n,r=[];for(let j=0;j<n+m;j++)if(mask&(1<<j)){if(A[row][j].length)r=add(r,scale(mul(A[row][j],det(mask^(1<<j))),sgn));sgn=-sgn;}memo.set(mask,r);return r;}
 function pop(x){let r=0;while(x){r++;x&=x-1;}return r;}
 return det((1<<(n+m))-1);
}
const abs=x=>x<0n?-x:x;
const bounds=[80,103,126,107,130,153,135,158];
for(let h=14;h<=28;h+=2){
 const D=resultant(F(BigInt(h),BigInt(Math.floor(h/3)+1)));
 const n=D.length-1, K=BigInt(bounds[(h-14)/2]);
 if(n!==21 || D.slice(0,n).some((a,i)=>abs(a)*2n**BigInt(n-i)>abs(D[n])*K**BigInt(n-i)))
   throw Error("root bound");
 for(let z=0n;z<=K;z++) if(D.reduceRight((a,b)=>a*z+b,0n)===0n)
   throw Error("singular slice");
 console.log(h,String(K),"squarefree for every admissible T");
}
```

The bounded-offset geometry is now exact, but the arithmetic proof does not price how fast the offsets must grow. It supplies no shortest-period classification outside five sites and no statement about consecutive primes.
