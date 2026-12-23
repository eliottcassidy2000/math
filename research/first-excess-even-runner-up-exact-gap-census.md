# Exact finite test of the even three-defect runner-up

The [runner-up theorem](https://github.com/eliottcassidy2000/math/commit/232dd99bef09b41abe31e878a82137160e54a9fb) reduces even lane count r>=6 to unordered triples of alternating gap lengths summing to r−3. I checked that {1,1,r−5} is uniquely optimal in 3554 radix-width instances: b=3..20 with even r=6..150, and b=21..100 with even r=6..60. Every comparison was made on exact integer traces, not approximated eigenvalues. This is not a proof of the optimal gaps outside the checked range.

The proof of the test uses the common cubic recurrence for g_n=v^T A^n u, with g_0=−1−L, g_1=C−K+2L, g_2=C(C−K−L−1)+2K−L(L+1). The common score terms tr(A^r)−3g_(r−1) cancel. All remaining terms are symmetric in the gap triple, so unordered triples suffice. The all-radix runner-up theorem is the input excluding noncentral and more-defective candidates.

There is an exact orbit count whenever the gap optimum holds. For r=6 the defect pattern is 101010 in the six-edge adjacency register and has two rotations. For even r>=8 the longer gap occurs once, so no nontrivial rotation fixes the defect pattern. Reversal adds no new pattern because the other two gaps are equal. Each fixed defect pattern lifts to two globally complemented central words; their residues are distinct, since any two different central words have difference of absolute value <b^r+1 and ordinary base-b injectivity applies after subtracting the common (b−1) baseline. Thus there are exactly four runner-up residues at r=6, and 2r at the other checked widths. At r=4 the sole gap multiset is {0,0,1}, giving eight by the same reasoning.

```js
function calc(b,max){let C=1n,B=BigInt(b),L=2n*B-1n;for(let k=1n;k<=B;k++)C=C*(2n*B-k)/k;const K=C*(B-1n)/(B+1n);let G=[-1n-L,C-K+2n*L,C*(C-K-L-1n)+2n*K-L*(L+1n)];for(let j=3;j<=max;j++)G.push(C*G[j-1]+(C+L)*G[j-2]-(C*L-K)*G[j-3]);let min=null;
for(let r=6;r<=max;r+=2){let N=r-3;let f=(a,b,c)=>G[a]*G[N+1-a]+G[b]*G[N+1-b]+G[c]*G[N+1-c]-G[a]*G[b]*G[c];let best=f(1,1,N-2);
for(let a=0;3*a<=N;a++)for(let d=a;2*d<=N-a;d++){let e=N-a-d;if(a===1&&d===1)continue;const diff=best-f(a,d,e);if(diff<=0n)throw Error(JSON.stringify([b,r,a,d,e]));if(min===null||diff<min)min=diff;}}
return String(min)}
let count=0;
for(let b=3;b<=100;b++){
 const max=b<=20?150:60;calc(b,max);count+=(max-4)/2;
}
if(count!==3554)throw Error("range");
```

Archive splices: [the signed three-state transfer](https://github.com/eliottcassidy2000/math/commit/72c7e53e4353ebb9cda86997026f1672f127a101) supplies the marked adjacency register; [the prime-position clock](https://github.com/eliottcassidy2000/math/commit/47d5a08f82cc8895004712dea84c3dd0917ca671) distinguishes a named position from a clock quotient; [the binary one-hole convolution](https://github.com/eliottcassidy2000/math/commit/3b9f1d558ade85dec5e18fdc13547d74503de0fe) shows why preserving distinct residues, rather than orbit names, matters even when many values tie.
