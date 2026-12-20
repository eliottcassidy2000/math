# The fence difference is blind mod 2, 3 and 4, and first changes the decision mod 19

Keep only the signed difference X_61−X_71 in the minimum-repair tree through the 61 span-200 fences. For the two weight-three joins, the difference receives +1 or −1 with prior probabilities 1/3 and 2/3, on top of independent noise and a common fixed term. Extending [Littlewood's exact mod-4 blindness](https://github.com/eliottcassidy2000/math/blob/4124497291e5de559f1cc0235029b2a9eb9ba60d/research/littlewood-gilbreath-fence-mixed-precision-hidden-join.md), its two conditional distributions agree **exactly for moduli 2, 3 and 4** (apart from the trivial modulus 1). At every modulus at least 5 they differ.

With the actual 1:2 prior, the best decision still never has to guess the rarer join until **modulus 19**. At 19 its exact success is
```
5679349208463697165317941 / 8513403514749834724638720
```
or 2/3 plus about 0.044 percentage points. Every larger modulus also gives a strict improvement on the constant guess. This is the threshold for the **difference alone**, not for keeping both counts or the entire ledger.

## Exact zeros of the 24-chart

Weight the four named registers by t,t^(−1),1,1, so each swap gets the product of its two marks. Put u=t+t^(−1). In the [six-swap tetrahedron formula](https://github.com/eliottcassidy2000/math/blob/42c67d0d78518dc1a54ba8eaaee59335d64fd945/research/erdos-gilbreath-full-fence-six-pair-tree-law.md), the sign block is 4(1+u). For the standard block, the difference of the last two coordinates has eigenvalue u+2. The complementary three-coordinate block has a zero eigenvalue and the other two have sum 2+3u and product 4(u+2). Thus the standard determinant is 4(u+2)^2, and the dimension-three sign-twisted determinant is 4(u+2)^2(3u+2). The pairing block has opposite weight sums 2,u,u, hence determinant 3u(u+4). Multiplying with the representation multiplicities gives the Laurent polynomial of the full chart, up to a positive scalar:
```
(u+1)(u+2)^12(3u+2)^3 u^2(u+4)^2.
```
At roots of unity, u cannot be the rational noninteger −2/3, since it is an algebraic integer. The other unit-circle zeros have orders 2, 3 or 4 exactly.

## All remaining factors and the decision test

The two-edit charts of sizes 10, 4 and 3 contribute proportional factors
```
t^(−4)(8+20t+20t²+12t³+4t⁴),   t^(−1)(1+t)^2,   t^(−1).
```
The quartic is 4(t+1)^2(t²+t+2), whose quadratic roots have modulus √2. The restricted 18-chart touches 71 but not 61, so its factor is a single-color spanning-tree count in t^(−1); its only possible unit-circle zero is −1 by the usual eigenvalue product. All higher joins other than the target give a fixed difference of −1 in total, directly from the [high-edit inventory](https://github.com/eliottcassidy2000/math/blob/6568c50c61d9da46db22d4d8c01a2d6b4b9590c4/research/euler-gilbreath-minimum-fence-high-edit-inventory-law.md). The two branches differ by a translation of 2. Fourier inversion now proves exact blindness at moduli 2,3,4; at any modulus at least 5 the primitive character already distinguishes the laws.

For the decision, subtract that common fixed contribution. If B_m(r) is the integer coefficient histogram of the two-edit noise reduced modulo m, choose the rarer join precisely when B_m(r−1)>2B_m(r+1). This comparison is separate from nonzero total variation. The coefficient replay checks every modulus 2 through 65, including that at 19 the favorable normalized readings are 13 and 14 (raw readings 12 and 13). The noise polynomial has 64 slots from −43 through 20 before trailing zeros are removed, so the union of the two translated supports is contained in 66 consecutive slots. From modulus 66 onward there is no wrap collision, and the exact integer decision applies. This agrees with the previously published rounding for [the full-integer scalar difference decoder](https://github.com/eliottcassidy2000/math/blob/5d6a6f047cbbbebb714a4f5fbc00cdce5b0d7049/research/hadamard-gilbreath-weight-three-readout-bayes-bracket.md).

## Exact replay

In the [pinned base census](https://github.com/eliottcassidy2000/math/blob/3d1cf9dc5681911e5f2c82d95ca2fe9c62d70e21/research/gilbreath-span-200-optimal-fence-census-and-permutation-components.md) label each two-edit edge by the two differing prime columns. The 18-chart cofactor is interpolated at 18 positive integers, which is enough for its degree at most 17. The three smaller factors are elementary tree enumeration on 12, 4 and 2 edges. The code below embeds only the 18-chart edges; the small factor replay is given by the formulas above.

```js

function det(A){let d=1n;for(let k=0;k<A.length-1;k++){let s=A[k][k];if(!s)throw Error("pivot");for(let i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++)A[i][j]=(A[i][j]*s-A[i][k]*A[k][j])/d;d=s;}return A.at(-1).at(-1);}
function con(A,B){let C=Array(A.length+B.length-1).fill(0n);A.forEach((a,i)=>B.forEach((b,j)=>C[i+j]+=a*b));return C;}
function poly71(G){const [w,n,E]=G;function val(x){const A=Array.from({length:n-1},()=>Array(n-1).fill(0n));for(let [a,b,S] of E){const v=S.includes(71)?x:1n;if(a<n-1)A[a][a]+=v;if(b<n-1)A[b][b]+=v;if(a<n-1&&b<n-1){A[a][b]-=v;A[b][a]-=v;}}return det(A);}
 let V=Array.from({length:n},(_,i)=>val(BigInt(i+1))),fac=[1n];while(fac.length<n)fac.push(fac.at(-1)*BigInt(fac.length));
 let P=Array(n).fill(0n),M=[1n];for(let j=0;j<n;j++){for(let i=0;i<M.length;i++)P[i]+=V[0]*M[i]*(fac.at(-1)/fac[j]);M=con(M,[-BigInt(j+1),1n]);V=V.slice(1).map((x,i)=>x-V[i]);}return P.map(x=>{if(x%fac.at(-1))throw Error("divide");return x/fac.at(-1);});
}
function p24(){let A=[1n];for(let [a,b,k] of [[1n,1n,1],[1n,2n,12],[3n,2n,3],[1n,0n,2],[1n,4n,2]])for(let j=0;j<k;j++)A=con(A,[a,b,a]);return A;}
function md(m,arr,base){let A=Array(m).fill(0n);arr.forEach((x,i)=>{let k=(base+i)%m;A[(k+m)%m]+=x;});return A;}
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a),frac=(a,b)=>{let g=gcd(a,b);return String(a/g)+"/"+String(b/g);};
function report(arr,base,m){let B=md(m,arr,base),tot=B.reduce((a,b)=>a+b,0n),tv=0n,im=0n,ds=[];for(let i=0;i<m;i++){let a=B[(i+m-1)%m],b=B[(i+1)%m];tv+=a>=b?a-b:b-a;if(a>2n*b){im+=a-2n*b;ds.push(i);}}return {m,TV:frac(tv,2n*tot),success:frac(2n*tot+im,3n*tot),ds,imp:Number(im)/Number(3n*tot)};}

const G=[2,18,[[0,1,[53,67]],[0,2,[53,71]],[0,3,[47,53]],[0,4,[47,67]],[0,5,[47,71]],[1,6,[53,71]],[1,7,[47,67]],[1,8,[47,53]],[1,9,[47,71]],[2,6,[67,71]],[2,10,[47,71]],[2,11,[47,67]],[2,12,[47,53]],[6,14,[47,67]],[6,15,[47,71]],[6,16,[47,53]],[3,7,[53,67]],[3,10,[53,71]],[3,8,[47,67]],[3,12,[47,71]],[7,14,[53,71]],[7,4,[47,53]],[7,17,[47,71]],[10,14,[67,71]],[10,15,[47,67]],[10,5,[47,53]],[14,11,[47,71]],[14,13,[47,53]],[8,4,[53,67]],[8,15,[53,71]],[8,16,[47,71]],[4,11,[53,71]],[4,13,[47,71]],[11,15,[67,71]],[11,17,[47,53]],[15,9,[47,53]],[12,16,[67,71]],[12,5,[53,71]],[12,17,[53,67]],[16,13,[53,67]],[16,9,[53,71]],[5,13,[67,71]],[5,9,[53,67]],[13,17,[53,71]],[17,9,[67,71]]]];
const P=poly71(G);
if(P.reduce((s,x)=>s+x,0n)!==35846737920n)throw Error("18-chart total");
const A=con(con(con(p24(),P.slice().reverse()),[8n,20n,20n,12n,4n]),[1n,2n,1n]);
for(let m=2;m<=66;m++){
 const r=report(A,-43,m);
 if((r.TV==="0/1")!==(m<=4) || Boolean(r.ds.length)!==(m>=19))throw Error(JSON.stringify(r));
 if(m===19 && (r.ds.join()!=="13,14" ||
  r.success!=="5679349208463697165317941/8513403514749834724638720"))throw Error("threshold");
}
```

The result is a finite fence decoder, not a prime-run estimate. The distinction between a visible distribution and a changed optimal decision is exactly the one made in the [marked observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md); the [cycle parity read](https://github.com/eliottcassidy2000/math/blob/8e74392f1f613c8605c28793c7c2a268bfabf710/research/euler-gilbreath-fixed-hexagon-erasure-spanning-test.md) motivates keeping the exact annihilating characters; and the [rainbow gate](https://github.com/eliottcassidy2000/math/blob/e5f3726567df3f34ad46ea4ff30ca6bf450e3d05/research/weil-permutation-fence-rainbow-triangle-exact-factorization-gate.md) explains why factorization into blocks should not be mistaken for independent named edits.
