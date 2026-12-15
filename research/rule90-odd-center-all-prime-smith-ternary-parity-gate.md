# Arbitrary odd center weights: the missing ternary Smith gate

[Euler's two binary margins](https://github.com/eliottcassidy2000/math/blob/80cfc3eec0ef8d9dbc3407bbab7efb90343b1b76/research/rule90-odd-center-weight-complete-binary-margin-law.md) compute the 2-primary stack for every odd C≥3. The [odd side-prime conductor algorithm](https://github.com/eliottcassidy2000/math/blob/b31dfa97a62524ddd5e38c3509e6fbf8170d7446/research/rule90-all-odd-side-prime-smith-conductor-recursion.md) applies without change at p≥5, and at p=3 after the first layer. The genuinely new bottom case is ternary, and can see the parity of the visit count when its two valuation margins tie.

Use (F_C(z)=C+z+z^{-1}), any odd C≥3, and any cyclic side and stack length. For an odd prime p dividing the side, split the prime-to-p factor over an unramified ring and keep all p-power thickening attached to its named tame block. A factor at scale j visits if the reduction of the tame root raised to 2^j is a root of (z²+Cz+1). Nonvisits are units. When the reduced roots are simple, each visit contributes a root of y=x−1 of valuation ≥1, and the sum of the root valuations is the base slot. When they coincide at ε∈{1,−1}, each visit gives **two** monic roots, each of valuation (v_p(C+2ε)/2); this follows from the shifted quadratic (y²+(2+ε C)y+2+ε C) and the unit power-coordinate change. With k visits, use degree v=2k and base valuation k·v_p(C+2ε). These data go into the odd side-prime recursion at all p≥5. At primes not dividing the side, the usual integral Fourier slots apply.

## The p=3 bottom layer when the reduced root coincides

Let (a=v_3(C+2ε)), (b=v_3(C−ε)), so a,b≥1 and min(a,b)=1. At r=1 and k≥1 visits, the exact sorted Smith list is:
```
if a=b=1 and k is even:       [k,k,k];
otherwise:                   [k min(a,b)−1, kb, k(a+b−min(a,b))+1].
```
For an odd count at tied margins this is [k−1,k,k+1]. A block with no visits remains a unit.

To prove this, use the fiber product R ×_k O for O=R[ξ] with ξ a primitive cubic root, π=ξ−1, and v_π(3)=2. Let A and B be the actual multipliers at the trivial and primitive charts. At a visit the primitive root raised to 2^j still has trace −1, so those factors are respectively C+2ε and C−ε; nonvisit ratios have residue one. Hence (v_3(A)=ka, v_π(B)=2kb). The off-diagonal column in the fiber product is (B−A)/π. If a≠b this has valuation 2k min(a,b)−1. If a=b=1, the two visit margins divided by 3 have opposite nonzero residues in F₃, so the normalized B/A has residue (−1)^k; the cross valuation is again 2k−1 for odd k and at least 2k for even k.

The primitive ideal B O has coordinate slots kb,kb. In the even tied case the cross column is absorbed by that ideal. Otherwise its leading valuation is odd, and a basis of valuations 0 and 1 can place it in the latter direction. That slot and the trivial slot form a two-by-two matrix with least valuation k min(a,b)−1 and determinant exponent k(a+b). The remaining primitive slot is kb. This proves the formula and shows exactly why the parity is needed: matching normalized margins as integers is stronger than just having equal valuations.

## Above the ternary base, the old recursion works

If a≥2 every root has valuation at least one, so there was no failure of the existing proof. For a=1 the roots have valuation 1/2. At r≥2 write h=3^(r−1), e=2h. The narrow case still works because the leading power reduced at the upper cyclotomic layer has constant valuation at least e/2=h≥3. In the wide case the old estimate needs a small integrality improvement: a coefficient in degree j<h of the polynomial times a lower basis element has valuation at least (\lceil(v-j)/2\rceil). For the positive integer t=v−j, its excess weighted valuation is (2h\lceil t/2\rceil-t\ge h). For even t=2u this is (2(h−1)u); for odd t=2u+1 it is (2(h−1)u+2h−1). Higher-degree terms gain at least h when first reduced modulo the lower cyclotomic relation, exactly as before. The same conductor rows therefore split, now seeded by the exact ternary list. No other exception occurs.

At side 27 and four scales the C=13 list is **0×19, 2×5, 6×3**. The C=7 list, with a different trivial/primitive margin, is **0×19, 2×5, 5, 6, 11** despite the same Boolean stencil. Below is a finite replay for 144 examples; the proof gives the uncensored profile in every case.

```js
function centerSmith(N,m,p,K,C){
 const mod=p**K, norm=x=>(x%mod+mod)%mod;let row=Array(N).fill(0);row[0]=1;
 for(let j=0,d=1%N;j<m;j++,d=2*d%N)row=row.map((a,i)=>norm(C*a+row[(i+d)%N]+row[(i-d+N)%N]));
 const A=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>row[(i-j+N)%N]));
 const vp=x=>{if(x===0)return K;let s=0;while(x%p===0){s++;x/=p;}return s;};
 function inv(a,b){let u=1,v=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}return u;}
 const counts={};
 for(let k=0;k<N;k++){
  let e=K,r=k,c=k;
  for(let i=k;i<N;i++)for(let j=k;j<N;j++){const h=vp(A[i][j]);if(h<e){e=h;r=i;c=j;}}
  if(e===K){counts[K]=(counts[K]??0)+N-k;break;}
  [A[k],A[r]]=[A[r],A[k]];for(let i=0;i<N;i++)[A[i][k],A[i][c]]=[A[i][c],A[i][k]];
  const pe=p**e,b=mod/pe,it=inv(A[k][k]/pe,b);
  for(let i=k+1;i<N;i++){const u=((A[i][k]/pe*it)%b+b)%b;for(let j=k+1;j<N;j++)A[i][j]=norm(A[i][j]-u*A[k][j]);}
  counts[e]=(counts[e]??0)+1;
 }
 return counts;
}
function vp(x){let s=0;while(x%3===0){x/=3;s++;}return s}
function s3(r,v,a,b){const h=3**(r-1),e=2*h;if(r===1){if(a===b&&v%2===0)return [v,v,v];return [v*Math.min(a,b)-1,v*b,v*(a+b-Math.min(a,b))+1].sort((x,y)=>x-y);}
 const q=s3(r-1,v,a,b),d=2*v;if(d<h)return Array(e).fill(0).concat(q.map((x,i)=>x+(i>=h-d?1:0)));
 const arr=Array.from({length:e},(_,i)=>Math.max(0,Math.ceil((d-i)/e)));for(let i=0;i<h;i++)arr[(d-h+i)%e]--;return arr.concat(q.map(x=>x+1)).sort((x,y)=>x-y);
}
for(let r=1;r<=4;r++)for(const C of [7,13,19,25,31,37])for(const m of [1,2,3,4,6,11]){
 const got=centerSmith(3**r,m,3,11,C),pred={};
 for(const s of s3(r,m,vp(C+2),vp(C-1)))pred[Math.min(11,s)]=(pred[Math.min(11,s)]??0)+1;
 if(JSON.stringify(got)!==JSON.stringify(pred))throw [r,C,m,got,pred];
}
```

Three archived transfers: [the four-vertex Hamilton XOR gate](https://github.com/eliottcassidy2000/math/blob/1f8974d364ec6b613dd4fe65cae2d104edcc4e3b/research/k4-hamilton-xor-and-rule90-sierpinski-overlap.md) separates the equal parity cases; [the three signed modular root clocks](https://github.com/eliottcassidy2000/math/blob/ad4b13e4d8ba923c86895203cf8a43a0fe467cce/research/witt-scalar-multiple-subfield-norms-divisor-profile.md) keep shared trace directions named; [the ternary line-erasure cap](https://github.com/eliottcassidy2000/math/blob/53b38aa95a61638a0075e0e0cdad82ebd481cca7/research/gilbreath-line-kernel-distinct-bank-maximal-arc-rigidity.md) is a distinct example where ternary incidence changes the exact receipt. This is an integral finite overlap calculation, not a height or absolute-shtuka result.
