# The exact Ferrers star correction and four tied corner entries

Fix a nonzero diagonal in the marked upper-tile model. Normalize the covariance spectral masses by Q^(n−2a) as in the [rectangle spectrum](shannon_ferrers_fourier_rectangle_noise_geometry_20261210.md), so the total mass is V_n rather than one. Use the same rectangle experiment with a uniform pivot, but now **discard draws whose random tail columns beyond the pivot are empty**, without renormalizing. Multiply the resulting measure by n.

On every support occupying at least two rows this gives the exact spectral mass, not just an approximation. On a nonempty star (one row i with edge columns T, T⊆{i+1,…,n}), subtract exactly

    Q^-n (Q−1)^|T| [Q−2+2·1_(|T|≥2)].

Discard the remaining mass at the empty support. These rules describe the full finite spectral-support measure.

Consequently the exact absolute loss of scaled covariance from fully resampling just entry (r,c), r<c, is

    I(r,c) = π²(c−r) + π(1−Q^(c−n)) − (Q−1)(Q^-r−2Q^-n),
    π=1−1/Q.

For n≥4 the optimal single refresh has **exactly four tied locations**: r∈{1,2} and c∈{n−1,n}. Among all other entries the loss is strictly smaller. This finite degeneracy is invisible in the limiting rule of choosing a longest edge.

## The negative correction is confined to stars

Refine the [pair-of-witnesses count](shannon_ferrers_exact_variance_and_seam_agreement_covariance_20261210.md) in the proof of the rectangle. For proportional pairs the joint covariance term gives exactly the nonempty-tail rectangle mixture; its independent subtraction is constant in the refresh parameters. For nonproportional pairs, only the first common possible meeting row contributes. Tail proportionality creates a negative joint correction precisely when all columns T of that proportional tail on row i are retained. Thus the monomial affected is the indicated star, regardless of what happens at other rows.

If both vectors first become nonzero at i, the literal pair count for tail support T is (Q−2)(Q−1)^(|T|+2): choose all values of the first vector, a tail multiplier, and one of the Q−2 incompatible leading values of the second. If the first positions differ, the later vector must have support at least two, and both orientations together contribute 2(Q−1)^(|T|+2) exactly when |T|≥2. Under the variance/covariance normalization the common factor becomes Q^-n (Q−1)^|T|. This proves the star formula and exactness away from one row.

## Sum supports through a given entry

A pivot i in [r,c−1] gives the entry when its row and ordinary column are both kept, probability π²; the tail is automatically nonempty. At pivot i=c the column is forced, but at least one later column must also be present, giving π(1−Q^(c−n)). No other pivot contributes. Sum the negative star corrections over T containing c: the Q contribution totals Q(Q−1)Q^(n−r−1) and the singleton correction subtracts 2(Q−1), all multiplied by Q^-n. This gives the exact I.

Increasing r by one at fixed c changes I by −π²+(Q−1)²Q^(-r−1), zero at r=1 and negative thereafter. Increasing c by one at fixed r changes I by π²[1−Q^(c−n+1)], positive until the last step, where it is zero. Hence the four claimed entries, and no others, are optimal. Dividing I by V_n gives the correlation loss, and an independent refresh probability θ multiplies it by θ exactly.

## Exact binary replay

This enumerates every upper tile over F_2 through size six, makes the Walsh transform of its conditional expected kernel size, and independently checks the formula at every entry (all arithmetic stays in the exact dyadic range of JS numbers).

```js
for(let n=2;n<=6;n++){
 let e=[];for(let r=1;r<=n;r++)for(let c=r+1;c<=n;c++)e.push([r,c]);const N=2**e.length,S=new Float64Array(N);
 for(let u=0;u<N;u++){
  let rows=new Uint32Array(n);e.forEach(([r,c],b)=>rows[r-1]|=((u>>b)&1)<<(c-1));let z=1<<n;
  for(let x=1;x<1<<n;x++){
   let j=31-Math.clz32(x&-x),ok=true;
   for(let i=0;i<=j;i++){let a=rows[i]&x,v=0;while(a){v^=1;a&=a-1;}if((v^(x>>i&1))!==0){ok=false;break;}}
   if(ok)z+=1<<(j+1);
  }S[u]=z;
 }
 for(let h=1;h<N;h*=2)for(let i=0;i<N;i+=2*h)for(let j=i;j<i+h;j++){let a=S[j],b=S[j+h];S[j]=a+b;S[j+h]=a-b;}
 for(let k=0;k<e.length;k++){let [r,c]=e[k],v=0;for(let u=1;u<N;u++)if(u>>k&1)v+=(S[u]/N)**2*2**(-n);
 let target=(c-r)/4+(1-2**(c-n))/2-2**(-r)+2**(1-n);
 if(v!==target)throw Error([n,r,c,v,target]);}
}
```
