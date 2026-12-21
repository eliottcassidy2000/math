# Closed prime classes for the Prouhet collar wheel

The [exact common-wheel formula](https://github.com/eliottcassidy2000/math/blob/bb89411c7df49f3d85f953ceb8e4a047239f0a96/research/cauchy-gilbreath-prouhet-collar-exact-drift-wheel.md) reduces forced drift factors to the largest adjusted cyclic gap H(p) over nonzero inverse drifts t, for the two complementary tapes at dilation 3. It has the following closed form for every prime p>=5.

| p mod 9 | 1 | 2 | 4 | 5 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|
| H(p) | (p−1)/3 | (2p+5)/9 | (5p−2)/9 | (5p−7)/9 | (2p+4)/9 | (p+1)/3 |

Precisely the primes with H(p)<=m divide every drift that gives the two m-block tapes a common starting phase. It follows that the product of the mandatory factors is exp((31/10+o(1))m). In fact the size cutoffs in the three pairs of classes are 3m+O(1), (9/2)m+O(1), and (9/5)m+O(1). By the [prime number theorem for fixed progressions](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/fixed%20progressions.pdf#page=2), each reduced class contributes one sixth of its cutoff to the log product, so the constant is (3+9/2+9/5)/3=31/10. This is a lower bound for the least drift, not an asymptotic equality for that drift. The formula and lower bound concern local admissibility only.

## Finite certificate for all sizes, not interpolation

The parent note proves it suffices to evaluate the constant-size list of integer candidates t adjacent to crossings of two starts. Here the formal cyclic maximum can be evaluated even on composite odd p coprime to 9; this is only a device to certify affine formulas, not a claim about nonunit drifts for composite moduli.

Fix p mod 108. For p>8, write c=1/9 modulo p as (1+hp)/9, where h depends only on p mod 9. Reducing ci modulo p for 0<=i<=8 yields (i+d_i p)/9 with d_i the residue of hi modulo 9: the numerator is nonnegative and below 9p. Hence a candidate crossing has affine form Ap+B with denominator dividing 9 times |a_i−a_j|, the latter between 1 and 4, and intercept of absolute value less than 1. Rounding it down and adding one of −1,0,1,2 keeps it affine on the fixed mod-108 progression, with |B|<3. The boundary candidates 1,p−1 have the same bound. A nonzero slope in any comparison within that candidate has magnitude at least 1/36.

Membership of the candidate t in [1,p−1] becomes constant when p>=500. Indeed comparisons to 0 and p have intercept bound 3. At the candidate, a formal start has intercept (i/9)+a_i B of magnitude less than 13. Each comparison which controls wrap, order, or equality of starts modulo p has intercept of magnitude less than 13 as well: for two starts it is (i−j)/9+(a_i−a_j)B. Therefore every nonconstant comparison has stabilized when p>=500 (13*36=468). The sorted sequence of distinct starts, their winding corrections, and their extension marks are now fixed identities, and each adjusted gap in that sequence is an affine function of p throughout the progression.

The code checks the finitely many exceptional p<500, then checks **each** candidate gap at the first two sizes at least 500 in each mod-108 class. It requires that it start below the displayed bound and have no greater slope. It also requires a candidate gap with equality at both sizes. This proves the envelope exactly on the entire progression. It checks 166 small moduli and 334,152 paired affine gap lines. No unproved extrapolation is used.

```js
console.log((()=>{
 const A=[0,2,2,4,3,4,2,2,0], B=[0,2,3,2,4,4,2,2,0];
 const labels=[];for(let i=0;i<9;i++){labels.push([i,A[i]]);if(B[i]!==A[i])labels.push([i,B[i]]);}
 const value=p=>{switch(p%9){case 1:return(p-1)/3;case 2:return(2*p+5)/9;case 4:return(5*p-2)/9;case 5:return(5*p-7)/9;case 7:return(2*p+4)/9;case 8:return(p+1)/3;}};
 const gaps=(p)=>{
 let iv=1;while(9*iv%p!==1)iv++;
 const mod=x=>(x%p+p)%p,F=labels.map(([i,h])=>[mod(i*iv),h]),rows=new Map();
 function add(key,t){if(t<1||t>=p)return;let U=[...new Set(F.map(([a,b])=>mod(a+b*t)))].sort((a,b)=>a-b),E=mod(iv+2*t);rows.set(key,U.map((u,k)=>mod(U[(k+1)%U.length]-u)-Number(u===0||u===E)));}
 add("lo",1);add("hi",p-1);
 for(let i=0;i<F.length;i++)for(let j=0;j<F.length;j++){let [a,b]=F[i],[c,d]=F[j];if(b===d)continue;for(let k=-5;k<=5;k++)for(let h=-1;h<=2;h++)add([i,j,k,h].join(),Math.floor((c-a+k*p)/(b-d))+h);}
 return rows;
 };
 let small=0,large=0;
 for(let p=5;p<500;p+=2)if(p%3){const v=Math.max(...[...gaps(p).values()].flat());if(v!==value(p))throw Error(["small",p,v,value(p)]);small++;}
 for(let r=1;r<108;r+=2)if(r%3){
 let p=r;while(p<500)p+=108;
 const F=gaps(p), G=gaps(p+108);if(F.size!==G.size)throw Error("stable domain");let tight=false;
 for(const [k,arr] of F){const v=G.get(k);if(!v||v.length!==arr.length)throw Error("stable sorting");for(let i=0;i<arr.length;i++){
 let a=arr[i]-value(p),b=v[i]-value(p+108);
 if(a>0||b>a)throw Error(["affine violation",r,k,a,b]);
 if(!a&&!b)tight=true;large++;
 }}
 if(!tight)throw Error(["no stable tight candidate",r]);
 }
 return {small,large};
})());
```
