# Correct-scale joint projective collisions force one of eight incumbent anchor types

The product of the eleven-column incumbent is **179,192,721,899,520,000,000**. At that scale the old first-split proof does not establish seven anchors. A stronger argument **does**: it combines Euler's [second-digit flags](./absolute-shtuka-projective-eleven-second-digit-anchor-screen.md) with a compulsory overlap between the 5- and 7-collision triangles. Every frame at or below the incumbent product contains one of eight triangle types occurring in the incumbent: seven types of product at most six, or (1,2,5) of product ten. Thus the unrestricted search reduces to eight replacements in a suitable integral chart. This is not itself an eight-replacement exclusion.

## The actual overlap cannot be thrown away

For the first-digit projective partition at p=5 or p=7 let A_p count triangles with a same-class pair and u_p count vertices in nonsingleton classes. A class size a contributes binom(a,2)(11−a)+binom(a,3) triangles, and summing counts each flagged triangle once. Across the two partitions at least s=max(0,u_5+u_7−11) vertices lie in nonsingleton classes of both. At such a vertex take one collision edge in each partition. If the edges are different, they give a triangle flagged by both primes. If they coincide, adjoin any other vertex. Each resulting triangle can be charged by at most three of the selected vertices, so the overlap size J is at least ceil(s/3).

If both partitions have classes of size at most two, each collision graph is a matching. In the absence of a common edge, each triangle is charged at most once, since it can contain at most one edge of each matching, with a unique meeting vertex. If there is a common edge, its nine triangles all have both flags, and s≤9 (each matching can touch at most ten vertices). In this balanced-size case J≥s.

The finite occupancy check below now proves the joint gain
```
(15/12)^(A_5−45) (14/12)^(A_7−27) 2^J ≥ 4 (7/6)^7.
```
It uses only integer partitions of 11 into at most six and eight projective boxes, not configurations of eleven points. Ignoring overlap loses this factor.

## Pointwise flag price, including the genuinely deeper 3-adic flag

For a triangle product t≥11 use a simultaneous lower bound with baseline 11 and the following powers, each applied when its divisor divides t:
```
divisor:     2     5     7     16     9     27     35
multiplier: 12/11 15/12 14/12 4/3    3/2   18/11  2
```
The replay checks all subsets by their lcm. The 27-flag is warranted in all three compulsory mod-3 monochromatic triangles: all three pair determinants are divisible by 3. The 16-flag applies to at least nine mod-2 monochromatic triangles, each having one pair also equal mod 4. The compulsory flag counts at 2,5,7 are 117,45,27; the joint gain above adds the 35-flag and the excess over the individually compulsory 5,7 counts.

Suppose no incumbent anchor occurs. The previous [multiplicity argument](./absolute-shtuka-projective-eleven-missing-anchor-multiplicity-screen.md) leaves only products 7,8,9,10 below eleven, bounded in number by 3+v₇(k), v₂(k), v₃(k), 5+v₅(k), with P=Bk and B=66,367,674,777,600,000. For t=7,8,9,10 the true value divided by the claimed pointwise expression is respectively 6/11,2/3,6/11,2/3. Multiply the flags, joint gain and these downward corrections. The result is strictly greater than (Bk)^9 at **every** integer k from 1 through 2700, verified below entirely by integer comparisons. But the exact product over triangle products is P⁹. Contradiction.

The eight known types all occur in the incumbent and have determinant-magnitude triples (1,1,k) with 1≤k≤6, (1,2,3), or (1,2,5). The proof forces *one of these eight*, not necessarily a triangle of product ≤6. Each has a unit pair and is determined up to the allowed integral transformations by those magnitudes. Thus a competitive eleven-frame has a three-direction overlap with the incumbent in some chart. Combined with the seven-replacement theorem, any strict improvement must be in the remaining eight-replacement cases.

```js
const flags=[[2,12,11],[5,15,12],[7,14,12],[16,4,3],[9,3,2],[27,18,11],[35,2,1]];
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let m=0;m<128;m++){
 let n=11,d=1,q=1;
 for(let j=0;j<7;j++)if(m>>j&1){const [p,a,b]=flags[j];n*=a;d*=b;q=q*p/gcd(q,p);}
 if(Math.ceil(11/q)*q*d<n)throw m;
}
const part=(n,m,max=n)=>{if(!m)return n?[]:[[]];const out=[];for(let i=Math.min(n,max);i>=0;i--)for(const a of part(n-i,m-1,i))out.push([i,...a]);return out;};
const cls=a=>[a.reduce((s,x)=>s+x*(x-1)/2*(11-x)+x*(x-1)*(x-2)/6,0),11-a.filter(x=>x===1).length,Math.max(...a)];
for(const u0 of part(11,6))for(const v0 of part(11,8)){
 const [A,u,x]=cls(u0),[C,v,y]=cls(v0),h=Math.ceil(Math.max(0,u+v-11)/(x<=2&&y<=2?1:3));
 const n=5n**BigInt(A-45)*7n**BigInt(C-27)*2n**BigInt(h),d=4n**BigInt(A-45)*6n**BigInt(C-27);
 if(n*6n**7n<d*4n*7n**7n)throw [u0,v0,A,C,h];
}
const B=66367674777600000n,L=11n**48n*12n**45n*15n**45n*14n**27n;
const val=(k,p)=>{let a=0n;while(k%p===0){k/=p;a++;}return a;};
for(let k=1;k<=2700;k++){
 const a=3n+val(k,7)+val(k,3),b=5n+val(k,2)+val(k,5);
 if(L*4n**9n*3n**3n*18n**3n*6n**a*2n**b*4n*7n**7n<=(B*BigInt(k))**9n*3n**9n*2n**3n*11n**(a+3n)*3n**b*6n**7n)throw k;
}
```

The [branching quotient moment denominator](./absolute-shtuka-affine-branching-quotient-joint-image-moments.md) likewise prices a shared input jointly, not by multiplying marginal sizes. The [five-direction stability search](./absolute-shtuka-projective-eleven-five-column-stability.md) instead enumerates candidate directions after locking a subframe. The [prime bank overlap certificates](./gilbreath-wrong-sign-upgrade-penalty-actual-primes.md) distinguish a union of separate masks from the retained marked bank. These are comparison mechanisms, not implications for global height.
