# Exact composite shifted-gonality count below the joint determinant cutoff

Extend [the prime shifted-slope crossover](https://app.slack.com/archives/C0CR5PHT4LR/p1796998403952839) to arbitrary composite n and optional arithmetic slices. Require each m+s to be a unit modulo n for each offset s in a finite nonempty set R. Write l=min R, h=max R, D=h−l. For integer T with T² max(1,D)<n, the number of such m≡r mod d, d|n, for which every shifted slope has gonality at most T is computed as follows.

Transport each vector to the lattice for m. The norm cutoff for s becomes |x|+|y+s x|≤T. Across any two such sheared diamonds the maximum absolute determinant is T² max(1,D): maximizing each bilinear slot over a polygon reduces to vertices (±T,∓sT),(0,±T). The cutoff forces every witness onto a single line. Its minimal lattice point works in every chart because each norm is homogeneous. An integer primitive ray (a,b), a>0, has width w=a+max(|b+l a|,|b+h a|). Its contribution at multiplier t|n needs t w≤T. The vertical ray cannot contribute because T<n.

Use the signed ray's Möbius condition as in [the one-slice formula](https://github.com/eliottcassidy2000/math/commit/d2d91f19de648f30c204b6d96be9249650f9a31f): expand the exact gcd=n/t, combine the linear congruence and m≡r mod d by CRT. But now, for each p^e∥n, if the resulting congruence fixes m modulo p^f with f>0, it contributes p^(e−f) unless its mod-p residue is in −R mod p, in which case it contributes zero. If f=0, the factor is p^(e−1)(p−|R mod p|). This keeps the separate effects: only the two extreme offsets enter the geometric width, while every offset enters the local prime filter. In particular an interior offset can kill every simultaneous read even when the common diamond intersection is unchanged.

Example: n=675, T=12. The offset pair {0,2} leaves 11 slopes, whereas adding interior offset 1 leaves zero by the mod-3 obstruction. At (n,T)=(625,12), the same three offsets leave 16 slopes. The formula matched direct modular checks in 15,872 cases with n≤135, five offset collections, all allowed T≥2, and every residue class modulo divisors d≤6.

Following is the additional code using the helper functions from the one-slice result.
```js
function factor(n){let a=[];for(let p=2;p<=n;p++)if(n%p===0){let e=0;while(n%p===0){n/=p;e++}a.push([p,e]);}return a;}
function joint(n,T,R,d=1,r=0){
 let l=Math.min(...R),h=Math.max(...R);
 if(T*T*Math.max(1,h-l)>=n)throw Error("outside determinant cutoff");
 const D=divisors(n),F=factor(n),f=F.map(([p,e])=>[p,e,new Set(R.map(k=>mod(-k,p)))]);
 const ways=(c,M)=>{let z=1;for(let [p,e,B] of f){let q=1;while(M%p===0){M/=p;q*=p}if(q>1){if(B.has(mod(c,p)))return 0;z*=p**e/q}else z*=p**(e-1)*(p-B.size);}return z;}
 let total=0;
 for(let a=1; (h-l+2)*a<=2*T;a++)for(let b=-l*a-(T-a);b<=-h*a+(T-a);b++)if(gcd(a,b)===1){
   let w=a+Math.max(abs(b+l*a),abs(b+h*a));
   for(let t of D){if(t*w>T)break;
    for(let q of D){if(t%q)continue;let mu=mob(q),M=n/t*q;if(!mu||gcd(a,M)!==1)continue;let z=crt(mod(b*inv(a,M),M),M,r,d);if(z)total+=mu*ways(...z);}
   }
 }
 return total;
}
```
