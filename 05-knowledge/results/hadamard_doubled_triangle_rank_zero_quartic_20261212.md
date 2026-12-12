# Totally isotropic voltage planes: a quartic-only critical group reader

This closes the missing rank-zero case of the [all-prime positive-rank computation](https://github.com/eliottcassidy2000/math/blob/d09f45ba3458b9d5d99abf32536aa5e73eda100d/05-knowledge/results/hadamard_doubled_triangle_all_prime_critical_positive_rank_20261212.md) for rank-two covers of the doubled triangle. The p-primary group is already known to be killed by p²; its valuation e is already known from the directional norm test. We find its generator count b without building a matrix of order p².

On a totally isotropic plane the leading homogeneous part of the scalar group-ring determinant is a multiple of the quartic P. It is not identically zero: projecting off s maps the line injectively to a projective line in the u-plane, whereas P=0 in that plane is the irreducible reciprocal image of the conic A²+B²+C²=0. It has no extra coordinate-line component (no coordinate divides P). There is no totally isotropic plane at p=5 or 7, since the quadric determinant has nonsquare class 3 at those primes.

Choose a chart where the coefficient of Y⁴ is nonzero; a nonzero quartic cannot vanish on all p+1 chart directions. Let q(T) be the monic polynomial proportional to P(1,T), and let v,w be the degree-at-most-three remainders of T^p,T^(p+1) modulo q. Define

```
if v is constant:  d = 0
otherwise:         d = 2 + rank([[v2,w2],[v3,w3]]) over F_p
b = 4p - 1 - d
```

Then the elementary factors `(p,p²)` occur `(2b-e,e-b)` times. This is an exact dictionary for every marked deck plane and every p>=5, together with the rank-one and rank-two formulas. If q is separable, the smaller correction d=3 occurs exactly when its four geometric roots admit the Frobenius permutation by a fractional linear transform; d=4 otherwise. The test comes from asking whether multiplying v by some nonzero linear denominator gives a linear remainder. With four distinct roots a common zero of numerator and denominator cannot occur, since the other three images would then coincide. This is equivalently a cross-ratio test.

## Why only six coordinates can affect the length

In k[[X,Y]], divide out the unit in the determinant to put its equation in monic form of degree four in Y. This can be obtained by successive division modulo powers of X by the degree-four distinguished polynomial. Its coefficients at Y^i have X-order at least 4-i: the preparation preserves the multiplicity four and the leading binary form. Equivalently in the scaled variable T=Y/X the prepared equation has the form `q(T)+X² q_2(T)+O(X³)`, with all correction polynomials of degree <4. To see this directly, substitute Y=XT in the scalar determinant and divide by X⁴. It is q up to a unit and terms divisible by X², since the degree-five part in logarithmic coordinates vanishes by inversion. When preparing the scaled relation, reduce the degree-six term modulo q; this gives q_2 after dividing by the leading quartic coefficient. The absence of degree five is preserved.

Over k[[X]], the quotient has free basis 1,Y,Y²,Y³. Imposing X^p first gives length 4p. Now the (i,j) coefficient of multiplication by Y^p has the form `X^(p+j-i) M_ij(X)`, where M is multiplication by T^p in the scaled quartic algebra. Indeed expand `Y^p Y^j = X^(p+j) T^p T^j` and convert back to powers of Y. Thus only six domain coordinates (columns Y^j X^h with j+h<=2) and six image coordinates (rows Y^i X^(p-delta), 1<=delta<=i<=3) can participate modulo X^p.

Group columns by j+h and rows by i-delta. The constant term of M gives three blocks of sizes 3x1, 2x2, 1x3. The middle block is exactly the displayed test on v,w. The first and last blocks each have rank one unless v is constant: the first lists the nonconstant coefficients of v, and the last lists the T³ coefficients of v,Tv,T²v, whose vanishing successively forces v3=v2=v1=0. The X² correction can enter only from the unique first-block column to the unique last-block row. If v is not constant it cannot change rank because the first block already detects that column. In this case the middle block cannot have rank zero (vanishing v2,v3 would force v1=0 from w2).

If v is constant, q has just one distinct root (Frobenius is injective on geometric points), so it is a fourth power. Translate that root to zero using a linear shear in X,Y, which preserves the two p-power relations. In the scaled algebra `T^4 = -X² q_2(T) mod X³`. Since p>=11, `T^p = -X² T^(p-4) q_2(T) = 0 mod X³`. Thus the one potential mixed entry is zero too. Subtract d from 4p and subtract the free generator to obtain b.

## Checked split primes

At p=11 all 24 ruling planes have multiplicities (28,11). At p=13 the 28 planes split into 16 planes of type (40,8) and **12 fourth-power planes** of type (46,5). The deeper degeneracy changes even the generator count, not just the order. The replay below checks the quartic formula against multiplication by the literal determinant in the p²-dimensional group ring and obtains the valuation from the directional rule.

```js
const run=p=>{const m=x=>(x%p+p)%p,inv=x=>{for(let i=1;i<p;i++)if(m(x*i)===1)return i;throw Error('inverse');};
const Q=([a,b,c,s])=>m(3*(a*a+b*b+c*c)+4*s*s),P=([a,b,c])=>m(a*a*b*b+a*a*c*c+b*b*c*c);
const V=[];for(let u=0;u<p**4;u++){let v=Array.from({length:4},(_,i)=>Math.floor(u/p**i)%p);if(v.find(z=>z)!==1||Q(v))continue;V.push(v);}
const rank=A=>{let h=0;for(let j=0;j<A[0].length&&h<A.length;j++){let k=A.findIndex((r,i)=>i>=h&&r[j]);if(k<0)continue;[A[h],A[k]]=[A[k],A[h]];let z=inv(A[h][j]);for(let i=h+1;i<A.length;i++){let f=m(A[i][j]*z);if(f)for(let l=j;l<A[i].length;l++)A[i][l]=m(A[i][l]-f*A[h][l]);}h++;}return h;};
function direct(a,b){
 const mark=([u,v,w,s])=>[u,v,m((2*s-u+v+w)*inv(2)),m((2*s-u+v-w)*inv(2))];
 const x=mark(a),y=mark(b);
 const D=Array(2*p*p).fill(0);
 const e=(i,j)=>[x[i]*j,y[i]*j],add=(u,v)=>u.map((z,i)=>z+v[i]),neg=u=>u.map(z=>-z);
 const X=[[0,0],e(0,1)],Y=[e(2,1),e(3,1)],Z=[[0,0],e(1,1)];
 const bin=(n,k)=>{let z=1;n=m(n);for(let i=1;i<=k;i++)z=m(z*(n-i+1)*inv(i));return z;};
 function put([a,b],coef){for(let i=0;i<p;i++)for(let j=0;j<p;j++)D[i*p+j]=m(D[i*p+j]+coef*bin(a,i)*bin(b,j));}
 put([0,0],64);for(const L of [X,Y,Z])for(const u of L)for(const v of L)put(add(u,neg(v)),-4);
 for(const u of X)for(const v of Y)for(const w of Z){const t=add(add(u,v),neg(w));put(t,-1);put(neg(t),-1);}
 const A=Array.from({length:p*p},(_,j)=>Array.from({length:p*p},(_,i)=>{const a=Math.floor(i/p)-Math.floor(j/p),b=i%p-j%p;return a<0||b<0?0:D[a*p+b];}));
 return p*p-rank(A);
}
const comb=(a,b,t)=>a.map((x,i)=>m(x+t*b[i]));
const H={};let count=0, seen=new Set;
for(const a of V)for(const b of V){
 if(a===b||Q(comb(a,b,1))||!P(b))continue;
 let key=[b,...Array.from({length:p},(_,t)=>comb(a,b,t))].map(v=>v.map(z=>m(z*inv(v.find(w=>w)))).join(',')).sort().join('/');
 if(seen.has(key))continue;seen.add(key);
 const f=Array(5).fill(0);
 // Recover F4(1,T)=P(a+Tb) by interpolation via finite differences.
 const val=Array.from({length:5},(_,t)=>P(comb(a,b,t)));
 let d=[1],fact=1;
 for(let i=0;i<=4;i++){for(let j=0;j<=i;j++)f[j]=m(f[j]+val[0]*d[j]*inv(fact));for(let j=0;j<4-i;j++)val[j]=m(val[j+1]-val[j]);fact=m(fact*(i+1));d=[0,...d].map((x,j)=>m(x-i*(d[j]||0)));}
 const lc=inv(f[4]);for(let i=0;i<5;i++)f[i]=m(f[i]*lc);
 let v=[1,0,0,0];
 function mt(v){return [0,...v.slice(0,3)].map((x,i)=>m(x-v[3]*f[i]));}
 for(let i=0;i<p;i++)v=mt(v);
 const w=mt(v);
 
 const R=!v.slice(1).some(Boolean)?0:2+rank([[v[2],w[2]],[v[3],w[3]]]);
 const len=direct(a,b);if(len!==4*p-R)throw Error(JSON.stringify({a,b,R,len,f}));
 
 let e=-2;for(const v of [b,...Array.from({length:p},(_,t)=>comb(a,b,t))]){
 const S=m(v.slice(0,3).reduce((z,u)=>z+u*u,0)),R=m((v[0]*v[1]*v[2])**2);
 e+=P(v)?4:m(2*S**3+3*R)?6:8;
 }
 const k=(2*(len-1)-e)+','+(e-(len-1));H[k]=(H[k]||0)+1;count++;

}
if(count!==2*(p+1))throw Error(count);
return H;};
for(const p of [11,13])console.log(p,run(p));
```
