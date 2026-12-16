# Exact density of a shifted-norm valuation certificate

The [shell-37 certificate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2051044ff3e117a78a3f6591a8078897657af90c/sources/three-point-eisenstein-two-sided-inert-prime-shell-grid.md) certifies odd inert-prime valuations for a list of shifted norm candidates at depths (263,391). Instead of freezing every square residue to this example, retain **all depths where the same named inert primes have valuation exactly one**. Its natural density is exactly

    542638080 / 1096646353564435045859566825641304922623
    ≈ 4.9481592515 × 10^−31.

This is the density of this particular witness system, not the density of all depths where the norm shells fail. The method works for any consistent finite certificate of this type.

## Split the first digit from the valuation test

Let N=7^n·349^m. For each odd inert prime q used as a witness, each assigned shifted value tN−d gives a target N≡d/t mod q; t is a unit at these q. The targets at the same prime agree mod q because the base point is consistent. Taking logs with a primitive root of F_q makes these first-level tests one affine congruence in (n,m) per q. In the shell-37 case the first-level affine lattice L is the translate by (263,391) of the integer lattice with column Hermite basis

    (218182644493297494970960, 0),
    (37943961190254146132560, 6589960).

Its index is 1437814899905050759958827561600. The q=2 witnesses are automatic because 4 divides the corresponding t and N is odd.

Now put f_q(x)=(x^(q−1)−1)/q mod q for units x mod q². This Fermat quotient is additive under multiplication. On units with a prescribed first digit mod q it bijects the q possible lifts with F_q: multiplying by 1+qz adds −z. Consequently each forbidden q² target d/t excludes precisely one value of the linear functional

    n·f_q(7) + m·f_q(349)  (mod q).

Count distinct second-digit targets, not the number of shifted norm equations. For example q=11 excludes two lifts here. On the first-level lattice the functional either varies over all q values or is frozen. If it is frozen, a consistent witness already verifies that the constant value is allowed; the factor is then 1, not 1−1/q. In this example the tests at 5 and 23 are frozen; the other fifteen odd tests vary.

Choose free integer coordinates on the first-level lattice. Their residues mod distinct q are independent by CRT, *even if one witness prime divides another witness prime minus one*. The correlations from those divisibilities were absorbed by the first-level lattice. With d_q distinct forbidden lifts at a varying q, the retained density is therefore

    (1 / index(L)) · product over varying q of (q−d_q)/q.

Every valid q² lift can be used, not just the one at the reported start. Relative to the single full square-residue class of that start, the system retains 70928465152715356971509006097973248000 times as many depth pairs. It still gives the same height lower bound at every retained depth. This is a two-level arithmetic count, not an unbounded-shell or linear-height theorem.

## Replay

For each linear congruence A n+B m≡0 mod q−1 intersect the current lattice in coordinates (u,v). If the coefficients in those coordinates are x,y and the modulus is h, let d=gcd(x,h). Then v is divisible by d/gcd(y,d), and for the least such v the first coordinate u is determined modulo h/d. This supplies the two new basis columns. The script verifies every valuation-one certificate and calculates the density exactly.

```js
const rows=[[1,4073,11],[3,5,389],[4,2,2],[7,59,5],[9,41,47],[12,2,2],[13,5,1487],[16,2,2],[19,191,1097],[21,11,17],[25,2843,23],[27,599,5],[28,2,2],[31,5981,269],[36,2,2],[37,3467,5]], n=263n,m=391n;
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const mod=(a,b)=>(a%b+b)%b;
const pow=(a,e,q)=>{let y=1n;for(a=mod(a,q);e;e>>=1n,a=a*a%q)if(e&1n)y=y*a%q;return y;};
const inv=(x,q)=>{if(q===1n)return 0n;let a=mod(x,q),b=q,u=1n,v=0n;while(b){let k=a/b;[a,b]=[b,a-k*b];[u,v]=[v,u-k*v];}if(a!==1n)throw Error("inverse");return mod(u,q);};
const Q=new Map();
for(const [t,qm,qp] of rows)for(const [q,d] of [[qm,6],[qp,-6]]){
 const p=BigInt(q),p2=p*p,x=pow(7n,n,p2)*pow(349n,m,p2)%p2;
 if(mod(BigInt(t)*x-BigInt(d),p2)%p||!mod(BigInt(t)*x-BigInt(d),p2))throw Error("valuation");
 if(q===2)continue;
 if(!Q.has(p))Q.set(p,new Set());
 Q.get(p).add(mod(BigInt(d)*inv(BigInt(t),p2),p2));
}
let a=1n,b=0n,c=1n;
for(const [p,T] of Q){
 let A,B,w=0n,q=p-1n;
 for(let g=2n;g<p;g++){
  const z=new Map();let h=1n;do{z.set(h,BigInt(z.size));h=h*g%p;}while(h!==1n);
  if(BigInt(z.size)===q){w=g;A=z.get(7n%p);B=z.get(349n%p);break;}
 }
 if(!w)throw Error("primitive root");
 const x=mod(A*a,q),y=mod(A*b+B*c,q),d=gcd(x,q),s=d/gcd(y,d),r=q/d;
 const j=mod(-y*s/d*inv(x/d,r),r);
 [a,b,c]=[a*r,mod(a*j+b*s,a*r),c*s];
}
const motion=[], frozen=[];let C=1n,D=a*c;
for(const [p,T] of Q){
 const q=p*p,u=(pow(7n,p-1n,q)-1n)/p,v=(pow(349n,p-1n,q)-1n)/p;
 if((u*a)%p||(u*b+v*c)%p) {motion.push([p,T.size]);C*=p-BigInt(T.size);D*=p;}
 else frozen.push(p);
}
const g=gcd(C,D);
if([a,b,c,C/g,D/g].join()!=="218182644493297494970960,37943961190254146132560,6589960,542638080,1096646353564435045859566825641304922623"||frozen.join()!=="5,23")throw Error("density");
```

## Application to the stronger shell-57 certificate

For [Littlewood's witness system at (761,2022)](https://github.com/eliottcassidy2000/absolute-shtuka/blob/79607579fd0addcd1709d60a45dbd52d12a2d0c1/sources/littlewood-eisenstein-fixed-determinant-shell-57-grid.md), the first-level columns are (511756228640158556853794925129200,0) and (96221983260274923230860064633480,1540). Here 5 and 11 freeze, while 23 has two forbidden lifts. The absolute density with these same witnesses is exactly

    22020096000 / 23113821235073759464736116519985787157144636301
    ≈ 9.5268089928 × 10^−37.

This whole set inherits the fixed-determinant height obstruction H≥√57 N/7>N. To reproduce, replace the replay's initial line with the following and replace the last assertion with expected bases and density above.

```js
const rows=[[1,17,8699],[3,5,4493],[7,53,5],[9,11,23],[13,5,11],[19,827,1493],[21,41,107],[25,47,29],[27,101,5],[31,11,317],[37,23,5],[39,7349,167],[43,5,311],[49,14891,1931]], n=761n, m=2022n;
```
