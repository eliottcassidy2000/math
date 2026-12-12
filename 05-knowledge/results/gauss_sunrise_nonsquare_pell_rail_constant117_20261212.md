# A Pell family outside the shifted-square rails, with constant primitive entry 117

The [three one-shared-slot rails](https://github.com/eliottcassidy2000/math/commit/740148009cc7613ab19d845311c8c9ac0044101a) all give T=x²+10. [Euler's two-shared-slot example](https://app.slack.com/archives/C0CR5PHT4LR/p1797048347507809?thread_ts=1797047248.090959&cid=C0CR5PHT4LR) shows that one prime parameter lies outside that family. Here is a different **infinite Pell family disjoint from all three**, with two certified prime examples, 563 and 213203252363, and no assertion of infinitely many prime members.

Let
```
   w_n + u_n sqrt(29) = (824 + 154 sqrt(29)) (9801 + 1820 sqrt(29))^n,
   v_n = (9w_n+55u_n)/26,       q_n = (u_n+v_n)/9.
```
For each n≥0, these are positive integers and the primitive triple
```
               (117, q_n u_n, q_n v_n)
```
has reciprocal parameter
```
           T_n = (q_n²+94)/13 = ((u_n v_n)/13+81)/13 .
```
All T_n are distinct positive odd integers with T_n≡3 mod 5, so T_n−10 is not a square. The family contributes
```
     log X / [2 log(9801+1820 sqrt(29))] + O(1)
```
additional inhabited parameters up to X, disjoint from the three one-shared-slot families. As T_n≥11 is an integer, its positive section is nontorsion by [the torsion denominator test](https://github.com/eliottcassidy2000/math/commit/fd5a9aabebbc96bdbe9b54e65dfe64bc793ac3d2), so each such parameter has infinitely many positive rational sections (not infinitely many integer triples at fixed sum).

## Derivation and congruences

Mark a normalized coordinate r/s. Split the other two in coprime ratio u:v. Then the reciprocal invariant is
```
           T = s/r + s(u+v)²/[uv(s−r)].
```
On the square-oriented chart uv=rs, fixing λ=(u+v)²/(s−r) changes the condition into
```
   r u² + r v² − (λ−2r)uv = −λr²,      T=(s+λ)/r.
```
With r=13, λ=81 and w=(26v−55u)/9 this is w²−29u²=−8788. The seed (u,v)=(154,611) gives w=824. Multiplying by 9801+1820sqrt(29) preserves the norm.

The following small residues close the orbit without thinning it:
* Modulo 26 the unit acts by −1 on w,u, since 9801≡−1 and 1820≡0. Thus v is always integral and u stays nonzero modulo 13. The conic forces 13|uv and hence 13|v. Dividing the conic by 13 gives u²+v²−55s=−1053, where s=uv/13. Modulo 13, u²≡154²≡4 and v≡0, so s≡10 and T is integral.
* Every common prime of u,v would divide 81·13² by the conic. Thirteen is excluded by u, and 3 is excluded by the Pell norm: u≡0 mod 3 would force w²≡2 mod 3. Hence gcd(u,v)=1. The same norm forces w≠0 mod 3.
* The conic gives (u+v)²=81(s−13), so q is integral, s=q²+13; equivalently q=(w+9u)/26. Then 3∤q because w≠0 mod 3, and 13∤q because s≡10 mod 13. Thus gcd(q,117)=1.
* The unit acts as the identity modulo 5, so w,u,v and therefore T are fixed modulo 5. The seed gives T≡3. Parity of u remains even, since the unit has odd constant part and even sqrt(29) coefficient, hence T is odd.

The constructed triple has total 117+q(u+v)=9s, so its normalized first coordinate is 13/s and the other two are in ratio u:v. It is primitive since gcd(qu,qv)=q and gcd(q,117)=1. The positive embedding gives q_n asymptotic to a positive constant times the unit to the nth power, proving growth and the count. In particular the constant entry does not come from a subsequence or a normalization after the fact.

The first two parameters are prime by trial division through their square roots. The corresponding primitive triples are (117,13090,51935) and (117,5009515029050,19935265496575). This is an explicit extra inhabited family beyond the one-shared-slot selector, not a classification of all inhabited parameters.

## Replay

The exact integer loop checks the first 160 levels, and the final loop certifies the first two primes.

```js
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
const eco=(a,b,c)=>{const S=a+b+c;return [S*(a*b+a*c+b*c),a*b*c]};
let w=824n,u=154n,last=0n;
for(let i=0;i<160;i++){
 if(w*w-29n*u*u!==-8788n)throw Error("norm");
 let V=9n*w+55n*u;if(V%26n!==0n)throw Error("chart");
 let v=V/26n;let q=(u+v)/9n;if(q*9n!==u+v||gcd(q,117n)!==1n)throw Error("primitive port");
 let s=u*v/13n,T=(s+81n)/13n;
 if(s*13n!==u*v||T*13n!==s+81n||T%10n!==3n||gcd(u,v)!==1n||T<=last)throw Error("selector");
 if(13n*T!==q*q+94n)throw Error("shifted square");
 const [p,d]=eco(117n,q*u,q*v);
 if(p!==T*d)throw Error("reciprocal invariant");
 last=T;
 [w,u]=[9801n*w+52780n*u,1820n*w+9801n*u];
}
console.log("160 exact levels");
for(const T of [563n,213203252363n]){
 for(let p=2n;p*p<=T;p++)if(T%p===0n)throw Error("composite: "+p);
}
```
