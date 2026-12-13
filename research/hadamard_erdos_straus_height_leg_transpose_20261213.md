# Erdős–Straus: transposing a primitive leg and its height

The [primitive-port graph](erdos_straus_primitive_port_geometry_20261213.md) writes the two positive rows as
`pw+1=4tuv` (Type I) and `p+w=4tuv` (Type II), with `u+v=hw`. Keep p prime, fix positive coprime u,h, and suppose p does not divide uh. Eliminating w leaves the exact two tests:

| Row | Integer to factor | Required positive divisor d |
|---|---|---|
| I at (u,h) | pu+h | d ≡ −p (mod 4uh) |
| II at (u,h) | hp+u | d ≡ −1 (mod 4uh) |

Indeed the two factorizations are `pu+h=(4tuh−p)v` and `hp+u=(4tuh−1)v`, respectively. Given the displayed divisor, use v=N/d and t=(d+p)/(4uh) or (d+1)/(4uh). Reduce modulo h to get v≡−u in either row; the Type I reduction cancels p. Since the integers to factor are themselves coprime to u, v is coprime to u. Thus w=(u+v)/h is a positive integer and the corresponding original port equation follows. Conversely each primitive row yields the specified positive divisor. At fixed (u,h), the overlap of the two prime inventories divides h²−u². This specializes the [divisible-pair inventories](https://github.com/eliottcassidy2000/math/commit/015931bd47ba53ee17d6e781ca6d6596493af7aa) at u=1.

## Two charts, one factorization

Switching marked data (u,h) to (h,u) exchanges the integers to factor. In particular when p≡1 mod 4uh, the **same acceptance test** and same divisor d give a bijection between Type I at (u,h) and Type II at (h,u):
```
v is unchanged
t_II = t_I - (p−1)/(4uh)
w_I = (u+v)/h,             w_II = (h+v)/u.
```
Both t are positive, since both are computed from the positive divisor d. This is an exact marked bijection, including nontrivial changes in the ports. It is not a witness-existence theorem; an empty divisor list matches another empty list.

For p=17, (u,h)=(2,1) and d=7, Type I gives v=5,t=3,w=7 and denominators (6,15,510). Its Type II partner swaps u and h, gives v=5,t=1,w=3 and denominators (5,34,170). For p=73 and (u,h)=(1,2), d=15 gives the Type I example (22,110,4015) at port 3 and the Type II example (20,292,730) at port 7. The latter are the two separate 73 examples often found by different searches; the shared integer is 75.

Exact replay over primes p≤5000 and coprime 1≤u,h≤12 on p≡1 mod 4uh gives 2939 marked trials and 1531 matching divisors:
```js
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
let trials=0,hits=0;
for(let p=5;p<=5000;p+=4) {
  let prime=true;
  for(let j=2;j*j<=p;j++) if(p%j===0) prime=false;
  if(!prime) continue;
  for(let u=1;u<=12;u++) for(let h=1;h<=12;h++) {
    const L=4*u*h, M=p*u+h;
    if(gcd(u,h)!==1||h>=p||(p-1)%L!==0) continue;
    trials++;
    for(let d=L-1;d<=M;d+=L) if(M%d===0) {
      hits++;
      const v=M/d,t1=(d+p)/L,t2=(d+1)/L,w1=(u+v)/h,w2=(h+v)/u;
      if(!Number.isInteger(w1)||!Number.isInteger(w2)||gcd(u,v)!==1||gcd(h,v)!==1||
         4*t1*u*v!==p*w1+1||4*t2*h*v!==p+w2) throw Error([p,u,h,d]);
    }
  }
}
console.log(trials,hits);
```
