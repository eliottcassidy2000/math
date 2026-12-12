# Five of eight orders have no alternating square-zero obstruction

For a uniformly chosen labeled symmetric **zero-diagonal** target G over F2 with G^2=0, the [fixed-basis criterion](https://github.com/eliottcassidy2000/math/commit/d1308ca4c4ee177820aae4b97f8be7fb4dd09aa4) has this exact split:

| order n mod 8 | failures |
|---|---|
| 0, 1, 2, 3, 7 | none: every target has a graph root |
| 4 | three quarters of the top quotient-rank layer |
| 5 | the entire top quotient-rank layer |
| 6 | the entire top quotient-rank layer |

The limiting rootable fractions in the exceptional classes are **0.0816513190...** at n=5 mod 8 and **0.2624877458...** at both n=4 and 6 mod 8. These condition on the target diagonal vanishing. They are not the limits for all symmetric square-zero targets, nor for generating a target by squaring a uniform graph.

## Exact count by quotient rank

In odd order n=2m+1 work on the 2m-dimensional symplectic complement W of the all-ones line. In even order n=2m+2 use the marked quotient W from the fixed-basis reduction. There the target is determined by its alternating square-zero operator T on W and any mark v in ker(T). These parameters are in bijection with targets, not just with isometry classes.

For rank r of T (even with 0<=r<=m), choose an isotropic image I of dimension r in W and a nonsingular alternating form on the quotient W/ker(T). This gives
```
J(m,r) = product_(i=0..r-1) (2^(2m-i)-2^i)/(2^r-2^i),
A(r)   = |GL_r(2)| / |Sp_r(2)|.
```
For J, count ordered isotropic bases and divide by the number of all ordered bases of an r-space. To reconstruct T from the alternating form, use the symplectic pairing between I and W/I^perp to send the quotient isomorphically onto I. Thus exactly J(m,r)A(r) unmarked targets occur at the rank.

Write k=2(m-r). In odd order the only rejected layer has k=0 and r=2 mod 4. In even order the total at rank r is J(m,r)A(r)·2^(2m-r). The same k=0 and r=2 mod 4 layer is entirely rejected. The only other rejection is k=2 and r=0 mod 4, where exactly the 2^r marks in im(T), out of 2^(r+2) marks, are accepted. At k=0 and r=0 mod 4 all marks already lie in im(T). Translating m and k to n gives the table above.

## Euler product double reading

Put j=m-r. From the group orders the unmarked layer weight on dividing by 2^(m^2) is
```
2^(-j^2) * product_(i=j+1..m)(1-4^(-i)) / product_(i=1..r/2)(1-4^(-i)).
```
At fixed j it tends to 2^(-j^2)/P_j, with P_j=product_(i=1..j)(1-4^(-i)). In even order the additional mark yields 2^(-j^2+j)/P_j after dividing by 2^(m^2+m). The parity of j equals the parity of m; the tails are dominated by constant multiples of 2^(-j^2+j), so one may pass to the limiting sums.

For the odd exceptional progression the rejected j=0 has weight 1, and the denominator is the even-j sum. With H(z)=product_(i>=0)(1+z*4^(-i)), the denominator is (H(1/2)+H(-1/2))/2. Indeed H(z)=(1+z)H(z/4) gives coefficient 2^(-j^2+j)/P_j directly, and the choice z=1/2 supplies the missing factor 2^(-j).

In the two even exceptional progressions the denominators are the even-j and odd-j sums of 2^(-j^2+j)/P_j. They are **equal** because H(-1)=0: both equal H(1)/2=product_(i>=1)(1+4^(-i)). The respective lost weights are 1 at j=0 and (3/4)*(4/3)=1 at j=1. This explains why two different finite marked obstructions have exactly the same limiting rootable fraction.

For comparison, [Littlewood's census without fixing the diagonal](https://github.com/eliottcassidy2000/math/commit/d076684dbf88a9de4e2031bbbb8c740fb6b8fb71) gives different even-order limits. At n=8 the present sector has 5,104 targets and all are accepted; at n=13 there are 74,351,051,776 targets and 5,983,552,576 are accepted.

## Exact integer check

```js
function power(k){return 1n<<BigInt(k);}
function J(m,r){
 let a=1n,b=1n;for(let j=0;j<r;j++){a*=power(2*m-j)-power(j);b*=power(r)-power(j);}
 if(a%b)throw Error('isotropic quotient');return a/b;
}
function alt(r){
 let a=1n,b=power((r/2)**2);for(let j=0;j<r;j++)a*=power(r)-power(j);
 for(let j=1;j<=r/2;j++)b*=power(2*j)-1n;
 if(a%b)throw Error('form quotient');return a/b;
}
function census(n){
 const odd=n%2,m=(n-(odd?1:2))/2;let all=0n,lost=0n;
 for(let r=0;r<=m;r+=2){
  const A=J(m,r)*alt(r), k=2*(m-r), tot=A*(odd?1n:power(2*m-r));
  all+=tot;
  if(r%4===2&&k===0)lost+=tot;
  if(!odd&&r%4===0&&k===2)lost+=tot-A*power(r);
 }
 return {n,all:String(all),rootable:String(all-lost),lost:String(lost)};
}
let p=1,a=1,b=1;for(let h=0;h<50;h++){
 if(h)p*=1+4**(-h);
 a*=1+0.5*4**(-h);b*=1-0.5*4**(-h);
}
console.log(Array.from({length:14},(_,i)=>census(i+1)));
console.log({oddExceptional:1-2/(a+b),evenExceptional:1-1/p});
```
