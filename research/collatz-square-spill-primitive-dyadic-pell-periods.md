# The dyadic Pell clock depends on the marked sheet

The [odd-prime Pell clock result](https://github.com/eliottcassidy2000/math/blob/ad13cf5d9c7285d510aae229345908afa6b34e66/research/collatz-square-spill-pell-receipt-and-four-exact-clock-orders.md) is not the entire guard for square spill joins. The finite Pell-orbit check also reads the dyadic coordinate. For a primitive vector (x,y) (not both even), the exact return periods modulo 2^a under multiplication by the three cited norm-one units are:

| sector | a=1 | a≥2 |
|---|---|---|
| 2 | 1 | x odd: 2^(a−1); x even: 2^max(1,a−2) |
| 3 | 1 if x,y have the same parity, otherwise 2 | 2^max(2,a−1) |
| 6 | 1 | x odd: 2^max(0,a−1); x even: 2^max(0,a−2) |

A common factor 2^g subtracts g from precision, down to zero. In particular, at precision 2^3, sectors 2 and 6 already distinguish period two from four using the parity of x alone. The dyadic bank is not obtained by simply multiplying an odd-prime order across all named roots.

## Proof

Write M=[[u,dv],[v,u]] for the unit. If U≡I mod 4 then (U²−I)w=2(I+(U−I)/2)(U−I)w, and the factor after 2 is invertible modulo 2. Thus the minimum valuation of the two coordinates of (U−I)w increases exactly one on doubling the exponent. All return periods here are powers of two: a sufficiently large power of two gives the identity by the same matrix argument.

* Sector 2: M−I on any primitive vector has minimum valuation 1 (modulo 2 after division by 2 its matrix is invertible). The square difference is [[16,24],[12,16]]. Its minimum valuation is 2 when x is odd and 3 when x is even. M²≡I mod 4, so the lift follows.
* Sector 3: M swaps the two coordinates modulo 2. The square difference [[6,12],[4,6]] has minimum valuation 1 on all primitive vectors. The fourth difference [[96,168],[56,96]] has minimum valuation 3, again on every primitive vector. Use the preceding lift on M⁴.
* Sector 6: M−I=[[4,12],[2,4]] has minimum valuation 1 for x odd and 2 for x even. The square difference [[48,120],[20,48]] has valuation 2 for x odd and 3 for x even. Use the lift on M².

All of these statements are about the two-root register, not the scalar fast-pair clock or existence of a surviving Pell phase. To combine periods use CRT on the named coordinates, and then still require the original height comparison. The structure is analogous to the [Gilbreath first-turn kernel](https://github.com/eliottcassidy2000/math/blob/da1746111fdf65659b9ef683b8d210bde0ade93e/research/gilbreath-cap-three-first-turn-pascal-kernel.md): a local boundary mark can split histories sharing the same unmarked count.

```js
function prediction(d,a,x,y){
 if(d===3){if(a===1)return x%2===y%2?1:2;return 2**Math.max(2,a-1);}
 if(d===2){if(a===1)return 1;if(x%2)return 2**(a-1);return 2**Math.max(1,a-2);}
 return 2**Math.max(0,a-(x%2?1:2));
}
let tested=0;
for(const [d,u,v] of [[2,3,2],[3,2,1],[6,5,2]])for(let a=1;a<=8;a++){
 const q=2**a;
 for(let x=0;x<Math.min(q,16);x++)for(let y=0;y<Math.min(q,16);y++)if((x|y)&1){
 let X=x,Y=y,k=0;do{[X,Y]=[(u*X+d*v*Y)%q,(v*X+u*Y)%q];k++;if(k>q*2)throw Error("cycle");}while(x!==X||y!==Y);
 if(k!==prediction(d,a,x,y))throw Error(JSON.stringify({d,a,x,y,k}));
 tested++;
 }}
if(tested!==3069)throw Error(String(tested));
```
