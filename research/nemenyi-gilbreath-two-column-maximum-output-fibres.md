# Largest two-column output fibres: a four-periodic cap

The [two-path coefficient formula](https://github.com/eliottcassidy2000/math/blob/46482f09e52ccc44364c7b88faffc4e6dbe6659a/research/riemann-gilbreath-two-column-exact-defect-output-fibres.md) determines the number of marked tapes for each output at a specified deficiency. It yields a sharp global bound and also identifies the precise weights at which the most ambiguous outputs occur.

For n≥3, denote the path lengths by p=ceil((n−1)/2), q=floor((n−1)/2). The largest fibre over all literal depth-three outputs and all allowed h≡n mod 2 is **8 for n≡1 mod 4, 4 for n≡3 mod 4, and 6 for even n**. Let c=(n+1)/2. Write t_j for the absolute deviation of the weight of either inverse on path j from half its length. Then equality requires exactly:

| width | maximizing deficiency | path weight deviations |
|---|---|---|
| n≡1 mod 4 | h=c | both zero |
| n≡3 mod 4 | h=c±1 | both 1/2 |
| n even | the unique even integer in {n/2,n/2+1} | 0 on the even path, 1/2 on the odd path |

At each listed deficiency, the number of maximizing outputs is respectively
```
C(p,p/2) C(q,q/2) / 4
C(p,(p−1)/2) C(q,(q−1)/2)
C(E,E/2) C(O,(O−1)/2) / 2
```
where E,O are the even and odd path lengths. These count different outputs, not source words or prime blocks.

### Proof

Set r=h−c. The coefficient formula is the total of tent weights w(r−v) over four offsets v=±t_0±t_1, including multiplicity, where w(0)=2, w(−1)=w(1)=1 and all remaining lattice values are zero.

If n≡1 mod 4, the universal bound eight requires every offset to equal r. The four offsets sum to zero, so r=0 and both deviations vanish, which is allowed.

If n is even, one deviation is integral and one is a positive half-integer. If both are positive the offsets are four distinct sites in the same half-integer lattice as r; hence the sum is at most four. If the integral deviation is zero, each of the two opposite offsets occurs twice. The sum can equal six only if one matches r and the other is one unit away, which means the half-integer deviation is 1/2 and r=±1/2. Those are the two adjacent stated h, of which only one is allowed.

If n≡3 mod 4 both deviations are positive half-integers, so h−c is an odd integer. The offsets are ±s,±d with s=t_0+t_1 and d=|t_0−t_1|, and s>d. When d>0 the four offsets are distinct, and by symmetry we can take r≥1; at most two positive offsets contribute and the sum is ≤3. If d=0, the doubled zero contributes only at r=1. There, s is odd; it contributes 2 when s=1 and zero otherwise. At r≥3 only the positive offset can contribute. Equality four therefore means r=±1 and t_0=t_1=1/2.

Along each parity path an output is a binary string modulo whole-path complement. At half weight that quotient divides the binomial count by two. At nonzero deviation the lower-weight string uniquely names the complement pair. Multiplying the two counts gives the formulas.

### Replay (JavaScript)

```js
for(let n=3;n<=128;n++){
 const p=Math.ceil((n-1)/2),q=n-1-p,c=(n+1)/2, best=n%4===1?8:n%4===3?4:6;
 for(let h=n%2;h<=n;h+=2) for(let a=0;2*a<=p;a++) for(let b=0;2*b<=q;b++){
   let z=0;
   for(const u of [a,p-a])for(const v of [b,q-b]) z+=[1,2,1][h-u-v]??0;
   const allowed=n%4===1?h===c&&2*a===p&&2*b===q:
     n%4===3?Math.abs(h-c)===1&&p-2*a===1&&q-2*b===1:
       Math.abs(h-c)===0.5&&a===Math.floor(p/2)&&b===Math.floor(q/2);
   if(z>best||(z===best)!==allowed)throw Error([n,h,a,b,z]);
 }
}
```

This is a bound on the ambiguity of a literal binary bulk row in the unit two-shore carrier. Prime adjacency can only remove possible tapes; the theorem does not claim all maximizing tapes survive primality.
