# No pure power of three above 9 has a positive rational sunrise lift

Complete the [3-adic marked-factor argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797049085332849) without using primitive prime divisors. Write T=de in the six-slot frame, r_i=x_i/y_i, so Σr_i=dΠr_i and Σ_(i<j)r_i r_j=e. If 3 divides both d and e, both X and Y are prime to 3 by the slot coprimalities. The r_i are 3-adic units. The sum and pairwise sum vanish mod 3, so the three residues are a common nonzero r. Write r_i=r+3b_i and B=Σb_i. Since d is divisible by 3, the sum equation modulo 9 gives
```
 B ≡ (d/3)r³−r  (mod 3).
```
The pairwise sum is 3r²+6rB modulo 9, so substituting and using r²=1 mod 3 yields the exact guard
```
 e/3 ≡ 2(d/3)−1  (mod 3).
```
In particular if 9|e, then d≡6 mod 9. If 9|d, then e≡6 mod 9. Testing just the valuations finds the smaller exponent 1; testing its remaining unit forces 2, not 1.

For a pure power T=3^k a 3-free orientation would have d=1 after swapping. Since −1 is nonsquare mod 3 and 3∤T−1, the Gaussian product forces 3∤Y. Reduce Σr_i=Πr_i and Σ_(i<j)r_i r_j=0 modulo 3. Zero nonzero entries works, one nonzero entry violates the sum, two violate the pairwise sum, and with all three nonzero a vanishing pairwise sum requires all three equal (multiply by the common product and use r_i⁻¹=r_i). But then the sum is zero and the product is not. Thus all r_i vanish, contrary to the pairwise coprime numerators. So both d and e carry 3. If k≥3, one factor is divisible by 9, while the other by the guard must be 6 mod 9. No power of 3 has that residue. This rules out **every k≥3**, not just the previous even subfamily. At T=9 the balanced (1,1,1) is the boundary case and is not excluded.

```js
for(const d of [3,6,9,12,15,18,21,24,27]) {
 let count=0;
 for(let x=1;x<9;x++)for(let y=1;y<9;y++)for(let z=1;z<9;z++){
  if(x%3!==y%3||x%3!==z%3||x%3===0)continue;
  if((x+y+z-d*x*y*z)%9===0&&(x*y+y*z+z*x)%9===0)count++;
 }
 if((count>0)!==(d%9===6))throw Error([d,count]);
}
console.log("exact modulo-nine guard checks pass");
```
