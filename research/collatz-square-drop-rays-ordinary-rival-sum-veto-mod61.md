# The ordinary fresh-rival sum is nonsquare on both square-drop rays

On the [two earliest-cooling square-drop rays](https://github.com/eliottcassidy2000/math/blob/e027ed462771fd44874fd7852e693527fffa7f92/research/collatz-earliest-square-chord-square-drop-two-pell-orbits.md), let n be the seed, y the marked landing, z the ordinary fresh one-hop rival, and D=d²=y/2 the first drop. These are different marks from the [13-step earliest triple-free chord rays](https://github.com/eliottcassidy2000/math/blob/1ade110e20ea512a2c0a1187629637c5ffce1163/research/collatz-earliest-no111-two-square-rail-four-extra-marks-veto.md).

**The norm equation alone does not veto n+z modulo 61. The shared Pell phase does:** both actual rays have n+z≡24 mod61, a nonsquare. There is an independent frozen veto modulo 443, where n+z≡261.

Indeed 58d²−405t²=13 and m=(8d²+1)/81, n=16m−1, y=2d², z=(2y−1)/3. In the reduced coordinates U=58d,V=9t of norm 754, the two admissible progressions have common step (579+34√290)^6. Its two coefficients are (1,0) mod61 and (−1,0) mod443. The two starting d values agree mod61 at 52 and differ only by sign mod443 at ±161, so d², not just its square class, is invariant on each prime and shared across both rays. All divisions are by units at these primes. The four marked coordinates are (n,y,z,D)≡(18,40,6,20) mod61 and (254,11,7,227) mod443. These also give the following separate vetoes:
```
mod 61:   n+D = 38, n−D = 59, z+D = 26
mod 443:  n−z = 247, y+z = 18, z−D = 223
```
All displayed residues are nonsquares. In particular, n+z has two witnesses on the same shared orbit without needing an intersection of different exponent phases. But if one keeps only the equation 58d²−405t²=13 locally, then (d,t)=(1,20) solves it mod61, and 59d²−23≡55². Since n+z=4(59d²−23)/81, that local state passes the extra square. It is not on either actual ray.

This concerns the named ordinary rival z, not an arbitrary longer reverse branch.

```js
function mod(x,p){return (x%p+p)%p}
for(const [p,scalar,res,forms,d0] of [[61n,1n,[18n,40n,6n,20n],[24n,38n,59n,26n],52n],
                                      [443n,-1n,[254n,11n,7n,227n],[261n,247n,18n,223n],161n]]){
 let a=1n,b=0n;for(let j=0;j<6;j++)[a,b]=[mod(579n*a+9860n*b,p),mod(34n*a+579n*b,p)];
 if(a!==mod(scalar,p)||b!==0n)throw Error("Pell phase");
 const sq=new Set();for(let x=0n;x<p;x++)sq.add(mod(x*x,p));
 for(const U of [98080023079498n,4634258n]){
   const d=U/58n;if(mod(d*d-d0*d0,p)!==0n)throw Error("different rays");
   const [n,y,z,D]=res;
   if(mod(d*d-D,p)!==0n||mod(y-2n*D,p)!==0n||
      mod(81n*(n+1n)-16n*(8n*D+1n),p)!==0n||
      mod(3n*z-2n*y+1n,p)!==0n)throw Error("marked coordinates");
   const data=p===61n?[n+z,n+D,n-D,z+D]:[n+z,n-z,y+z,z-D];
   if(data.some((x,i)=>mod(x,p)!==forms[i]||sq.has(forms[i])))throw Error("square gate");
 }
}
if((58n-405n*20n**2n-13n)%61n!==0n||(59n-23n-55n**2n)%61n!==0n)throw Error("local control");
```
