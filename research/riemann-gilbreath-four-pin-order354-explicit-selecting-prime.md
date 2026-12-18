# Explicit selecting prime for the order-354 four-pin report

[The exact cyclic/physical census](https://github.com/eliottcassidy2000/math/blob/9d385c91202ec0a144d423f507f3f8fb1a96aa51/research/gilbreath-four-pin-product10000-exact-cyclic-and-kummer-minima.md) gives order 354 and four normalized feasible rows, and proves physical existence using Chebotarev. Here is a direct certificate, not an asymptotic existence argument:

- Select the prime **106,294,873,417**. Then (p−1)/354=300,268,004.
- Use z=14,725,454,361 to calibrate the order-354 subgroup. Its powers at 354, 177, 118, 6 are 1, 106294873416, 68787033728, 7925820610, respectively, so it has exact order 354.
- The projected pin values (2,3,5,7)^((p−1)/354) are (7925820610, 57021211368, 46485651245, 69571086440). These are exactly the powers of z at **(6,28,123,265)**.
- Integer recursion under product cap 10,000 gives 31 accepted vectors and 307 rejected vectors for at most one positive coordinate. Their residue-image sizes are 31 and 218, with empty intersection.

The search sieved p=354k+1 in blocks, checking quadratic and cubic gates and the relative order-59 power of 3 versus 2 before checking all four projected residues. The claim here is explicit realization of the previously proved least report order, not a new theorem about least selecting primes.

## Standalone replay (JavaScript)

```js
const p=106294873417n, k=300268004n, z=14725454361n;
const row=[6,28,123,265], A=[2,3,5,7];
function pow(a,e){let h=1n;for(;e;e>>=1n,a=a*a%p)if(e&1n)h=h*a%p;return h}
if(p!==354n*k+1n||p%2n===0n)throw Error("prime candidate");
for(let d=3n;d*d<=p;d+=2n)if(p%d===0n)throw Error("composite");
if(pow(z,354n)!==1n||[177n,118n,6n].some(e=>pow(z,e)===1n))throw Error("order");
for(let i=0;i<4;i++)if(pow(BigInt(A[i]),k)!==pow(z,BigInt(row[i])))throw Error("pin");
const out=[new Set(),new Set()], counts=[0,0];
function go(i,n,r,s){
 if(i===4){const b=+(s>1);counts[b]++;out[b].add(r%354);return;}
 for(let j=0;n<=10000;j++,n*=A[i])go(i+1,n,r+row[i]*j,s+(j>0));
}
go(0,1,0,0);
if(String([...counts,...out.map(s=>s.size)])!=="31,307,31,218" ||
   [...out[0]].some(r=>out[1].has(r)))throw Error("collision");
```

[Independent occurrence of 354](https://github.com/eliottcassidy2000/numerology/blob/3c6f08e18752c43eae6e479749cf298addfabc74/354/cyclic-sparse-face-minimum-and-von-staudt-orbit.md): the middle term 58 → 354 → 42 of a von Staudt product orbit. This is bookkeeping across distinct mechanisms, not an implication between them. The entire calculation concerns a marked wheel-phase readout, not prime gaps.
