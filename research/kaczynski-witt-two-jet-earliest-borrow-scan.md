# One low-digit scan locates the sharp two-jet threshold

In [Gauss's sharp two-jet formula](https://github.com/eliottcassidy2000/math/blob/6f8b285cb0f20e1544c4c71e71d75c418771fae5/research/gauss-witt-two-jet-sharp-separation-borrow-runs.md), the maximum of (j−i)/D_i(j), over allowed single borrow runs, has an even simpler form: **only the earliest permissible starting digit i₀ can maximize a positive threshold**. Thus one scan through the digits prices the whole terminal-row guarantee, not a scan through intervals.

For fixed terminal digit j, write D_i(j)=p^i+Σ_(h=i)^(j−1) N_h p^h. Then D_(i+1)(j)−D_i(j)=(p−1−N_i)p^i≥0. The denominator does not decrease as the start moves to the right, while the numerator strictly decreases. The global first digit i₀ with N_i<p−1 is eligible for every terminal j that has any eligible start. Every later start is therefore strictly dominated for its own j. Read the terminal digits in order, update their denominators additively and keep the largest ratio by cross multiplication. This takes O(log_p N) arithmetic operations. For N=517 at p=2, i₀=1 and j=9 gives 8/6. Leading zeros cannot supply a terminal.

## A finite error budget for the infinite random digit model

For independent uniform p-ary digits, the probability that a terminal j≥L contributes a ratio larger than x>0 is at most

    p^(min(j,max(0,ceil(log_p(j/x))))−j).

Indeed if the ratio is >x, its denominator is <j/x, so the initial power p^i and each paid digit N_h p^h are each <j/x. Therefore every digit in the indicated high block up to j−1 vanishes. Summing over j≥L gives an O_p((L+1)p^(−L)·max(1,1/x)) bound. The terminal N_j>0 condition could tighten the constant; no hypothesis of digit independence for any sequence of geometric or arithmetic charts is used outside this random model.

The two parts mirror three existing operations: the first eligible start is the marked rather than anonymous digit of the Ferrers carry, a single uninterrupted borrow plays the role of a named hot seam, and the random high-zero estimate gives a truncation budget rather than discarding a potentially live phase. This prices *supplied* Hasse reads in the two-site scalar model, not the existence of a derivative or a global descent.

## Exact scan comparison

100,000 rows, five primes.

```js
console.log((()=>{let tests=0;for(const p of [2,3,5,7,11])for(let M=1;M<=20000;M++){let n=M,D=[],P=[],a=1;while(n){D.push(n%p);P.push(a);n=Math.floor(n/p);a*=p}let num=0,den=1,u=0,v=1;for(let i=0;i<D.length;i++){if(D[i]===p-1)continue;let q=P[i];for(let j=i+1;j<D.length;j++){q+=D[j-1]*P[j-1];if(D[j]&&(j-i)*den>num*q){num=j-i;den=q}}}let i=D.findIndex(x=>x<p-1);if(i>=0){let q=P[i];for(let j=i+1;j<D.length;j++){q+=D[j-1]*P[j-1];if(D[j]&&(j-i)*v>u*q){u=j-i;v=q}}}if(num*v!==u*den)throw Error([p,M]);tests++;}return tests})());
```
