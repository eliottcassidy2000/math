# Sharp fault windows for the restricted plateau pulse bank

The [linear readout](https://github.com/eliottcassidy2000/math/blob/5ecd7b20085dd335a0809c4065beebd10935ff9a/research/lagrange-triangular-plateau-xor-bank-exact-readout.md) needs 20 bits for the unrestricted even-parity linear bank on primes 5,7,11. The actual two-adjacent-pulse prior needs fewer: the exact shortest consecutive noiseless block is **13** if all three slots are active, or **14** if any slot can be absent. To correct one wrong bit, the optima are **20** and **21**.

| Required pairwise distance | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|
| All active | 13 | 16 | 20 | 23 | 31 | 33 | 42 |
| Absence allowed | 14 | 17 | 21 | 23 | 32 | 33 | 43 |

Distance d covers any e errors and s erasures with 2e+s<d. Changing block start permutes the phases. The maximum position of the k-th differing bit over all pairs gives the exact threshold for distance k; for instance (4,4,1) and (1,6,9) first differ at bit 13, while (0,absent,2) and (0,2,9) first differ at bit 14.

For arbitrary distinct primes ≥5 and full period J=∏p, let w_p be the local symmetric-difference weight (0, 2 or 4). The distance is J/2 times [1−∏_p(1−2w_p/p)], by CRT independence of the residue lanes. The minimum is 2J/p_max, attained by a single adjacent phase change at the largest prime. If the product is positive with no negative factors, at least one factor is ≤1−4/p_max. If it uses two negative factors, their primes must be 5 and 7 and their product is only 3/35. A nonpositive product cannot improve the minimum. In the example the full-period distance is 70 out of 385.

## Replay
```js
function census(P,opt){
 let phases=[[]];for(const p of P)phases=phases.flatMap(a=>Array.from({length:p+Number(opt)},(_,i)=>[...a,i===p?-1:i]));
 const max=96, v=phases.map(a=>{let n=0n;for(let k=0;k<max;k++){let b=0;for(let j=0;j<P.length;j++)if(a[j]>=0&&(k%P[j]===a[j]||k%P[j]===(a[j]+1)%P[j]))b^=1;if(b)n|=1n<<BigInt(k);}return n;});
 const top=7, T=new Array(top+1).fill(0),W=[];
 for(let i=0;i<v.length;i++)for(let j=0;j<i;j++){let d=v[i]^v[j];for(let k=1;k<=top;k++){if(!d){if(T[k]!==Infinity){T[k]=Infinity;W[k]=[phases[i],phases[j]];}break;}const bit=d&-d,l=bit.toString(2).length;d^=bit;if(l>T[k]){T[k]=l;W[k]=[phases[i],phases[j]];}}}
 return [T.slice(1),W.slice(1)];
}
for(const opt of [false,true]){
 const want=opt?[14,17,21,23,32,33,43]:[13,16,20,23,31,33,42];
 const [got]=census([5,7,11],opt);
 if(String(got)!==String(want))throw Error("distance profile");
}
```

This is finite readout from the true plateau tapes in their established range, not a method to compute them from a word-problem oracle.
