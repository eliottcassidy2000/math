# Exact integral shells directly below the Pollock ceiling

[Euler's split-depth result](https://github.com/eliottcassidy2000/math/blob/73f7491b37069ad412b95057717df9c078b5dc4b/research/euler-pollock-approach-outer-radius-with-split-depth.md) works on every fixed fractional inset. [Shannon's mixed sharp radius](https://github.com/eliottcassidy2000/math/blob/8b406dd3c6e5bd4d65a8c1a2c30b2acd1898350c/research/shannon-pollock-sharp-mixed-91-positivity-radius.md) and [Gauss's exact five-factor result at 27](https://github.com/eliottcassidy2000/math/blob/3645ab057c330bf63723ae079577df631262ad5a/research/gauss-pollock-sharp-five-split-factors.md) keep the split factors named. At an additive O(a) inset from 28, **no prescribed finite menu of split-prime valuations suffices**. There are represented examples even between the first two admissible integral shells.

Take x,y nonnegative by reflections. Write r=a−x, s=3a−y and D=28a²−Q. Then D=2ar+18as−r²−3s² with r≡s mod 2. Strictly positive indices mean 1≤r≤a, 1≤s≤3a. Each contribution is strictly increasing on its own interval.

* First positive shell: **D=20a−4** at (r,s)=(1,1).
* Second positive shell for a≥4: **D=24a−12** at (3,1). The other odd competitor (1,3) costs 56a−28; the least even competitor (2,2) costs 40a−16.
* Independently, [Euler obtained the distinct corner fence](https://github.com/eliottcassidy2000/math/blob/71693cb93e65b897cb40887a11415d9b12801cc6/research/euler-pollock-linear-corner-fence-distinct-terms.md). First shell with four distinct nonzero tetrahedral terms for a≥5: **D=44a−28** at (4,2). Nonzero requires r,s≥2. At s=2 parity excludes odd r, and r=2 repeats an index. At s≥3 the separate lower bounds r≥2, s≥3 already cost 58a−31. The (4,2) packet is (4,2a−4,2,6a−2), which is distinct.

## Two represented forbidden bands

* The point (x,y)=(a+8,3a−2) has D=20a−76, before the first positive shell.
* The point (x,y)=(a+6,3a−2) has D=24a−48, strictly between the first two shells for a≥12.

The coordinates have matching parity, and both defects are positive for large a. For any split prime p≡1 mod 3 and any e≥1, take u²≡−3 mod p^e (lift either nonzero root mod p). For either example, with c=8 or 6, the norm factors as
```
Q=((1+3u)a+c−2u)((1−3u)a+c+2u) mod p^e.
```
At least one of the slopes is a unit since the slopes sum to 2. Use that factor to choose a single class a mod p^e forcing divisibility. Join arbitrary finitely many such conditions by CRT, then increase a along the resulting progression. Thus either forbidden band can have arbitrarily deep divisibility at 7, or simultaneously at any named finite set of split primes. This is a statement about divisibility floors, not exact valuations or the frequency of such examples.

The gap is compatible with the repair theorem for fixed ε, and concerns the fixed center only. A direction bank cannot fix a missing integral shell; changing centers is a different operation. No Pollock coverage claim is made.

## Integer replay

```js
for(let a=5;a<=100;a++){
  const S=new Set();let distinct=Infinity;
  for(let r=1;r<=a;r++)for(let s=1;s<=3*a;s++)if((r-s)%2===0){
    const D=2*a*r+18*a*s-r*r-3*s*s;
    S.add(D);
    const p=[r,2*a-r,s,6*a-s];
    if(p.every(i=>i>=2)&&new Set(p).size===4)distinct=Math.min(distinct,D);
  }
  const [first,second]=[...S].sort((a,b)=>a-b);
  if(first!==20*a-4||second!==24*a-12||distinct!==44*a-28)throw Error(a);
}
for(const c of [6n,8n])for(const p of [7n,13n,19n,31n,37n,73n]){
 const n=p**3n;
 let u=0n;while((u*u+3n)%n)u++;
 if((1n+3n*u)%p===0n)u=-u;
 let a=12n*n;while(((1n+3n*u)*a+c-2n*u)%n)a++;
 const x=a+c,y=3n*a-2n,q=x*x+3n*y*y,D=28n*a*a-q;
 if(q%n||D<=0n||(c===8n?D>=20n*a-4n:
   !(20n*a-4n<D&&D<24n*a-12n)))throw Error("split lift");
}
```
