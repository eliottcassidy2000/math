# Opposite five-site apices at one phase need only one free selector

Use the [adaptive collar for the five-site tile](https://github.com/eliottcassidy2000/math/blob/272d0dd2b5fd1be4b8b5351688f78d24ef8b27e4/research/hadamard-gilbreath-five-site-collar-no-fixed-length.md), with c=(0,2,1,0) by r modulo 4, n=5r+c, and binary labels only at addresses 2 mod 5 inside the r blocks. Combine it with the [singleton prime-wheel test](https://github.com/eliottcassidy2000/math/blob/493a69e2ab3a8328b7ad823826de48f9335ecb24/research/hadamard-gilbreath-five-site-apex-wheel-phase-and-forced-primes.md). We seek the minimum drift allowing **both apex bits at one shared phase**, not necessarily the whole family.

**One free selector is necessary and sufficient.** At any fixed drift and whole-wheel phase, each site constraint removes zero, one, or both of its bits independently of the other sites. The surviving words are therefore a subcube. The apex is linear in the selector bits, so it takes both values if and only if at least one Lucas-visible selector is free. In particular, a pair differing at just that selector suffices.

For a chosen free selector j (here j is the index among the r selectors), every odd prime p≤n must divide the drift if p=5, if 2p≤n, or if [n−p,p−1] contains no **other** selector. For the last condition at a still-active prime, the phase must open its singleton hole at a selector raised in both tapes. The free selector is zero in one of them, so cannot open the hole. This gives a primorial-type lower bound depending on j. Test the union of the two words for attainability; at primes greater than n+1 the union cannot exhaust the field.

The smallest of these lower bounds is attained for every r from 1 through 11. The table records the exact minimum and a witness set of other selectors raised in both tapes (zero-based). In every listed case selector 0 is free. The last column is the minimum drift for allowing the **entire** family at a common phase.

| r | sites | opposite-apex minimum | fixed raised selector | full-family minimum |
|---:|---:|---:|---|---:|
| 1 | 7 | 105 | none | 105 |
| 2 | 11 | 105 | 1 | 1155 |
| 3 | 15 | 105 | 1 | 15015 |
| 4 | 20 | 1155 | 1 | 4849845 |
| 5 | 27 | 15015 | 2 | 111546435 |
| 6 | 31 | 255255 | 2 | 100280245065 |
| 7 | 35 | 255255 | 3 | 100280245065 |
| 8 | 40 | 4849845 | 3 | 3710369067405 |
| 9 | 47 | 111546435 | 4 | 307444891294245705 |
| 10 | 51 | 111546435 | 4 | 307444891294245705 |
| 11 | 55 | 111546435 | 5 | 16294579238595022365 |

For example, at width 40 the two apices need drift 4,849,845, versus 3,710,369,067,405 for all words. These are exact local admissibility results, not observed consecutive-prime tapes.

```js
const want=["105","105","105","1155","15015","255255","255255","4849845","111546435","111546435","111546435"];
for(let r=1;r<=want.length;r++){
 const c=[0,2,1,0][r%4],n=5*r+c,N=n-1,
  m=Array.from({length:r},(_,i)=>5*i+2), P=[];
 for(let p=3;p<=n+1;p+=2){let d=3;for(;d*d<=p&&p%d;d+=2){}if(d*d>p)P.push(p);}
 const F=j=>P.filter(p=>p<=n&&(p===5||2*p<=n||!m.some((i,k)=>k!==j&&n-p<=i&&i<p)))
  .reduce((a,p)=>a*BigInt(p),1n);
 const vis=m.map((i,j)=>(i&N)===i?j:-1).filter(j=>j>=0),s=BigInt(want[r-1]);
 if(!vis.includes(0)||vis.some(j=>F(j)<s)||F(0)!==s)throw Error("lower bound");
 const witness=[0,2,2,2,4,4,8,8,16,16,32][r-1];
 const A=Array.from({length:n},(_,i)=>s*BigInt(i)+BigInt(m.includes(i)&&!!(witness>>m.indexOf(i)&1)));A.push(s*2n+1n);
 for(const p of P)if(new Set(A.map(a=>Number(a%BigInt(p)))).size===p)throw Error("wheel");
}
```

For the whole family the all-zero tape forces every odd p≤n to divide the drift. Their product suffices here: every prime p≤n then sees at most two residues, and for p>n, the indicator union's only possible additional risk is n<p≤n+r. Checking the union at these primes for the displayed widths gives the last column (direct union test below).

```js
for(let r=1;r<=11;r++){
 const n=5*r+[0,2,1,0][r%4],P=[];
 for(let p=3;p<=n+r;p+=2){let d=3;for(;d*d<=p&&p%d;d+=2){}if(d*d>p)P.push(p);}
 const s=P.filter(p=>p<=n).reduce((a,b)=>a*BigInt(b),1n);
 const A=Array.from({length:n},(_,i)=>s*BigInt(i));
 for(let i=0;i<r;i++)A.push(s*BigInt(5*i+2)+1n);
 if(P.some(p=>new Set(A.map(x=>Number(x%BigInt(p)))).size===p))throw Error("full family");
}
```
