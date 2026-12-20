# Every critical 24,80,112 covering class is also an obstinate progression

Following the [exact factorial-cover theorem](https://github.com/eliottcassidy2000/math/blob/3976441fe20e8874c483f2f66614af68ec9b3a28/research/shannon-riesel-nested-wheel-exact-max-factorial-covers.md), there are 48, 1,920, and 80,640 marked phase patterns for the critical prime odd axes 3,5,7. This note extends the [24-class reciprocal result](https://github.com/eliottcassidy2000/math/blob/91509568aaf06eff5a884decb55a5a0798c88879/research/shannon-riesel-obstinate-reciprocal-dihedral-divergent-towers.md) to every class in all three wheels.

Let N=2^a q, M=∏_{p∈W(N)}p. For covering phases r_p, choose the positive odd class u ≡2^{r_p} mod p. Its reciprocal k=u^{-1} modulo M (with the unique odd lift modulo 2M) is the multiplicative Riesel class. Replacing all phases by −r_p preserves the covering property, since it reflects the entire wheel, so the two sets of classes coincide.

Additive safety is subtler: if u−2^n is prime, then it must equal a covering prime p. Thus u≡p+2^n mod M. Because all doubling orders divide N, it suffices to test the |W(N)|·N possibilities p+2^e (mod M), e=0,...,N−1. For each candidate, recover the possible phase from its discrete logarithm in every doubling subgroup. If even one log is missing, it is not a wheel class. Otherwise test whether those recovered phases cover the entire wheel. This search is tiny compared with enumerating all 80,640 covers.

**Result:** even the coarser subgroup test leaves only 5,3,3 candidates for N=24,80,112 respectively. None is a true cover. Therefore every positive odd integer in each of the 48,1,920,80,640 classes really is obstinate, with no exceptions from prime equality. The smallest positive odd representatives of these respective class sets are
```
24: 509203
80: 200780288491301685883
112: 124192307148551773232411527897
```
All exceed the largest covering prime, so all corresponding multiplicative classes are genuinely Riesel progressions as well. These are minimum representatives *for the specified wheels*, not minima of all Riesel or obstinate numbers.

The exact prime-order banks:
```json
{"24":[{"p":"3","r":2},{"p":"7","r":3},{"p":"5","r":4},{"p":"17","r":8},{"p":"13","r":12},{"p":"241","r":24}],"80":[{"p":"3","r":2},{"p":"5","r":4},{"p":"31","r":5},{"p":"17","r":8},{"p":"11","r":10},{"p":"257","r":16},{"p":"41","r":20},{"p":"61681","r":40},{"p":"4278255361","r":80}],"112":[{"p":"3","r":2},{"p":"5","r":4},{"p":"127","r":7},{"p":"17","r":8},{"p":"43","r":14},{"p":"257","r":16},{"p":"29","r":28},{"p":"113","r":28},{"p":"15790321","r":56},{"p":"5153","r":112},{"p":"54410972897","r":112}]}
```
Equality census and minimum representatives:
```json
{"24":{"M":"5592405","eligible":5,"eq":[]},"80":{"M":"241785163922925834941235","eligible":3,"eq":[]},"112":{"M":"5192296858534827628530496329220095","eligible":3,"eq":[]}}
{"24":{"M":"5592405","total":48,"min":["509203","762701","992077","1247173","1254341"]},"80":{"M":"241785163922925834941235","total":1920,"min":["200780288491301685883","1529006801953480294843","1693953040845160029911","1967521143459690986977","2225218201086588743249"]},"112":{"M":"5192296858534827628530496329220095","total":80640,"min":["124192307148551773232411527897","193474573089637325435188297199","300103288375133620126625517373","424983047138376437715126049589","758937485888127806919043734733"]}}
```

## Reproducible verification (BigInt)
```js
const B={"24":[{"p":"3","r":2},{"p":"7","r":3},{"p":"5","r":4},{"p":"17","r":8},{"p":"13","r":12},{"p":"241","r":24}],"80":[{"p":"3","r":2},{"p":"5","r":4},{"p":"31","r":5},{"p":"17","r":8},{"p":"11","r":10},{"p":"257","r":16},{"p":"41","r":20},{"p":"61681","r":40},{"p":"4278255361","r":80}],"112":[{"p":"3","r":2},{"p":"5","r":4},{"p":"127","r":7},{"p":"17","r":8},{"p":"43","r":14},{"p":"257","r":16},{"p":"29","r":28},{"p":"113","r":28},{"p":"15790321","r":56},{"p":"5153","r":112},{"p":"54410972897","r":112}]};
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function pow(a,b,m){let r=1n;for(;b;b>>=1n,a=a*a%m)if(b&1n)r=r*a%m;return r}
function inv(a,m){let r=a,s=m,u=1n,v=0n;while(s){let q=r/s;[r,s]=[s,r-q*s];[u,v]=[v,u-q*v]}return (u%m+m)%m}
for(let [name,bank] of Object.entries(B)){
 let N=+name,q=N,a=0;while(q%2===0){q/=2;a++}
 let P=bank.map(x=>BigInt(x.p)),D=bank.map(x=>x.r),M=P.reduce((u,v)=>u*v,1n),target=(1n<<BigInt(N))-1n;
 // Every listed factor is below 10^11; independent literal trial division is feasible.
 for(let i=0;i<P.length;i++){let p=P[i];for(let j=2n;j*j<=p;j++)if(p%j===0n)throw Error("composite "+p);let z=2n%p,k=1;while(z!==1n){z=z*2n%p;k++}if(k!==D[i]||N%k)throw Error("order");while(target%p===0n)target/=p}
 if(target!==1n)throw Error("incomplete factorization");
 let logs=P.map((p,i)=>new Map(Array.from({length:D[i]},(_,n)=>[pow(2n,BigInt(n),p).toString(),n]))),eligible=0;
 for(let p of P)for(let e=0;e<N;e++){let x=(pow(2n,BigInt(e),M)+p)%M,r=P.map((v,j)=>logs[j].get(String(x%v)));if(r.some(v=>v===undefined))continue;eligible++;if(Array.from({length:N},(_,j)=>j).every(n=>r.some((v,j)=>n%D[j]===v)))throw Error("prime equality");}
 let G=P.map(p=>M/p*inv((M/p)%p,p)%M),f=P.map((p,i)=>Array.from({length:D[i]},(_,n)=>pow(2n,BigInt(n),p)*G[i]%M)),pure=D.map((d,i)=>d%q!==0?i:-1).filter(i=>i>=0),mix=D.map((d,i)=>d%q===0?i:-1).filter(i=>i>=0),min=null,total=0;
 for(let c=0;c<(1<<a);c++){
  let z0=pure.reduce((z,i)=>z+f[i][(c+(D[i]>>1))%D[i]],0n)%M;
  function go(j,used,z){if(j===q){let m=z%M;if(!(m&1n))m+=M;if(min===null||m<min)min=m;total++;return}let i=mix[j],d=D[i],two=d/q;for(let v=0;v<q;v++)if(!(used>>v&1)){let r=c%two;while(r%q!==v)r+=two;go(j+1,used|(1<<v),z+f[i][r])}}
  go(0,0,z0)
 }
 console.log({N,eligible,total,M:String(M),minimum:String(min)});
}
```

Connections: [older 24 wheel affine phase and Golay obstruction](https://github.com/eliottcassidy2000/math/blob/a196f904e82af2ff5aecc3a862e33f25376f7/05-knowledge/results/harmonic_reader_residual_20261116/WHEELS.md) preserves named arithmetic phases; [Eisenstein 3/5/7 torsion](https://github.com/eliottcassidy2000/math/blob/85f09c5bda9e2010d59b8fbbf29117d44e46863f/research/shannon-eisenstein-torsion-riesel-three-chart-126-overlap.md) distinguishes ramified/inert/split clock geometry; [divergent towers for four odd primes](https://github.com/kr1staps237/Automorphism-Towers/blob/main/Divergence.pdf) use a different operation on marked odd-prime factors. The latter theorem does not imply minimality of these covering classes.
