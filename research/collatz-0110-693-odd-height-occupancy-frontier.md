# The 6.93 Collatz chart forces a joint odd-site occupancy frontier

Consider a hypothetical positive cycle in the least-gap 0110 adjacency chart with all odd sites below 6.93 times its minimum m. Use the [38-bit forward and 20-step inverse banks](https://github.com/eliottcassidy2000/math/blob/1fd4ef95e2c82ed3696070e8f29b7f95780b1273/research/collatz-0110-critical-height-plateau-joint-binary-ternary-census.md). Instead of counting just surviving parameter residues, count **distinct named odd sites**. These finite observations force at least **106 odd sites**, at least **42 at or above 2m**, and at least **eight at or above 4m**. The exact lower frontier for the last two counts is

    (42,10), (44,9), (46,8).

So having only eight sites at or above 4m forces 46 sites at or above 2m, not just 42. The witnesses for sharpness of this frontier are finite histories satisfying the tests, not cycles.

## Why the named sites can be added

Write each observed site as lambda*m plus an affine offset; the two starting slopes are 1 and 2. After j forward shortcut steps and f odd steps, lambda is 2^e*3^f/2^j for e=0 or 1. After r inverse odd steps and H halvings, lambda is 2^(H+e)/3^r. The inverse lists here exclude the starting sites. No slope of a positive-depth inverse form can equal a forward slope, by its negative 3-adic exponent. Different inverse depths likewise give different slopes. The two inverse lists can never share a site at the *same* depth: deterministic forward iteration sends it to one unique source, whereas the two sources are distinct. Among forward sites simply deduplicate equal affine forms.

For a uniform finite separation, list the possible slopes in [1,6.93] with j<=52 or r<=20 and r<=H<=4r, including the band cut slopes 2 and 4. Clearing denominators with 2^52*3^20 gives 151 distinct slopes, all separated by more than 1/1000. The following estimates compare actual valid sites to their slopes. For forward sites the exact multiplicative carry has factor between 1 and 1/(1−52/(3m)), since every earlier value is at least m. The second source p=2m−5461 has an initial offset of relative size 5461/(2m). The inverse factors are 1−1/(2^a x), whose product is at least 1−10/m over at most 20 steps down to a floor of m. It follows in both directions that the absolute error from lambda*m is below 20,000 for m>=10^6. The [144/1440 finite replay](https://github.com/eliottcassidy2000/math/blob/9c2bd54bda65a6b748e81ac2877dbdd14e8dc2f0/research/hardy-collatz-144-1440-fifth-split-rank-fence.md) already leaves m>=412316885755. Thus distinct slopes cannot hide a collision or change a band classification. Equal slopes use the exact affine offset to compare with a band cut or deduplicate.

## Exact profile census

Use three bins [m,2m), [2m,4m), [4m,6.93m). The 1,540 forward classes give 283 distinct occupancy triples. The 6,703 predecessor history pairs give 216 distinct triples after requiring that both last sites be units modulo 3 (a single extra ternary split); it is not necessary to identify histories by their final residue for this extremal count. Every forward class combines with every eligible reverse class by CRT, since the only common modulus is 8 and all starts are 0 mod 8. All the intervals are unbounded as in the cited census. Taking componentwise sums and minimizing the two high counts gives the displayed frontier. This step uses the [independent clock test](https://github.com/eliottcassidy2000/math/blob/364a769c4884994bf67e0c30fdff17c824ca88c0/research/collatz-0110-height-seven-forward-backward-crt-survivors.md) without assuming that two compatible phase witnesses form a closed orbit.

### Replay

Load the definitions exact and calc above the final test from the cited 6.93 census. For calc, extend each tuple by two integer counters (initially zero) after its last affine coefficient. At each accepted push, increase the counters by one if the newly generated site's affine form lies eventually at or above 2m and 4m respectively; compare slope first, and intercept on a tie. Copy previous values otherwise. The two alternating passes make 40 distinct predecessor sites. This patch is described by these exact substitutions, with an executable forward census and joint check:
```js
// Before evaluating the text of calc:
const patch=s=>s.replace("p0,8n*p1]]","p0,8n*p1,0,0]]")
 .replace("y,a,z,b] of A","y,a,z,b,N,H] of A")
 .replace("if(Q)B.push([t1,D1,...Q,zz,bb,x,ax]);",
 "if(Q)B.push([t1,D1,...Q,zz,bb,x,ax,N+Number(ax>2n*M1||(ax===2n*M1&&x>=2n*M0)),H+Number(ax>4n*M1||(ax===4n*M1&&x>=4n*M0))]);");
// Invoke patched calc and unmodified exact:
function check(exact,calc) {
 const F=exact(38,693n,100n).leaves,R=calc(20,693,100).A;
 const U=new Set(), V=new Set();
 const M=24576n*(1n<<38n);
 for(const [tt] of F){
   const t=BigInt(tt),m=25339n+24576n*t,S=new Map();
   for(let [x,a] of [[m,M],[45217n+49152n*t,2n*M]])while(!(a&1n)){
     if(x&1n){
       S.set([x,a].join(),a>4n*M||a===4n*M&&x>=4n*m?2:a>2n*M||a===2n*M&&x>=2n*m?1:0);
       x=(3n*x+1n)/2n;a=3n*a/2n;
     }else{x/=2n;a/=2n;}
   }
   let n=0,h=0;for(const k of S.values()){n+=k>=1;h+=k===2;}
   U.add([S.size,n,h].join());
 }
 for(const [t,D,L,U0,y,a,z,b,n,h] of R)
   if([0n,1n,2n].some(j=>(y+a*j)%3n&&(z+b*j)%3n))V.add([40,n,h].join());
 if(U.size!==283||V.size!==216)throw Error("profile count");
 let min=[Infinity,Infinity,Infinity],by=new Map();
 for(const x of U)for(const y of V){
   const z=x.split(",").map((u,j)=>+u+ +y.split(",")[j]);
   min=min.map((u,j)=>Math.min(u,z[j]));
   by.set(z[1],Math.min(by.get(z[1])??Infinity,z[2]));
 }
 let h=Infinity,P=[];
 for(const [n,j] of [...by].sort((a,b)=>a[0]-b[0]))if(j<h){h=j;P.push([n,j]);}
 if(String(min)!=="106,42,8"||String(P)!=="42,10,44,9,46,8")throw Error([min,P]);
}
const D=2n**52n*3n**20n,S=new Set([2n*D,4n*D]);
const put=x=>{if(x>=D&&100n*x<=693n*D)S.add(x)};
for(let e=0;e<=1;e++){
 for(let j=0;j<=52;j++)for(let f=0;f<=j;f++)
   put(D/(2n**BigInt(j))*3n**BigInt(f)*2n**BigInt(e));
 for(let r=1;r<=20;r++)for(let H=r;H<=4*r;H++)
   put(D/(3n**BigInt(r))*2n**BigInt(H+e));
}
const sl=[...S].sort((x,y)=>x<y?-1:1);
if(sl.length!==151||sl.slice(1).some((v,i)=>1000n*(v-sl[i])<=D))throw Error("slope separation");
```
