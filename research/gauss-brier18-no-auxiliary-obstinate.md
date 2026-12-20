# The signed 18-guard Brier closure needs no auxiliary modulus

In the [18-guard sign-lock family](https://github.com/eliottcassidy2000/math/blob/95dbc7dc86817f4e04a965cc5b91f83b546a16d4/research/gauss-brier18-sign-lock-four-mask-noise.md), close the four base templates under every valid sign lift and common translation on their 240-clock. The resulting **1,920 distinct reduced residue classes** already give Brier numbers and rule out *both* signed additive prime-power-of-two representations. No auxiliary congruence is necessary. Every class contains infinitely many prime coefficients by Dirichlet. This strengthens the mod-127 construction in this specific 18-guard family and does not classify other Brier supports.

Let (W) be the product of the guard primes and (2W=2973432870367815856860212156860722902606370). All guard orders divide 240. The reflected multiplicative cover, multiplying (k2^{-m}±1) by (2^m), assigns a guard divisor to each (k±2^m). Every positive (k) in the family exceeds all guards, and (k) is odd and greater than 1, so zero and the plus expression introduce no prime exceptions. The only possible exceptions on the absolute difference are (k=2^m± p) with (p) one of the 18 guards. Consequently it suffices to separate the original coefficient classes modulo (W) from the finite exceptional set
```
E = { 2^m + p, 2^m - p mod W : 0 ≤ m < 240, p is an 18-bank guard }.
```

Exactly 8570 different residues occur in (E), and **none** belongs to the 1,920-class family. The smallest positive odd representative of the entire signed closure is `2554164110133949664095214301071881357919`. That is a finite-family minimum, not a claim that the representative is prime or an absolute minimum. The ordinary translated base templates and their global negatives contain 960 classes; the additional local flips supply the other half. The full signed closure has the same cardinality as [Kaczynski's dihedral closure](https://github.com/eliottcassidy2000/math/blob/9dc1d36440f667a7e5182d2b6a2812ea84fde625/research/brier240-dihedral-closure-and-exact-coefficient-height.md) but is a different set (already witnessed by the different minima). Inverting a CRT coefficient, although useful for the multiplicative sign covers, is not used here.

This is a separation test on the existing product modulus, not the single-prime deletion test of [Neményi](https://github.com/eliottcassidy2000/math/blob/ed388b31a63121270c4550d9753fdce807018b8d/research/nemenyi-brier240-obstinate-primes-translated-nineteen-guard.md). Indeed, if one insists on the separate one-new-prime test ignoring the old CRT marks, 127 is still the first with any safe nonzero residues (21 choices). The joint test succeeds where each standalone smaller prime test fails.

```js
const rows=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18],[257,16,7,15],[97,48,47,23],[673,48,15,39],[61681,40,18,38]], W=1486716435183907928430106078430361451303185n, T=[{"vals":[7,15,47,18],"sol":[0,114688,139264,253952,8191,122879,147455,262143]},{"vals":[7,47,15,18],"sol":[0,114688,139264,253952,8191,122879,147455,262143]},{"vals":[15,23,39,18],"sol":[0,114688,139264,253952,8191,122879,147455,262143]},{"vals":[15,39,23,18],"sol":[0,114688,139264,253952,8191,122879,147455,262143]}];
const check=(rows,W,T)=>{
let mod=(a,p)=>(a%p+p)%p,pow=(a,b,p)=>{let r=1n;for(;b;b>>=1n,a=a*a%p)if(b&1n)r=r*a%p;return r};
let P=rows.map(r=>BigInt(r[0])), F=new Set(), base=new Set(),exception=new Set(), safeQ=[];
for(let m=1n,e=0;e<240;e++,m=2n*m%W)for(let p of P)for(let z of [p,-p])exception.add(String(mod(m+z,W)));
for(let {vals,sol} of T){
 let rr=rows.slice(0,14).concat(rows.slice(14).map(([p,d],j)=>[p,d,vals[j],(vals[j]+d/2)%d]));
 for(let c of sol){let k=0n,M=1n;
  for(let j=0;j<rr.length;j++){let [q,d,r,s]=rr[j],p=BigInt(q);let t=r===null?-pow(2n,BigInt((d-s)%d),p):pow(2n,BigInt((d-r)%d),p);if(c>>j&1)t=-t;k+=M*mod((t-k)*pow(M%p,p-2n,p),p);M*=p;}
  for(let e=0,x=k;e<240;e++,x=2n*x%W)F.add(String(x));
  if(c===0||c===262143)for(let e=0,x=k;e<240;e++,x=2n*x%W)base.add(String(x));
 }
}
const primal=n=>n>1&&!Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).some(d=>n%d===0);
for(let q=3;q<=127;q+=2)if(primal(q)&&!P.includes(BigInt(q))){let R=[],O=new Set();for(let x=1;!O.has(x);x=2*x%q)O.add(x);let bad=new Set();for(let h of O)for(let p of P)for(let z of [p,-p])bad.add(Number(mod(BigInt(h)+z,BigInt(q))));for(let a=1;a<q;a++)if(!bad.has(a))R.push(a);if(R.length)safeQ.push([q,R]);}
let clean=[...F].filter(x=>!exception.has(x));let odd=x=>BigInt(x)&1n?BigInt(x):BigInt(x)+W;
let least=X=>X.reduce((a,x)=>a===null||odd(x)<a?odd(x):a,null)?.toString();
return {total:F.size,base:base.size,exc:exception.size,clean:clean.length,least:least(clean),leastBase:least([...base].filter(x=>!exception.has(x))),safeQ};};
const r=check(rows,W,T);
if(JSON.stringify(r)!=="{\"total\":1920,\"base\":960,\"exc\":8570,\"clean\":1920,\"least\":\"2554164110133949664095214301071881357919\",\"leastBase\":\"2554164110133949664095214301071881357919\",\"safeQ\":[[127,[10,16,20,22,24,30,36,41,44,48,50,60,64,72,76,86,89,96,103,106,110]]]}")throw Error("signed closure");
```
