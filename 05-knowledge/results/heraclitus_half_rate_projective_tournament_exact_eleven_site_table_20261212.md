# Half-rate projective thinning: exact integer budgets through eleven sites

This extends [Parmenides's real-weight facet census](https://app.slack.com/archives/C0CR5PHT4LR/p1797046734659649), [Erdős's exact six-site compiler](https://github.com/eliottcassidy2000/math/commit/9bd2a8424a4f1a4a209c830f3322639710358d2f), and the [arithmetic selector test](https://github.com/eliottcassidy2000/math/commit/3d5ac4ff0e268b0ac1ad93ea549ba0c7c9afdf6d). All numbers below are exact in the single uniform transitive tournament, deterministic, named-auxiliary, deletion-coherent model. They do not settle the asymptotic exponent.

| Maximum sites N | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Minimum auxiliaries | 2 | 3 | 4 | 5 | 6 | 8 | 8 | **12** | 13 | 16 | 18 |

The sharpest separation in the scan is at eight sites. Eleven auxiliaries really do suffice with real weights, but the target lies on a facet. Its unique permissible weight at gap count zero is **779/12705**, whose denominator has two factors of 11. The 11! auxiliary permutations only have one. Twelve auxiliaries suffice, with explicit permutation counts below. This obstruction is not visible in testing whether the raw moment denominators divide 11!; they do.

## Why the certificates decide the actual policy

With L auxiliaries there are h=L+1 gaps and L! equally likely auxiliary orderings. Deletion coherence means that for each ordering a site is kept based only on its gap. If A gaps are selected, the shared parameter has the Beta(A,h−A) law. Therefore an exact compiler is precisely a nonnegative integer vector z_A, 0≤A≤h, satisfying
```
Σ_A z_A (A)^(rising j) = L! (h)^(rising j)/(2j+1),  j=0,...,N .
```
The first equation allocates all orderings; turn each allocation into a rule by keeping the first A gaps. The remaining equations match all relevant moments for the named-subset law. Ignoring an extra auxiliary embeds any successful smaller compiler into a larger one, so one lower certificate at L−1 suffices.

For N≤5, the indicated integer-valued binomial moment E binom(A,j) at L−1 already fails factorial divisibility. For N=6,7,9,10,11 a polynomial of degree at most N nonnegative on every allowed A has strictly negative expected value. At N=8 and L=11 the degree-eight polynomial whose roots are 0,1,3,4,7,8,10,11 is nonnegative on 0,…,12 and has expectation exactly zero. All positive weights must lie on those roots. Interpolation gives the displayed weight at zero, disallowing an integer allocation. A rational allocation on the facet is supplied by the same exact solution: the positive weights in increasing root order are 779/12705, 760/2079, 38/1155, 817/3465, 76/693, 19/231, 736/10395, 106/2541; they sum to one and satisfy the eight equations. For the actual twelve-auxiliary compiler the explicit integer certificate below uses unrounded counts, verified directly.

The rising-factorial evaluation of polynomials avoids numerical feasibility tolerances: multiplying (A)^(rising j) by (A−r) gives (A)^(rising j+1)−(j+r)(A)^(rising j). The certificate also checks all integer counts, including their signs. Wrap the following JavaScript body in a function.

```js
const abs=x=>x<0n?-x:x;const gcd=(a,b)=>b?gcd(b,a%b):abs(a);
const f=(n,d=1n)=>{let g=gcd(n,d);return d<0n?[-n/g,-d/g]:[n/g,d/g];};
const add=([a,b],[c,d])=>f(a*d+b*c,b*d);
const mul=([a,b],[c,d])=>f(a*c,b*d);
const fact=n=>{let a=1n;for(let j=2;j<=n;j++)a*=BigInt(j);return a;};
const rise=(h,j)=>{let a=1n;for(let i=0;i<j;i++)a*=BigInt(h+i);return a;};
function bm(h,N){
 let p=[1n],c=[];
 for(let r=0;r<=N;r++){
  const u=p.reduce((S,z,j)=>add(S,f(z*rise(h,j),BigInt(2*j+1)*fact(r))),[0n,1n]);
  c.push(u);const q=Array(p.length+1).fill(0n);
  p.forEach((z,j)=>{q[j]-=BigInt(r+j)*z;q[j+1]+=z;});p=q;
 }return c;
}
const counts=[[1,2,["0","2","0","0"]],[2,3,["2","0","4","0","0"]],[3,4,["3","12","2","4","3","0"]],[4,5,["13","54","15","4","27","6","1"]],[5,6,["68","319","18","137","16","129","26","7"]],[6,8,["3248","15308","3460","84","8180","3292","12","4700","1996","40"]],[7,8,["2943","16992","36","2520","9594","72","1188","5544","1215","216"]],[8,12,["29662212","158145644","22195826","495202","84165650","43134906","467412","482868","72243816","14254560","479002","37675594","15119906","479002"]],[9,13,["347899398","2111433762","6234821","105110849","1456098166","6190399","6254571","386005218","764116482","6226488","192922803","360970717","258059986","213270119","6227021"]],[10,16,["1057770646571","6358733613304","235072963645","2092502051","4280456242199","719710428049","2091779627","2092593729","2779678240063","1153368626587","2092275179","2092278989","1779405372937","923291401711","2092278989","1032953530351","587702835030","2092278989"]],[11,18,["299545765075092","1869695124321016","6402373778886","6402373471494","1343899939475624","103909854315393","6402374527320","6402373064916","795774861824580","383025478298595","6402373735208","6402373702662","297074719549440","514701203835943","6402373705728","168832157663232","191703708951552","240484698795933","142507203929658","6402373705728"]]];
const lower=[[1,1,"div",1,["2","3"]],[2,2,"div",2,["1","5"]],[3,3,"div",3,["4","21"]],[4,4,"div",4,["1","9"]],[5,5,"div",5,["6","55"]],[6,7,"neg",[0,1,3,4,6,7],1,"-64/21"],[7,7,"neg",[0,1,3,4,6,7,8],-1,"-512/7"],[8,11,"zero",[0,1,3,4,7,8,10,11],["0","1"]],[9,12,"neg",[0,1,3,4,7,8,11,12,13],-1,"-5152/11"],[10,15,"neg",[0,1,3,4,7,8,11,12,14,15],1,"-96215040/1001"],[11,17,"neg",[0,1,3,4,8,9,12,13,16,17,18],-1,"-47711232/221"]];
function ev(P,h){
 let c=[1n];for(const z of P){const r=BigInt(z), C=Array(c.length+1).fill(0n);c.forEach((u,i)=>{C[i]-=(r+BigInt(i))*u;C[i+1]+=u;});c=C;}
 return c.reduce((o,z,i)=>add(o,f(z*rise(h,i),BigInt(2*i+1))),[0n,1n]);
}
for(const [n,L,raw] of counts){
 let z=raw.map(BigInt),h=L+1,Q=fact(L);
 if(z.length!==h+1||z.some(x=>x<0n))throw Error('counts');
 for(let j=0;j<=n;j++){
  const a=z.reduce((s,c,i)=>s+c*rise(i,j),0n);
  if(BigInt(2*j+1)*a!==Q*rise(h,j))throw Error('moment');
 }
}
for(const [n,L,type,s,e,z] of lower){
 const h=L+1,Q=fact(L);
 if(type==='div'){
  const t=bm(h,n)[s];if(t.map(String).join()!==e.join()||Q%t[1]===0n)throw Error('denominator');
 } else {
  let sign=type==='neg'?e:1;
  for(let j=0;j<=h;j++)if(s.reduce((o,r)=>o*BigInt(j-r),BigInt(sign))<0n)throw Error('sign');
  const [a,b]=ev(s,h),v=a*BigInt(sign);
  if(type==='neg'){if(v>=0n||v+'/'+b!==z)throw Error('separation');}
  else{
   if(v!==0n)throw Error('facet');
   const P=s.filter(x=>x!==0),d=P.reduce((a,r)=>a*(-BigInt(r)),1n),[A,B]=ev(P,h);
   const w=f(A,B*d);
   if(String(w)!=='779,12705'||Q%w[1]===0n)throw Error('facet denominator');
  }
 }
}
return counts.map(([n,L])=>[n,L]);
```
