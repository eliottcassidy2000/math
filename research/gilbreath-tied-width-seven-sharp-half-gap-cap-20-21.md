# The width-seven tied collision has sharp half-gap caps 20 and 21

With seven gaps, fix the first and last gaps and the total span. Two sorted integer offset lists share the first three exact power sums and the full absolute-difference comparison tape (signs **and zeros**), but the apex may differ. If K is the largest of both lists' half-gaps, then:

| Condition | Minimum K | Extremizers up to simultaneous reflection |
|---|---:|---:|
| Integer templates | 20 | 1 |
| Both lists separately wheel-admissible | 21 | 1 |
| Their union wheel-admissible | 21 | 1 |

These are the tied counterparts of [the strict half-gap bounds 35 and 55](https://github.com/eliottcassidy2000/math/blob/51aa7e92fa8f5695b91ac6859075e99f73920d7d/research/gilbreath-width-seven-moment-collision-sharp-gap-caps-35-55.md). The first row has witnesses
```
(0,2,21,27,34,40,59,70)
(0,2,22,25,36,39,59,70).
```
For the admissible optimum use
```
(0,1,21,27,34,40,60,72)
(0,1,22,25,36,39,60,72).
```
Both pairs have common free moments (122,3926,132248), comparison tape `+-+-+- / --0+- / +-+- / +0- / -+ / +` and apices 1 and 7. In the first pair both tapes fill mod 3. In the second the union misses at least one residue at 3,5,7,11 (e.g. 2,3,3,2, respectively), which suffices for all odd primes because there are only twelve distinct marked sites. Doubling handles parity. Reflection gives the other attaining pair at each minimum.

## Actual primes: the minimum is now either 42 or 44 in ordinary gap units

The reflected first cap-21 tape occurs at
```
54943387, 54943411, 54943451, 54943463,
54943477, 54943489, 54943529, 54943531.
```
Trial division verifies every integer in the interval, not only the marks. The partner is not known to occur. In a targeted scan through 300 million the four cap-21 shapes A,B,rev(A),rev(B) had 17,50,20,48 all-marked-prime placements, respectively; only this one was a consecutive-prime window. The strict cap-55 search is a different problem.

For a pair of actual consecutive odd-prime windows above 11 sharing the full tape and three moments, K≥21 by the wheel lower bound. On the other hand [Heraclitus’s actual span-65 pair](https://github.com/eliottcassidy2000/math/blob/e33f8d1becf71f6bf8416aa365b67ebc67c70393/research/heraclitus-gilbreath-actual-width-seven-cubic-moment-collision.md) has largest half-gap 22. Hence the actual ordinary-gap minimum is one of the two even numbers **42 and 44**. The only way to attain 42 is for a cap-21 extremizing pair to have both orientations realized consistently. This does not prove that 42 is attained or address the wall starting at 2. A useful structural observation is that the new free quartets are the old actual pair's free quartets translated by 7 and exchanged. Thus the changed optimum comes from the pins, not from a new ideal quartic; the same [prime-power split mechanism](https://github.com/eliottcassidy2000/math/blob/21c313e794df428aef5ad5f0016c9bf25e4a1ce3/research/gilbreath-ideal-moment-alias-prime-power-splitting-tree.md) still applies to the free sites.

## Completeness of the cap census

Three internal gaps specify a free quartet up to translation. Enumerate the 22³ choices, and replace offsets x by 4x−S where S is their sum. Two centered choices can come from one common first-moment class exactly when their remainders mod 4 agree. Equality of their next two centered moments is then equivalent to equality of the raw second and third moments after matching the mean. Use those two centered sums, the remainder and the full internal sign tape as the bucket key. Absolute differencing within the free-offset interval appears in the full tape, so it is a necessary filter even when ties are allowed. Thirteen distinct pairings of centered shapes survive. Normalize their joint smallest free site, then enumerate the first pin f, the common translation e, the penultimate pin l, and the last gap t. Each loop limit in the replay checks one of the four exterior gaps against K. Thus the census covers all smaller caps too, not just the displayed witnesses. It gives two attaining pairs in each row, both accounted for by simultaneous reflection.

## Archive inputs

- [March special-lambda tournament fibers](https://github.com/eliottcassidy2000/math/blob/e499d95d5a421e7de97c5fbb66f5e7b470ddb253/05-knowledge/results/special_lambda_fibers.out) suggested first grouping by a strong observable and then keeping its named ambiguous shapes. Here matching moments do not determine the apex; the finite tournament counts are not a bound on primes.
- [June Three-Gap/Stern–Brocot cap kernel](https://github.com/eliottcassidy2000/math/blob/fec059f3ddb1a1bb0da150dbe996cb25400e91f5/04-computation/lrc_kernel_threegap_recursion_macmini_S75.py) motivates separating internal gap patterns from scaling and endpoint choices. Its rotation recursion does not apply to the absolute-difference fold.
- [November matching boundaries in ternary returns](https://github.com/eliottcassidy2000/math/blob/c7ab950136cf29be9d74ce4a0ab98fc8db40ce2b/05-knowledge/results/boundary_carry_returns_20261103/PROOFS.md) reinforces the distinction between a matched interior and a retained boundary. The [end-gap interval atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/30f0427be3ad103ef86f0cd3a482ce0132a60503/abstract-concepts/gilbreath-common-sign-end-gap-interval.md) gave the boundary-first organization; since K is small, direct iteration also checks every tied endpoint. No statement about prime distributions is imported from either.

## Exact replays

Census:
```js
const K=22,B=new Map(),shapes=[];
function sig(a){
 let u=a.slice(1).map((x,i)=>x-a[i]),r=0;
 while(u.length>1){
  const v=[];for(let i=1;i<u.length;i++){
   const d=u[i]-u[i-1];r=3*r+1+Math.sign(d);v.push(Math.abs(d));
  }u=v;
 }return [r,u[0]];
}
const gap=a=>Math.max(...a.slice(1).map((x,i)=>x-a[i]));
for(let a=1;a<=K;a++)for(let b=1;b<=K;b++)for(let c=1;c<=K;c++){
 const u=[0,a,a+b,a+b+c], S=u.reduce((x,y)=>x+y,0), v=u.map(x=>4*x-S);
 const g=sig(u)[0], key=[v.reduce((x,y)=>x+y*y,0),v.reduce((x,y)=>x+y*y*y,0),S&3,g].join();
 const old=B.get(key);
 if(!old){B.set(key,[v]);continue;}
 for(const w of old){const h=Math.min(v[0],w[0]);shapes.push([v.map(x=>(x-h)/4),w.map(x=>(x-h)/4)]);}
 old.push(v);
}
const p=[3,5,7,11,13],pass=a=>p.every(r=>new Set(a.map(x=>x%r)).size<r);
const best=[K+1,K+1,K+1],count=[0,0,0],witness=[[],[],[]];
for(const [u,v] of shapes){
 const L=Math.max(u[0],v[0]),R=Math.min(u[3],v[3]),M=Math.max(u[3],v[3]);
 for(let f=1;f<=K;f++)for(let e=f+1;e<=f+K-L;e++)for(let l=e+M+1;l<=e+R+K;l++){
  const X=[0,f,...u.map(x=>x+e),l],Y=[0,f,...v.map(x=>x+e),l],g=sig(X),h=sig(Y);
  if(g[0]<0||g[0]!==h[0])continue;
  for(let t=1;t<=K;t++){
   const A=[...X,l+t],B=[...Y,l+t],q=Math.max(gap(A),gap(B));
   if(q>Math.max(...best))continue;
   const a=sig(A),b=sig(B);
   if(a[0]<0||a[0]!==b[0]||a[1]===b[1])continue;
   const separate=pass(A)&&pass(B);
   for(let i=0;i<3;i++)if([true,separate,separate&&pass([...A,...B])][i]&&q<=best[i]){
    if(q<best[i]){best[i]=q;count[i]=0;witness[i]=[];}count[i]++;if(witness[i].length<60)witness[i].push([A,B,a[1],b[1]]);
   }
  }
 }
}
const normalize=([a,b])=>[a.join(),b.join()].sort().join("/");
const orbit=ab=>{const z=ab[0].at(-1), c=ab.slice(0,2).map(a=>a.slice().reverse().map(x=>z-x));return [normalize(ab),normalize(c)].sort()[0];};
const orbits=witness.map(L=>new Set(L.map(orbit)).size);
console.log(JSON.stringify({best,count,orbits,witness:witness.map(w=>w.slice(0,4)),shapes:shapes.length}));
if(String(best)!=="20,21,21"||String(orbits)!=="1,1,1"||String(count)!=="2,2,2"||shapes.length!==13)throw Error("unexpected census");
```

Targeted prime-placement scan, using CRT to skip impossible starting residues, then trial division:
```js
const A=[0,1,21,27,34,40,60,72],B=[0,1,22,25,36,39,60,72];
const flip=T=>T.slice().reverse().map(t=>72-t);
function scan(T,N){
 const ps=[3,5,7,11,13,17,19], T2=T.map(h=>2*h);let R=[1],M=2;
 for(const p of ps){const bad=new Set(T2.map(t=>(p-t%p)%p)), U=[];
 for(const r of R)for(let k=0;k<p;k++){const a=r+k*M;if(!bad.has(a%p))U.push(a);}
 R=U;M*=p;}
 const B=Math.floor(Math.sqrt(N)),S=new Uint8Array(B+1),P=[];
 for(let p=2;p<=B;p++)if(!S[p]){P.push(p);for(let j=p*p;j<=B;j+=p)S[j]=1;}
 const prem=P.filter(p=>p>19&&p<=199),tail=P.filter(p=>p>199);
 function small(x){for(const p of prem)if(x%p===0)return x===p;return true;}
 function big(x){if(!small(x))return false;for(const p of P){if(p*p>x)return x>1;if(x%p===0)return x===p;}return x>1;}
 const all=[],consecutive=[];
 function check(a){
   for(const t of T2)if(!small(a+t))return;
   for(const t of T2)for(const p of tail){if(p*p>a+t)break;if((a+t)%p===0)return;}
   all.push(a);
   for(let t=2;t<144;t+=2)if(!T2.includes(t)&&big(a+t))return;
   consecutive.push(a);
 }
 for(let a=3;a<=199;a+=2)if(T2.every(t=>big(a+t))){all.push(a);if([...Array(71)].every((_,j)=>T2.includes(2*j+2)||!big(a+2*j+2)))consecutive.push(a);}
 for(let base=0;base<=N-144;base+=M)for(const r of R){const a=base+r;if(a<=199||a+144>N)continue;check(a);}
 return {R:R.length,all:all.length,last:all.at(-1),consecutive};
}
const N=300_000_000;
const out=[A,B,flip(A),flip(B)].map(T=>scan(T,N));
if(String(out.map(t=>t.all))!=="17,50,20,48"||String(out.flatMap(t=>t.consecutive))!=="54943387")throw Error(JSON.stringify(out));
console.log(JSON.stringify(out));

```
