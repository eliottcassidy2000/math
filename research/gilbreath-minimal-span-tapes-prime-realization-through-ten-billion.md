# Exact realization check of 45 minimum-span Gilbreath tapes

The [all-separation minimum-span calculation](https://github.com/eliottcassidy2000/math/blob/3c6d7f8330dd22ab77e2d6b66594184073de29da/research/gilbreath-all-separations-minimizer-count-and-bridge-subdivision.md) supplies the templates, including **all** admissible bridge subdivisions. Across precisions 1–20 there are **45 distinct offset tapes** (after deduplicating across precisions). This check exhausts odd starting primes up to **10¹⁰** for those templates. It allows the right endpoint to extend past the cutoff, so it is a bound on the start, not the final site.

There are **37 pairs of a tape and a start** for which every marked entry is prime, but **none** is a tape of consecutive primes. Counts by precision 1 through 20, including shared tapes in each applicable precision, are

    10, 10, 0, 0, 1, 3, 0, 5, 2, 5, 0, 0, 1, 0, 2, 1, 3, 1, 1, 2.

At precisions 1 and 2, the closest marked-site occurrence starts at 7477. All 13 marked sites of the corresponding subdivision are prime; there are still five extra primes at offsets 10,22,70,84,96. At precision 6, the occurrence starting at 579231937 is missing no marked site, but has six extra primes at offsets 16,34,42,154,186,190. This is a distinction between a *complete prime tuple* and a *consecutive* tape, not just a sieve survivor. For templates with span above 10,000 the replay stops the extra-site check at the first extra prime; it makes no minimum-extra-count claim there.

This extends a check in a different direction from the [all-span consecutive-prime census](https://github.com/eliottcassidy2000/math/blob/b67aa97da45f67a75ae450e0e39afe66f78f0d9c/research/gilbreath-actual-prime-first-drop-overlap-billion-and-span-records.md): it reaches a higher start for a *fixed narrow bank of shortest admissible templates*, not for every possible tape. The [bridge wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/e51acff6ff215236078ed018d6be555bb15479ec/research/gilbreath-bridge-exact-wheel-phase-fibers.md) supplies a structural reason to keep gap sites explicit, but the full prime/composite check is separate. No conclusion follows about larger starts, non-minimal templates, or Gilbreath's leading column.

## Exhaustion certificate

The literal offset list below is obtained from the minimum-span replay, multiplying half-gaps by two, taking cumulative sums, and inserting each permitted bridge subdivision. Starting primes at most 101 are checked directly, since a marked prime can equal a sieve prime. For larger starts, enumerate every admissible residue in the CRT wheel and subsequently screen further primes. The base-two strong probable-prime check is used only as a **rejection** filter: it does not certify primality. Trial division settles every surviving marked site and every reported extra prime. For the literal two closest examples above the replay also uses an independent full interval trial-division check.

```js
function wheel(T){
 let A=[0],M=1;
 for(const p of [2,3,5,7,11,13,17,19,23]){
  const bad=new Set(T.map(t=>(p-t%p)%p));
  if(bad.size===p)return {M:p,A:[]};
  if(A.length*(p-bad.size)>400000)break;
  const B=[];for(const a of A)for(let j=0;j<p;j++){const x=a+M*j;if(!bad.has(x%p))B.push(x);}
  A=B;M*=p;
 }
 return {A,M};
}function strong2(n){
 if(n===2)return true;if(n<2||n%2===0)return false;
 const m=BigInt(n);let d=m-1n,s=0;while(!(d&1n)){d>>=1n;s++;}
 let a=2n,x=1n;while(d){if(d&1n)x=x*a%m;a=a*a%m;d>>=1n;}
 if(x===1n||x===m-1n)return true;
 for(let j=1;j<s;j++){x=x*x%m;if(x===m-1n)return true;}return false;
}
function prime(n){
 if(n<2)return false;if(n%2===0)return n===2;
 for(let p=3;p*p<=n;p+=2)if(n%p===0)return false;return true;
}
function scan(T,B){
 const s=T.at(-1),Z=new Set(T),exactHoles=s<=10000;
 const PS=[29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101];
 const filters=PS.map(p=>{const v=new Uint8Array(p);for(const a of T)v[(p-a%p)%p]=1;return v;});
 const {M,A}=wheel(T);let all=0,hit=0,first=0,min=Infinity,near,after101=0,firstLarge=0;
 function check(n,filter){
  if(filter&&filters.some((v,j)=>v[n%PS[j]]))return;
  if(filter&&T.some(t=>!strong2(n+t)))return;
  if(T.some(t=>!prime(n+t)))return;
  all++;if(n>101){after101++;if(!firstLarge||n<firstLarge)firstLarge=n;}
  const extra=[];for(let t=2;t<s;t+=2)if(!Z.has(t)&&strong2(n+t)&&prime(n+t)){extra.push(t);if(!exactHoles)break;}
  if(!extra.length){hit++;if(!first||n<first)first=n;}
  if(extra.length<min||(near&&extra.length===min&&n<near[0])){min=extra.length;near=[n,extra];}
 }
 for(let n=3;n<=Math.min(B,101);n+=2)check(n,false);
 for(let n=0;A.length&&n<=B;n+=M)for(const a of A)if(n+a>101&&n+a<=B)check(n+a,true);
 return {all,hit,first,min,near,after101,firstLarge};
}
const tapes=[[0,4,12,30,40,46,60,64,72,82,100,106],[0,4,12,30,40,46,52,60,64,72,82,100,106],[0,4,12,30,40,46,54,60,64,72,82,100,106],[0,4,12,30,40,46,52,54,60,64,72,82,100,106],[0,4,12,22,40,46,60,64,72,90,100,106],[0,4,12,22,40,46,54,60,64,72,90,100,106],[0,2,12,48,50,56,60,62,72,92,110,116],[0,6,18,48,50,56,60,66,78,92,110,116],[0,6,18,32,50,56,60,66,78,108,110,116],[0,2,6,18,62,66,68,72,116,128,132],[0,2,12,84,86,90,92,102,110,176,180],[0,2,12,20,86,90,92,102,174,176,180],[0,2,8,140,150,162,164,170,174,312,324],[0,2,8,12,150,162,164,170,302,312,324],[0,2,14,146,152,162,164,176,180,314,324],[0,4,12,22,160,162,166,174,312,322,324],[0,2,12,20,278,282,284,294,558,560,564],[0,2,6,18,542,546,548,552,1076,1088,1092],[0,2,6,536,542,546,548,552,570,1088,1092],[0,2,12,1044,1046,1050,1052,1062,1070,2096,2100],[0,2,12,20,1046,1050,1052,1062,2094,2096,2100],[0,2,12,2066,2070,2082,2084,2094,2100,4152,4164],[0,2,14,2066,2070,2082,2084,2096,2100,4152,4164],[0,2,14,2066,2072,2082,2084,2096,2100,4154,4164],[0,4,12,2070,2080,2082,2086,2094,2104,4162,4164],[0,4,12,22,2080,2082,2086,2094,4152,4162,4164],[0,2,12,20,4118,4122,4124,4134,8238,8240,8244],[0,2,12,8210,8214,8222,8232,8234,8244,8250,16446,16454],[0,2,14,8210,8214,8222,8232,8234,8246,8250,16446,16454],[0,2,14,8210,8214,8222,8226,8232,8234,8246,8250,16446,16454],[0,2,12,16404,16406,16410,16412,16422,16430,32816,32820],[0,2,12,20,16406,16410,16412,16422,32814,32816,32820],[0,2,12,18,32790,32798,32802,32804,32814,65588,65592,65600],[0,2,12,20,65558,65562,65564,65574,131118,131120,131124],[0,2,6,18,131102,131106,131108,131112,262196,262208,262212],[0,2,6,131096,131102,131106,131108,131112,131130,262208,262212],[0,2,12,262164,262166,262170,262172,262182,262190,524336,524340],[0,2,12,20,262166,262170,262172,262182,524334,524336,524340],[0,2,8,524300,524310,524322,524324,524330,524334,1048632,1048644],[0,2,8,12,524310,524322,524324,524330,1048622,1048632,1048644],[0,2,14,524306,524312,524322,524324,524336,524340,1048634,1048644],[0,4,12,22,524320,524322,524326,524334,1048632,1048642,1048644],[0,2,12,20,1048598,1048602,1048604,1048614,2097198,2097200,2097204],[0,2,6,18,2097182,2097186,2097188,2097192,4194356,4194368,4194372],[0,2,6,2097176,2097182,2097186,2097188,2097192,2097210,4194368,4194372]];
const byPrecision=[[0,1,2,3,4,5],[0,1,2,3,4,5],[6,7,8],[9],[10,11],[12,13,14,15],[16],[17,18],[19,20],[21,22,23,24,25],[26],[27,28,29],[30,31],[32],[33],[34,35],[36,37],[38,39,40,41],[42],[43,44]];
const expected=[10,10,0,0,1,3,0,5,2,5,0,0,1,0,2,1,3,1,1,2];
const B=10000000000;
const R=tapes.map(A=>scan(A,B));
if(R.some(x=>x.hit)||R.reduce((s,x)=>s+x.all,0)!==37)throw Error("totals");
if(byPrecision.map(G=>G.reduce((s,i)=>s+R[i].all,0)).join()!==expected.join())throw Error("precision counts");
for(const [i,n,extra] of [[1,7477,[10,22,70,84,96]],[15,579231937,[16,34,42,154,186,190]]]){
 const A=tapes[i], S=new Set(A), q=[];
 for(let t=0;t<=A.at(-1);t+=2)if(prime(n+t)){if(!S.has(t))q.push(t);}
 if(A.some(t=>!prime(n+t))||q.join()!==extra.join())throw Error("literal witness");
}

```
