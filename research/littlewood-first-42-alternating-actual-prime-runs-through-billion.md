# Actual alternating-gap runs through a billion: eight, not twelve

The [exact wheel calculation](https://github.com/eliottcassidy2000/math/blob/3af50ee324823a2824a2e5a9bff00af372f0e291/research/first-42-two-gap-alternation-exact-prime-wheel-ceilings.md) gives 98 ordered pairs of even full gaps A,B≤42 with opposite nonzero residues mod 3. Three pairs permit an admissible 12-site template. I checked the **consecutive** prime sequence, allowing starting prime p with 3<p≤10^9, and including prime endpoints beyond 10^9 when required.

**The actual ceiling on this checked interval is eight sites.** Nine orientations reach eight. The three 12-site wheel leaders (14,16), (28,2), (28,32) attain only 8, 8, 6 sites, respectively. The earliest eight-site train starts at **67,944,073**, with gaps 10,8 alternating. Among the 98 orientations, the actual maxima 4,5,6,7,8 occur 14,25,34,16,9 times. Exactly 63 equal their admissibility ceiling; one exceeds it because the obstructing small prime is an actual term.

|Full gaps|Wheel ceiling|First actual 8-site start|
|---|---:|---:|
|2, 28|11|263872067|
|10, 2|8|76855357|
|10, 8|8|67944073|
|10, 14|8|472056259|
|10, 20|8|243160483|
|14, 16|12|227179553|
|16, 14|11|360767593|
|20, 4|8|755964569|
|28, 2|12|135250411|

The small-prime exception is (2,4): wheel ceiling five but the seven-site run 5,7,11,13,17,19,23 exists. This is not a wheel failure: the zero mod 5 is occupied by 5 itself. For this orientation it is the only possible exception to the five-site bound, since a run starting above 5 excludes that rescue.

## Procedure

Segment the odd integers, crossing out multiples of every odd prime p≤sqrt(segment end), starting at or above p². This generates actual consecutive primes, not merely primality on marked template sites. The trailing alternating run either extends by a matching gap two steps back or restarts with the last two gaps. A longest suffix and that suffix with its first site removed are the only candidates needed at each ending prime, one for each orientation. The implementation uses a 32-prime ring buffer with an explicit size check; all starts are tested against the requested height before saving. The scan through 10^9+600 leaves ample endpoint margin: any run of nine sites extends by at most 8·42 from its start. Thus absence of nine also rejects every larger run commencing below the cutoff, including runs that would finish outside the scan.

This is a finite actual-prime result. The [fixed-period asymptotic](https://github.com/eliottcassidy2000/math/blob/643616f0450485a52b8a761a0944c902147d6ba7/research/littlewood-gilbreath-fixed-period-prime-gap-circular-spacing-law.md) concerns the different problem of increasing the allowed gap scale.

```js

const X=1_000_000_000,B=1<<21,Z=X+600;
const small=new Uint8Array(Math.floor(Math.sqrt(Z))+1), Q=[];
for(let p=3;p<small.length;p+=2)if(!small[p]){
 Q.push(p);for(let j=p*p;j<small.length;j+=2*p)small[j]=1;
}
const best=new Uint8Array(43*43), start=new Uint32Array(43*43);
const P=new Uint32Array(32);let n=0,last=0,lastgap=0,older=0,run=0;
function legal(a,b){return a<=42&&b<=42&&a%3&&b%3&&(a+b)%3===0;}
function save(k,len,s){if(s>3&&s<=X&&len>best[k]){best[k]=len;start[k]=s;}}
for(let lo=1;lo<=Z;lo+=2*B){
 const L=Math.min(B,1+Math.floor((Z-lo)/2)), mark=new Uint8Array(L);
 for(const p of Q){
  if(p*p>lo+2*(L-1))break;
  let s=Math.max(p*p,Math.ceil(lo/p)*p);if(!(s%2))s+=p;
  for(let i=(s-lo)/2;i<L;i+=p)mark[i]=1;
 }
 for(let i=0;i<L;i++)if(!mark[i]){
  const x=lo+2*i;if(x<=3)continue;
  const g=x-last;P[n&31]=x;
  if(legal(g,lastgap)){
   run=(g===older&&run>=3)?run+1:3;
   if(run>=32)throw Error('ring buffer limit');
   const a=run%2?lastgap:g,b=run%2?g:lastgap;
   save(a*43+b,run,P[(n-run+1)&31]);
   if(run>=4)save(b*43+a,run-1,P[(n-run+2)&31]);
  }else run=0;
  n++;older=lastgap;lastgap=g;last=x;
 }
}
const caps=[];
function ceiling(a,b){
 let S=a+b,m=43;
 for(const p of [3,5,7,11,13,17,19,23,29,31,37,41]){
  if(S%p===0)continue;let c=0;while((c*S-a)%p)c++;
  m=Math.min(m,c?Math.min(2*Math.max(c,p-c),2*Math.max(c-1,p-c)+1)-1:2*p-2);
 }
 return m;
}
for(let a=2;a<=42;a+=2)for(let b=2;b<=42;b+=2)if(legal(a,b)){
 let ix=43*a+b,m=ceiling(a,b);caps.push([a,b,m,best[ix],start[ix]]);
}

const hist=caps.reduce((a,x)=>(a[x[3]]=(a[x[3]]??0)+1,a),{});
if(n!==50847564 || last!==1000000579 ||
 JSON.stringify(hist)!=='{"4":14,"5":25,"6":34,"7":16,"8":9}' ||
 caps.filter(x=>x[2]===x[3]).length!==63 ||
 JSON.stringify(caps.filter(x=>x[3]>x[2]))!=="[[2,4,5,7,5]]" ||
 JSON.stringify(caps.filter(x=>x[3]===8))!=="[[2,28,11,8,263872067],[10,2,8,8,76855357],[10,8,8,8,67944073],[10,14,8,8,472056259],[10,20,8,8,243160483],[14,16,12,8,227179553],[16,14,11,8,360767593],[20,4,8,8,755964569],[28,2,12,8,135250411]]")throw Error("prime census");
```
