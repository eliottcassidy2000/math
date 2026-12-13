# A ten-million-period obstruction for the five coefficients below 78,557

**Finite exact result:** none of 21,181, 22,699, 24,737, 55,459, 67,607 has a finite prime covering certificate with period at most 10,000,000. The signed-input extension below strengthens the cutoff individually, beyond 4.96×10²¹ for 21,181. These are the five coefficients tracked by [PrimeGrid's Seventeen or Bust search](https://www.primegrid.com/forum_thread.php?id=10696). This does not rule them out as Sierpiński numbers: higher-period covers and compositeness without any finite cover remain possible. Nor does it exhibit a new prime of the form k·2ⁿ+1.

For comparison, Selfridge's 78,557 has the [seven-prime certificate](https://www.cs.uwyo.edu/~ruben/static/pdf/sierpinski.pdf) of period 36. The six modulus/residue pairs for 3,5,7,13,19,37 are (2,0),(4,1),(3,1),(12,11),(18,15),(36,27); for 73 it is (9,3). Every class modulo 36 falls in one of these and the factor is proper for all n≥1. This proves that 78,557 is a Sierpiński number, not that it is the least.

## A period test that does not factor a Mersenne number

A cover of period P uses primes whose 2-orders all divide P. A necessary condition at every exponent n is therefore

    gcd(k·2^n+1, 2^P−1)>1.

The condition at n=0 is necessary too, by using the positive exponent P. Conversely if these gcds are all greater than one for n=0,…,P−1, prime divisors of 2^P−1 cover all exponent residues; to certify compositeness one must still check that no required divisor is the whole term at a small exponent. Only the necessary direction is used below. The second gcd input can be reduced by modular powering, without constructing 2^P−1.

Start by factoring the 36 terms n=0,…,35. For each term compute the 2-orders of all its prime factors. Maintain the divisibility-minimal possible LCMs obtained by taking one order per term; a multiple of a retained number can be discarded because taking more LCMs preserves divisibility. An LCM above the cap can never later fall below it. Every candidate period up to the cap is now a multiple of one of the resulting minimal LCMs. For each such period test gcds with forms having n up to 500, rejecting immediately upon reaching gcd one. Moving the last successful witness exponent to the front speeds up checking nearby periods, without changing the result.

| k | Smallest period surviving n=0…35 | Periods up to 10⁷ sent to gcd checks | Still surviving |
|---:|---:|---:|---:|
|21,181|3,864|2,856|0|
|22,699|72|165,149|0|
|24,737|909,624|16|0|
|55,459|180|55,560|0|
|67,607|495,040|20|0|

At k=22,699, stopping at exponent 150 would leave 2,526 periods. Exponent 190 is enough to finish the census; in the run through 500 only 46, 118 and 190 are ever the first rejecting gcd in the adaptive order for this k. The cutoff 10⁷ bounds a possible certificate's period, **not** how far the search for prime terms has already tested.

## Replay (Node.js)

The trial divisions use exactly represented integers: the largest factored integer is below 2⁵², and the prime table runs through the square root of the largest form, also enough for factoring any p−1 used in an order test. LCM and modular powers use BigInt. The second stage tests the exact necessary gcd condition.

```js
function audit(ks,H,L,keep=false){
const max=Math.ceil(Math.sqrt(Math.max(...ks)*2**H+1));
const comp=new Uint8Array(max+1), ps=[];
for(let j=2;j<=max;j++)if(!comp[j]){
 ps.push(j);if(j*j<=max)for(let k=j*j;k<=max;k+=j)comp[k]=1;
}
function factors(x){const out=[];for(const p of ps){if(p*p>x)break;if(x%p===0){out.push(p);while(x%p===0)x/=p;}}if(x>1)out.push(x);return out;}
function pow(a,e,m){a=BigInt(a);e=BigInt(e);m=BigInt(m);let s=1n;while(e){if(e&1n)s=s*a%m;a=a*a%m;e>>=1n;}return s;}
function order(p){let g=p-1;for(const f of factors(p-1))while(g%f===0&&pow(2,g/f,p)===1n)g/=f;return BigInt(g);}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
return ks.map(k=>{
 let S=[1n], sizes=[], rows=[];
 for(let h=0;h<=H;h++){
  const p=factors(k*2**h+1), ds=p.map(order);
  if(h>0&&p.length===1&&p[0]===k*2**h+1)throw Error('prime: '+k+','+h);
  const G=[...new Set(S.flatMap(s=>ds.map(d=>s/gcd(s,d)*d)).filter(x=>x<=L))].sort((a,b)=>a<b?-1:a>b?1:0);S=[];
  for(const x of G)if(!S.some(y=>x%y===0n))S.push(x);
  sizes.push([h,S.length,S[0]?.toString()]);
  if(keep)rows.push(p.map((p,i)=>[p,ds[i].toString()]));
  if(!S.length)break;
 }
 return {k,sizes,rows,mins:S.map(String)};
});
}
function check(ks,first,last,cap){
 const base=audit(ks,first,BigInt(cap),true);
 return base.map(o=>{
  const T=new Uint8Array(cap+1);
  for(const n of o.mins.map(Number))for(let j=n;j<=cap;j+=n)T[j]=1;
  const forms=Array.from({length:last-first},(_,i)=>(BigInt(o.k)<<BigInt(i+first+1))+1n);
  const idx=Array.from({length:forms.length},(_,i)=>i);
  function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
  function pow(e,m){let a=2n,s=1n;while(e){if(e%2)s=s*a%m;a=a*a%m;e=Math.floor(e/2);}return s;}
  const open=[], hist={};let tested=0;
  for(let n=1;n<=cap;n++)if(T[n]){
   tested++;let pos=-1;
   for(let i=0;i<idx.length;i++)if(gcd(forms[idx[i]],pow(n,forms[idx[i]])-1n)===1n){pos=i;break;}
   if(pos===-1){open.push(n);continue;}
   const x=idx[pos];idx.splice(pos,1);idx.unshift(x);
   const e=x+first+1;hist[e]=(hist[e]||0)+1;
  }
  return {k:o.k,minS:o.mins[0],tested,open:open.slice(0,20),numOpen:open.length,hist};
 });
}

const rows=check([21181,22699,24737,55459,67607],35,500,10000000);
const expected=[2856,165149,16,55560,20];
for(let i=0;i<rows.length;i++)
 if(rows[i].tested!==expected[i]||rows[i].numOpen!==0)throw Error('census');
for(let n=0,a=1n;n<36;n++,a*=2n)
 if(![3n,5n,7n,13n,19n,37n,73n].some(p=>(78557n*a+1n)%p===0n))
  throw Error('Selfridge cover');
console.log(rows);
```

## Stronger signed-input extension

The [concurrent signed certificates](https://github.com/eliottcassidy2000/math/blob/2ee8db5170d084cfca1331b311eed027f2cc505d/research/littlewood_sierpinski_signed_cover_period_obstructions_20261213.md) give much larger initial constraints. A negative index −j is tested by factoring k+2^j, because k·2^(−j)+1 is congruent to (k+2^j) by multiplication by a power of two modulo any odd covering prime. Use the exact 2-orders from that replay, then interleave these OR-lists with the early positive forms. The same gcd stage can now exclude **all periods up through 10,000 times each signed lower bound**, inclusive:

| k | Periods at or below this bound all excluded | Distinct periods checked after the LCM filter |
|---:|---:|---:|
|21,181|4,968,918,023,427,481,200,000|11,229|
|22,699|120,836,811,600,000|11,988|
|24,737|147,631,975,200,000|20,259|
|55,459|8,197,498,930,231,800,000|16,704|
|67,607|14,851,200,000|11,116|

This is still a period barrier, not evidence of an actual cover above the bound. The search does not loop over all integers up to the bound: it merges the ascending multiple sequences of the surviving LCMs. For 21,181 every period left over after those constraints is rejected by the term at exponent 68; for 24,737 the analogous exponent is 103.

### Replay extension

Append this to the first block. The compact input lists are the order lists from the linked signed replay (including its independent prime-count rows as extra constraints). For independent reconstruction, run that replay and output `data.slice(0,5).map(([k,lo,J,C,F])=>({k,lo:String(lo),s:Object.entries(F).map(([j,ps])=>[+j,[...new Set(ps)].map(p=>String(order(p)))])}))` using JSON.stringify.

```js
const signed = [{"k":21181,"lo":"496891802342748120","s":[[12,["3","940","2634"]],[20,["1932","53468"]],[28,["12","211030","345419"]],[32,["8","11","601","32251760"]],[38,["4","1164437789396172"]],[44,["11","88","262476","4107892"]],[47,["2","36","12917507","129937523"]],[-52,["1219315","230846796"]],[-40,["8","162","96","12612"]],[-28,["268456636"]],[-4,["10","20","23"]]]},{"k":22699,"lo":"12083681160","s":[[10,["8","11","29723"]],[22,["18","23","215","61948"]],[28,["4","6796","17931508"]],[30,["12","172","798","7716"]],[38,["3","36","3538","72209025"]],[39,["2","428","11110","683670"]],[46,["10","29","1212","5506","3164","14740"]],[-62,["8","58","2895","396986042255"]],[-50,["18","7407236229377"]],[-26,["67131562"]],[-2,["9","155"]]]},{"k":24737,"lo":"14763197520","s":[[7,["906","3490"]],[15,["3","5","1867700"]],[31,["251","6344","4161515"]],[41,["4","23","23147760967059"]],[43,["8","1583","824178","4903636"]],[46,["2","114923","420741629751"]],[47,["12","267801788418903748"]],[-41,["10","37","2063","72406"]],[-17,["77904"]]]},{"k":55459,"lo":"819749893023180","s":[[10,["180","210","743"]],[18,["12","99","216143"]],[22,["10","708","575","3239"]],[34,["36","5150153324732"]],[38,["3","1088889560086235"]],[40,["4","23840","27274","781492"]],[45,["2","28","21835018","514107"]],[46,["23","6492","26111","20408746"]],[-62,["178","37","57765939554919"]],[-50,["63849","2204219530"]],[-26,["14","262","744"]],[-14,["71842"]]]},{"k":67607,"lo":"1485120","s":[[3,["5","9","119"]],[11,["18","28","41881"]],[27,["99008","381872"]],[35,["10","3688","9543046482"]],[41,["4","3241","21522","35519436"]],[46,["2","466","649380","249009028"]],[-53,["12","460","221700","1355842"]],[-37,["5","2216758404"]],[-29,["12","11","106","1290"]],[-21,["36","20","1426"]],[-13,["76","30"]],[-9,["8","2003"]]]}];

function combine(base,multiple){
const P=audit(base.map(o=>o.k),35,10n**35n,true);
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function pw(e,m){let a=2n,s=1n;for(;e;e>>=1n,a=a*a%m)if(e&1n)s=s*a%m;return s;}
return base.map((o,index)=>{
 const R=[...o.s,...P[index].rows.map((row,n)=>[n,row.map(x=>x[1])])];
 let S=[1n];
 const lim=BigInt(o.lo)*BigInt(multiple);
 for(const [,ds] of R){
  const G=[...new Set(S.flatMap(s=>ds.map(x=>{const d=BigInt(x);return s/gcd(s,d)*d;})).filter(x=>x<=lim))].sort((a,b)=>a<b?-1:a>b?1:0);S=[];
  for(const x of G)if(!S.some(y=>x%y===0n))S.push(x);
 }
 const forms=Array.from({length:190},(_,i)=>(BigInt(o.k)<<BigInt(i+36))+1n), ids=Array.from({length:forms.length},(_,i)=>i);
 const cur=S.slice();let tested=0,g0=S[0],first=null, hist={};
 while(true){
  let i=-1;
  for(let j=0;j<cur.length;j++)if(cur[j]<=lim&&(i<0||cur[j]<cur[i]))i=j;
  if(i<0)break;
  const x=cur[i];
  for(let j=i;j<cur.length;j++)if(cur[j]===x) cur[j]+=S[j];
  tested++;let z=-1;
  for(let j=0;j<ids.length;j++)if(gcd(pw(x,forms[ids[j]])-1n,forms[ids[j]])===1n){z=j;break;}
  if(z<0){first=x;break;}
  const e=ids[z];hist[e+36]=(hist[e+36]||0)+1;ids.splice(z,1);ids.unshift(e);
 }
 return {k:o.k,g0:g0?.toString(),lim:lim.toString(),first:first?.toString(),tested,hist};
});
}

const upgraded=combine(signed,10000);
const total=[11229,11988,20259,16704,11116];
for(let i=0;i<upgraded.length;i++)
 if(upgraded[i].first!==undefined||upgraded[i].tested!==total[i])
  throw Error('upgraded census');
console.log(upgraded);
```
