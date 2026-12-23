# Pass 162/223 — exact seven-moment square-trace failure ladder

Manifest 000147 title only. Independent continuation of [count-augmented cutoff](https://github.com/eliottcassidy2000/math/commit/d571c01753477b9fbda5074eaf9c165ab0c42761). Recording N, tr(M²), and the first m power moments of degrees (including the zeroth, count), gives exact first collision widths:
```
m=0    8031
m=1   10065
m=2   10905
m=3   11765
m=4   12711
m=5   15511
m=6   15811
m=7   15871
```
For m=0 use actual trace valuation matrix as proved in pass160. For m>=1 count converts the trace to the product of C(d)=d³−10d²+17d−20, and the first m moments are linear rows. The new result is m=2,...,7. The finite cutoff jumps are irregular but exact; no extension beyond this range is asserted.

## Two independent certificates
Sparse integer elimination on base columns (v_p(d),v_p(|C(d)|)) through d15870 discovers the first eight dependencies at degrees
[8030,10064,10904,11764,12710,15510,15810,15870].
Each relation has nonzero coefficient on its newest column, so these relations are a basis for the rational base kernel at each prefix. Their supports are [85,94,92,85,85,96,83,103]. Their first eight power-moment vectors are
[["-577423","838164236","4184881022016","15510337604590256","37491017382057155328","-96512853934183188721984","-2578971817434660451579782144","-28929966739285990506216346580224"],["-2255359","4763581836","20458065304800","39160207810336560","-339752836219561827456","-6371855044454637242704704","-74584972585778699459066841600","-774876507642775263632985875631360"],["2373593","-4257709716","-12360546868608","22629570267259248","812223645276103528704","10487425197492661086181824","115773587596009968075552893952","1227409115258398982707411719767808"],["-349181","428446980","1825089955536","7096597771179312","29001685256354215104","175401676835653834918080","1915203574494872527736399616","26767234695417726323538285288192"],["-114631","628611932","1875669177152","-13536195268983184","-357240029239296451840","-5474348182165692396486208","-74524517374673734020656524288","-974863863784699332779925184125184"],["180473","-252598740","-759595111488","4209570964670736","123466131364542972288","2055507481220192946776640","31564723552482791574739287552","480596306763275621848972335380736"],["-1680625","2831169900","5461309713360","-136690860433354512","-3147893849282615087040","-53929275973940162174544960","-869577904203361515516035239680","-13813188808824357065679849018024192"],["713963","39284700","6449365015344","57420041410844016","-167590519054849116480","-16110296499106536387078720","-404325602431460902394015145216","-8042999018853160507013460931954944"]].
The leading m×m determinants of these vectors (first m relations, moment rows j=0,...,m−1) are nonzero; residues mod1000003 are
[422580,365739,322743,373453,251401,509291,549700].
Since before the next dependent column there are at most m relations, the moment rows kill all of them. At the next dependent column the kernel has dimension m+1, so at least one rational direction survives. Clear denominators and double if necessary to match the absolute trace's real sign, then split positive and negative entries to obtain two actual profiles. This proves first failure, not only a lower bound. All eight computed relation vectors were independently verified to give zero valuation blocks over Z. As a separate rank check, modular elimination on each moment-augmented matrix directly found its first dependency at the listed degree, with prior ranks 4013,5030,5450,5880,6353,7753,7903,7933 (the m=0 modular crosscheck here used the uncorrected cubic matrix; actual trace m=0 was already independently certified by pass160).

## Exact replay for the whole ladder
A single sparse exact run suffices rather than rerunning the full matrix for each moment count. The following compact source emits the base degree and all moment vectors. Factoring uses safe integer cubic values; elimination uses BigInt without numerical rank tolerance.
```js
const lim=15870,C=d=>d**3-10*d*d+17*d-20,top=Math.ceil(Math.sqrt(lim**3));let sieve=new Uint8Array(top+1),pr=[];for(let p=2;p<=top;p++)if(!sieve[p]){pr.push(p);if(p*p<=top)for(let j=p*p;j<=top;j+=p)sieve[j]=1}
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a};
function fac(n){let f=new Map();n=Math.abs(n);for(let p of pr){if(p*p>n)break;let e=0;while(n%p===0){n/=p;e++}if(e)f.set(p,BigInt(e))}if(n>1)f.set(n,1n);return f}
function add(a,b,v,z){let c=new Map();for(let [k,x] of a)c.set(k,x*v);for(let [k,x] of b)c.set(k,(c.get(k)||0n)-x*z);for(let [k,x] of c)if(!x)c.delete(k);return c}
let basis=new Map(),F=[];for(let d=4;d<=lim;d+=2){let v=new Map([...fac(d)].map(([p,x])=>[2*p,x]));for(let [p,x] of fac(C(d)))v.set(2*p+1,x);let a=new Map([[d,1n]]);
while(v.size){let k=Math.max(...v.keys()),b=basis.get(k);if(!b){basis.set(k,{v,a});break}let z=v.get(k),w=b.v.get(k);v=add(v,b.v,w,z);a=add(a,b.a,w,z);let div=[...v.values(),...a.values()].reduce(gcd,0n);if(div>1n){v=new Map([...v].map(([k,x])=>[k,x/div]));a=new Map([...a].map(([k,x])=>[k,x/div]))}}
if(!v.size)F.push({d,rel:a,moments:Array.from({length:8},(_,j)=>[...a].reduce((s,[d,x])=>s+BigInt(d)**BigInt(j)*x,0n))});}
function det(M){M=M.map(r=>r.slice());let sign=1n,prev=1n,n=M.length;for(let k=0;k<n-1;k++){let i=k;while(i<n&&!M[i][k])i++;if(i===n)return 0n;if(i!==k){[M[i],M[k]]=[M[k],M[i]];sign=-sign}let p=M[k][k];for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)M[i][j]=(p*M[i][j]-M[i][k]*M[k][j])/prev;prev=p;for(let i=k+1;i<n;i++)M[i][k]=0n}return sign*M[n-1][n-1]}
if(String(F.map(x=>x.d))!=="8030,10064,10904,11764,12710,15510,15810,15870")throw Error("base cutoff");
for(let m=1;m<=7;m++){let D=det(Array.from({length:m},(_,j)=>F.slice(0,m).map(x=>x.moments[j])));if(D===0n)throw Error("moment rank");}
```

Archive roots [Cantor high-moment excursion ladder](https://github.com/eliottcassidy2000/math/commit/8533b13f6c20902f2ab7d1b7bcdbdfb05bcc2bad), [power ladders from symmetric moment seeds](https://github.com/eliottcassidy2000/math/commit/2fa9d111424e754f3ba36a81ea206695a49f51a8), [Vandermonde cluster plateau](https://github.com/eliottcassidy2000/math/commit/3509e152ca1489af9ab8185606faa64c9d58f561). Instead of separately solving seven moment banks, the base dependence ladder is transported to them all through a finite exact moment matrix. This is the same information-preserving perspective as Shannon's reuse of coarse reads, but our new boundary values are specific to the Ducci arithmetic tensor family.

Next derive the third trace polynomial and test it on the entire established kernel, then seek general sufficient conditions based on private prime ownership.
