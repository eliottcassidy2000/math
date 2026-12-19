# Actual-prime octal upgrade lock and a redundant twelfth phase

In the [width-seven capped fixed-bank model](./gilbreath-wrong-sign-upgrade-penalty-actual-primes.md), with one wrong comparison sign and trusted top parity, change the half-span modulus:

* Mod 8: optimal fixed second-bit banks at distances 1, 2, 3 have sizes 4, 7, 10; there are 5, 6, 27 optima. There is exactly one optimal inclusion 4→7 (row-major masks 8409216 ⊂ 8409505). No ten-cell bank at distance three contains it. Mask 8417779 is an eleven-cell extension. All 39 inclusion-minimal disagreement masks have actual consecutive-prime witnesses.
* Mod 12: every feasible bank agrees with exact half-span at every distance. The compatible half-span differences are 0, 2, 4, 6, 8, 10, 12, so mod 7 already equals exact. Mod 12 introduces just one extra disagreement mask, 4015735, which contains 4015732 and is redundant.

An unlike pair sharing the trusted data can share a reported direction log exactly when its logs are at distance at most two. A fixed bank must intersect each corresponding disagreement mask in at least the desired read distance; supersets of a witnessed mask add nothing. The replay enumerates all compatible pairs, checks the antichain on actual starts by trial division, and exhausts minimum read sets. This is a translated capped-cone result, not a claim about the prime-2 wall.

```js
function obs(row){
 let p=0,z=0,s=[],i=0,d=0,hit=-1;
 while(row.length){if(d&&hit<0&&row[0]>1)hit=d; for(const x of row){p|=(x&1)<<i;z|=((x>>1)&1)<<i++;} const a=row.slice(1).map((v,i)=>v-row[i]);s.push(...a.map(Math.sign));row=a.map(Math.abs);d++;}
 return {p,z,s,hit};}
const groups=new Map(),seen=new Set();
function go(x,w,k){if(w.length===7){let key=w.join('');if(seen.has(key))return;seen.add(key);let v={key,...obs(w)};if(!groups.has(v.p))groups.set(v.p,[]);groups.get(v.p).push(v);return;}
for(let h=1;h<=7;h++){let j=k+(h>4),y=x+2*h;if(j<=2&&y%3&&y%5&&y%7)go(y,[...w,h],j);}}
for(let x=1;x<105;x++)if(x%3&&x%5&&x%7)go(x,[],0);
function pc(x){let n=0;while(x){x&=x-1;n++;}return n;}
let hist={},pairs=[];for(const g of groups.values())for(let j=1;j<g.length;j++)for(let i=0;i<j;i++){let a=g[i],b=g[j];if(a.hit===b.hit)continue;let ds=a.s.flatMap((v,i)=>v===b.s[i]?[]:[i]);if(ds.length>2)continue;let n=pc(a.z^b.z);hist[ds.length+','+n]=(hist[ds.length+','+n]??0)+1;pairs.push({a:a.key,b:b.key,ds,n,mask:a.z^b.z,l:[a.hit,b.hit]});}


const sum=w=>[...w].reduce((n,x)=>n+Number(x),0);
function masks(m){return [...new Set(pairs.filter(x=>(sum(x.a)-sum(x.b))%m===0).map(x=>x.mask))];}
function banks(as,dist){
 let best=28,out=new Set([(1<<28)-1]),seen=new Set();
 function go(M){
   let k=pc(M);if(k>best||seen.has(M))return;seen.add(M);
   let A=0,D=0,C=1e9;for(const a of as){const d=dist-pc(a&M);if(d<=0)continue;
   const b=a&~M,n=pc(b);if(n<d||k+d>best)return;let cc=1;for(let j=0;j<d;j++)cc=cc*(n-j)/(j+1);
   if(cc<C){C=cc;A=b;D=d;}}
   if(!D){if(k<best){best=k;out.clear();}out.add(M);return;}
   function get(a,d,u){if(!d){go(M|u);return;}while(pc(a)>=d){const b=a&-a;a^=b;get(a,d-1,u|b);}}
   get(A,D,0);
 }
 go(0);return {best,all:[...out]};
}



const A=[[194185312,"3345631","3345613",1604081,14950337],[901,"1363533","3343533",35541131,7658621],[4109124,"3363334","3343336",1875947,7689911],[2053704,"3336334","3334336",11697431,1825661],[3838906,"3353435","3151215",2283991,663563],[193,"5643321","3643323",18128791,517571],[4015639,"3453123","1237323",683447,136847351],[387,"3635343","5435343",11396173,16831603],[24835,"1633543","3433543",642197,1255103],[450,"3635343","3435345",11396173,25687217],[4015670,"3231323","3451543",246913,6691457],[6562,"3635343","3435363",11396173,56170223],[4015732,"3237321","3213543",2341,12183631],[214668336,"3432457","3432673",43334177,4889243],[902,"3456433","3636433",961733,933210413],[123247699,"4321357","2121515",39341033,8101777],[220336193,"4543215","6543213",75630791,752251],[32080944,"2345345","2345121",2910199,69463],[172481048,"2124536","2126732",23053,75971257],[172476955,"4326733","2124533",11562623,7170763],[14497,"6335343","4335363",129897619,250673],[124137600,"2333736","6333732",74318077,22601069],[220325260,"6354212","2376212",2915281,16768207],[254,"6534213","6312435",136951,4117259],[214458692,"6732343","2312345",40050707,8654017],[214458738,"2312345","6512123",8654017,1459],[194185233,"3432376","5432132",595247,752263],[194189345,"1234512","3234536",8396777,524047],[194185255,"5432132","3212156",752263,1861],[112269404,"1212313","1234515",11,21557],[112269345,"5432151","3432135",8524699,15849497],[220336176,"3234326","3234542",362347,1043167],[4107409,"6333433","4333633",75401999,423083],[4109114,"2373215","2135435",4046443,132424177],[220272736,"2331654","2331636",165938233,195338383],[3761801,"6334333","4336333",2851829,883170479],[175733084,"4512373","4534531",27464999,3098699],[30720632,"3451231","3453453",183473,91332023],[30720518,"1215432","5435432",121494881,5587489]];
const isPrime=n=>{if(n<2)return false;if(n%2===0)return n===2;for(let i=3;i*i<=n;i+=2)if(n%i===0)return false;return true};
function exact(p,w){if(!isPrime(p))throw p;for(const c of w){const g=+c;for(let d=1;d<2*g;d++)if(isPrime(p+d))throw [p,d];p+=2*g;if(!isPrime(p))throw p;}}

for(const [M,u,v,p,q] of A){
 exact(p,u);exact(q,v);
 const a=obs([...u].map(Number)),b=obs([...v].map(Number));
 if(a.p!==b.p||a.hit===b.hit||a.s.filter((x,i)=>x!==b.s[i]).length>2||(a.z^b.z)!==M||(sum(u)-sum(v))%8!==0)throw [M,p,q];
}
const V=A.map(x=>x[0]);if(V.length!==39||masks(8).some(M=>!V.some(U=>(U&M)===U)))throw "mask coverage";
const B=[1,2,3].map(d=>banks(V,d));
if(B.map(x=>[x.best,x.all.length].join(":")).join()!=="4:5,7:6,10:27")throw B;
const chains=B[0].all.flatMap(a=>B[1].all.filter(b=>(a&b)===a).map(b=>[a,b]));
if(JSON.stringify(chains)!=="[[8409216,8409505]]")throw chains;
if(B[2].all.some(c=>(c&8409505)===8409505))throw "nested at distance three";
if(pc(8417779)!==11||(8417779&8409505)!==8409505||V.some(v=>pc(v&8417779)<3))throw "11-read witness";
if(masks(12).some(v=>!masks(7).some(u=>(v&u)===u))||masks(7).some(u=>!masks(12).includes(u)))throw "mod 12 equivalence";

```
