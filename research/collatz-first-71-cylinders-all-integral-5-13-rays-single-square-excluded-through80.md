# Every integral 5/13 ray excludes a single square rival through inverse length 80 on the first two cylinders

The [through-80 exclusion on one named ray](https://github.com/eliottcassidy2000/math/blob/221a23e89d48647e014239f14080577464347299/research/collatz-71-cylinders-first-square-rival-address-and-responsive-root.md) extends to **all integral 5/13 double-chord rays** on the two length-71 ternary cylinders. This is an all-word exclusion at either landing, not just descendants of the displayed words. It does not require the deeper dyadic corridor and it does not exclude ordinary rivals.

Of the sixteen signed norm representatives, exactly four survive the low dyadic and full ternary marks on each cylinder. Each surviving representative has sixteen phase classes in the CRT period. The old orbit-free screen leaves 23 and 24 words on the two cylinders. For every one of those 47 words on every surviving orbit, an additional marked prime makes its endpoint a nonsquare throughout the relevant orbit phases. The four primes **13, 17, 29, 73** suffice. Among the single-prime tests used here (primes from 7 through 997 except 223), four is the minimum bank size, and the earliest last prime at that size is 73. With no size constraint the earliest last prime is **53**, where six primes **7, 13, 19, 29, 41, 53** suffice.

## Keeping both seed marks before reading the endpoint

Use the [signed continued-fraction classification](https://github.com/eliottcassidy2000/math/blob/23ba58b62f0c1c1f03eeb52ea952bdc3a5bbf2e8/research/fermat-collatz-first-thirteen-double-square-compatibility-graph.md). The primitive root class determines the orbit up to a norm-one unit; changing the overall sign does not change the seed. Here \(X=27875q\), \(Y=80b\), and \(x=(32q^2-85)/113\). At 2 it is enough to retain \(X\bmod2^8\) to test \(x\bmod2^{13}\), along with \(Y=0\bmod16\). At 3 lift the exact seed-congruence condition through \(3^{42}\). At every precision the previous unit order is multiplied only by the order of its remaining lift. The two phase lists are then intersected using generalized CRT, so an exponent must satisfy both in the same integral orbit.

For each further prime, start the orbit from each allowed phase, then run the CRT stride until it returns. This preserves correlations between the two local seed marks even when the phase is not stationary at the new prime. At 113 use the landing-13 root to read the seed. Tests at other odd denominator primes are not needed. There is no assumption that independent roots of the individual square equations lift jointly.

## Exact replay

To regenerate the word list instead of using the literal table, use the [original through-80 screen](https://github.com/eliottcassidy2000/math/blob/221a23e89d48647e014239f14080577464347299/research/collatz-71-cylinders-first-square-rival-address-and-responsive-root.md) exactly as written on each of its two cylinders, keeping the rows with a null final field. The code below checks the entire second-stage orbit certificate and the bank optima. The rows have the format landing, reverse length, inverse word, three affine coefficients, old veto. The reported optimum is for the allowed one-prime-per-word/orbit certificates; a new kind of read might change that budget.

```js
const REPORT=[[[5,78,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOEOEOOOOOOOOOOEOOOOEO","9444732965739290427392","-42297713390000047941661","26588814358957503287787",null],[5,78,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOEOEOOOOOOOOOOOOEOOEO","9444732965739290427392","-51051232520521036678381","26588814358957503287787",null],[5,79,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOEEEOOOOOOOOOOOEOOOOEO","18889465931478580854784","-33277920877320799414301","26588814358957503287787",null],[5,79,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOEEEOOOOOOOOOOOOOOEOEO","18889465931478580854784","-49909607225310678014069","26588814358957503287787",null],[5,79,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOEEEOOOOOOOOOOOOOOOOEO","18889465931478580854784","-114904486769429019384215","79766443076872509863361",null],[5,79,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOEOEOOOOOOOOOOEEOOOOEO","18889465931478580854784","-47283551486154381393053","26588814358957503287787",null],[5,79,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOEOEOOOOOOOOOOEOOEOOEO","18889465931478580854784","-56037070616675370129773","26588814358957503287787",null],[5,79,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOEOEOOOOOOOOOOOOEEOOEO","18889465931478580854784","-73544108877717347603213","26588814358957503287787",null],[5,79,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOEOEOOOOOOOOOOOOOEOOEO","18889465931478580854784","-162173490074242358562503","79766443076872509863361",null],[5,80,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOEEEOOOOOOOOOOOEOOOOOEO","37778931862957161709568","-110870532352904104308247","79766443076872509863361",null],[5,80,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOEEEOOOOOOOOOOOOEOOOOEO","37778931862957161709568","-117873347657320895297623","79766443076872509863361",null],[5,80,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOEEEOOOOOOOOOOOOOEOOOEO","37778931862957161709568","-128377570613946081781687","79766443076872509863361",null],[5,80,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOEEEOOOOOOOOOOOOOOEOOEO","37778931862957161709568","-144133905048883861507783","79766443076872509863361",null],[5,80,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOEEEOOOOOOOOOOOOOOOEOEO","37778931862957161709568","-167768406701290531096927","79766443076872509863361",null],[5,80,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOEEEOOOOOOOOOOOOOOOOOEO","37778931862957161709568","-362753045333645555207365","239299329230617529590083",null],[5,80,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOEOEOOOOOOOOOEEOOOOOOEO","37778931862957161709568","-124876162961737686286999","79766443076872509863361",null],[5,80,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOEOEOOOOOOOOOOEOOOEOOEO","37778931862957161709568","-172145166266551025465287","79766443076872509863361",null],[5,80,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOEOEOOOOOOOOOOEOOOOOOEO","37778931862957161709568","-390764306551312719164869","239299329230617529590083",null],[5,80,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOEOEOOOOOOOOOOOEOOEOOEO","37778931862957161709568","-186150796875384607444039","79766443076872509863361",null],[5,80,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOEOEOOOOOOOOOOOEOOOOOEO","37778931862957161709568","-404769937160146301143621","239299329230617529590083",null],[5,80,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOEOEOOOOOOOOOOOOEOOEOEO","37778931862957161709568","-230793744441041650001311","79766443076872509863361",null],[5,80,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOEOEOOOOOOOOOOOOOEEOOEO","37778931862957161709568","-238671911658510539864359","79766443076872509863361",null],[5,80,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOEOEOOOOOOOOOOOOOOOEOEO","37778931862957161709568","-575463560205305581509661","239299329230617529590083",null]],[[5,73,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOOOEOOEOOOOOOOEO","295147905179352825856","-295902561189381223373","328256967394537077627",null],[5,74,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOOOEOOEOOOOOOOOEO","590295810358705651712","-1138900068036324242791","984770902183611232881",null],[5,76,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOOOEOEEOOOOOOOOOOEO","2361183241434822606848","-2914315435172611583029","2954312706550833698643",null],[5,76,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOOOEOOEOOOOOOOEOOEO","2361183241434822606848","-4665019261276809330373","2954312706550833698643",null],[5,77,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOOOEOOEOOOOOOOOOEOEO","4722366482869645213696","-18630652598732169193511","8862938119652501095929",null],[5,78,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOOOEOEEOOOOOOOOOOOOEO","9444732965739290427392","-36276534295280727154141","26588814358957503287787",null],[5,78,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOOOEOOEOOOOOOOEOOOOEO","9444732965739290427392","-43279349599697518143517","26588814358957503287787",null],[5,78,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOOOEOOEOOOOOOOOEOOOEO","9444732965739290427392","-46780757251905913638205","26588814358957503287787",null],[5,78,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOOOEOOEOOOOOOOOOOOOEO","9444732965739290427392","-124905915491805738113431","79766443076872509863361",null],[5,79,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOOOEOOEOOOOOOOEOOOOOEO","18889465931478580854784","-130873389797657541766679","79766443076872509863361",null],[5,79,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOOOEOOEOOOOOOOOEEOOOEO","18889465931478580854784","-59751046862174508280829","26588814358957503287787",null],[5,79,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOOOEOOEOOOOOOOOOEOOOEO","18889465931478580854784","-148380428058699519240119","79766443076872509863361",null],[5,79,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOOOEOOEOOOOOOOOOOOEOEO","18889465931478580854784","-187771264146043968555359","79766443076872509863361",null],[5,79,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOOOEOOEOOOOOOOOOOOOOEO","18889465931478580854784","-382755902778398992665797","239299329230617529590083",null],[5,80,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOOOEOEEOOOOOOOOEOOOOOEO","37778931862957161709568","-114797077191693985115671","79766443076872509863361",null],[5,80,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOOOEOOEOOOOOOEEOOOOOOEO","37778931862957161709568","-128802707800527567094423","79766443076872509863361",null],[5,80,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOOOEOOEOOOOOOOEOEOOOOEO","37778931862957161709568","-149811153713777940062551","79766443076872509863361",null],[5,80,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOOOEOOEOOOOOOOOEOEOOOEO","37778931862957161709568","-174321007279236708525367","79766443076872509863361",null],[5,80,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOOOEOOEOOOOOOOOEOOOEOEO","37778931862957161709568","-213711843366581157840607","79766443076872509863361",null],[5,80,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOOOEOOEOOOOOOOOOOEOOOEO","37778931862957161709568","-461217596782062114371365","239299329230617529590083",null],[5,80,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOOOEOOEOOOOOOOOOOOEEOEO","37778931862957161709568","-313501961454520429439215","79766443076872509863361",null],[5,80,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOOOEOOEOOOOOOOOOOOEOOEO","37778931862957161709568","-508486600086875453549653","239299329230617529590083",null],[5,80,"EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOEEOOEEOOEOOOOOOOEOOOOOOEOOEOOOOOOOOOOOOEOEO","37778931862957161709568","-579390105044095462317085","239299329230617529590083",null],[13,80,"EEEEOEEEOOOOEOEEOEEOOEOOOOEOEEEEOOOOOEOEOEOEOOOOOOOOOOOOOEOOOOOEOEOOOOOEOOOOOOEO","147573952589676412928","-1515688644738595101799","984770902183611232881",null]]];


const rows=[
["5,10",3211n,3616n,-4773n],["5,12",10657n,14464n,-18831n],["5,13",27875n,28928n,-81837n],["10,12",10657n,12844n,-2655n],
["10,13",27875n,25688n,-35877n],["12,13",27875n,21314n,-24006n],["5,8",985n,904n,-1215n],["8,10",3211n,3940n,-885n]];
const mod=(x,m)=>(x%m+m)%m;
function floor(a,b){if(b<0n)return floor(-a,-b);return (a-mod(a,b))/b;}
function factor(n){let out=[];for(let p=2n;p*p<=n;p++)if(n%p===0n){let e=0;while(n%p===0n){n/=p;e++;}out.push([p,e]);}if(n>1n)out.push([n,1]);return out;}
function crt(x,m,y,p){let j=0n;while(mod(x+m*j,p)!==y)j++;return x+m*j;}
function roots(D,N){let roots=[0n],M=1n;for(const [p,e] of factor(N)){const l=[];const q=p**BigInt(e);for(let z=0n;z<q;z++)if(mod(z*z-D,q)===0n)l.push(z);roots=roots.flatMap(x=>l.map(y=>crt(x,M,y,q)));M*=q;}return roots;}
function cf(D,N,z){
 const S=BigInt(Math.floor(Math.sqrt(Number(D))));if(S*S>=D||(S+1n)**2n<=D)throw Error("sqrt");
 let P=-z,Q=N,h=1n,k=0n,H=0n,K=1n,i=0,seen=new Map,hits=[],small=N;
 for(;;){let key=[P,Q,i%2].join();if(seen.has(key))return {z,pre:seen.get(key),period:i-seen.get(key),hits,small};
 seen.set(key,i);
 let q=floor(P+S+(Q<0n?1n:0n),Q);
 [h,H]=[q*h+H,h];[k,K]=[q*k+K,k];
 P=q*Q-P;Q=(D-P*P)/Q;
 const x=N*h+z*k,y=k,norm=x*x-D*y*y;
 if(norm!==(i%2?1n:-1n)*N*Q)throw Error("identity");
 if(norm===-N)hits.push([i,x,y]);
 const size=Q<0n?-Q:Q;if(size<small)small=size;
 i++;
 if(i>10000)throw Error("cycle");
 }}
function analyze([name,a,b,c]){
 const K=factor(a*b).reduce((s,[p,e])=>s*p**BigInt(Math.floor(e/2)),1n),D=a*b/K**2n,N=-a*c;
 let ds=[1n];for(const [p,e] of factor(N))ds=ds.flatMap(d=>Array.from({length:1+Math.floor(e/2)},(_,k)=>d*p**BigInt(k)));
 const tab=ds.map(d=>({d,states:roots(D,N/(d*d)).map(z=>cf(D,N/(d*d),z))}));
 return {name,a,b,c,K,D,N,tab,Xzero:N%D===0n};
}

const gcd=(a,b)=>{for(;b;)[a,b]=[b,a%b];return a<0n?-a:a;};
function unit(D){const S=BigInt(Math.floor(Math.sqrt(Number(D))));let P=0n,Q=1n,h=1n,H=0n,k=0n,K=1n;for(let i=0;i<10000;i++){let q=(P+S)/Q;
[h,H]=[q*h+H,h];[k,K]=[q*k+K,k];
if(h*h-D*k*k===1n)return [h,k];
P=q*Q-P;Q=(D-P*P)/Q;}throw Error("unit");}
function mul([a,b],[c,e],D,m){return [mod(a*c+D*b*e,m),mod(a*e+b*c,m)];}
function pow(u,k,D,m){let a=[1n,0n];for(;k;k>>=1n,u=mul(u,u,D,m))if(k&1n)a=mul(a,u,D,m);return a;}

const census=rows.map(analyze);

const t=census.find(o=>o.name==="5,13"),D=t.D,U=unit(D),R=t.tab.flatMap(({d,states})=>states.filter(s=>s.hits.length).map(s=>s.hits[0].slice(1).map(x=>x*d)));
if(R.length!==16)throw Error("orbits");
function inv(a,m){let p=m,x=1n,y=0n;a=mod(a,m);while(m){let q=a/m;[a,m]=[m,a%m];[x,y]=[y,x-q*y];}if(a!==1n)throw Error("nonunit");return mod(x,p);}
const x0=1019n+512n*3n**14n*12n,S=8192n*3n**14n;
function gate(v,p,k,x){
 let h=1n,keep=[0n],m=1n;for(let i=1;i<=k;i++){m*=p;
  const g=pow(U,h,D,m);let f=1n,a=g;while(a.join()!=="1,0"){a=mul(a,g,D,m);f++;if(f>8n)throw Error("order");}
  const T=[],w=inv(27875n,m);
  for(const j of keep){let a=mul(v,pow(U,j,D,m),D,m);for(let b=0n;b<f;b++,a=mul(a,g,D,m)){
   const q=mod(a[0]*w,m);
   const ok=p===2n?(q*q-(85n+113n*x)/32n)%m===0n&&a[1]%(m>16n?16n:m)===0n:(32n*q*q-85n-113n*x)%m===0n;
   if(ok)T.push(j+h*b);
  }}
  h*=f;keep=T;if(!keep.length)break;
 }return [h,keep];
}
function crt2(x,m,y,n){const d=gcd(m,n);if((y-x)%d)return null;const q=n/d;return q===1n?x:x+m*mod((y-x)/d*inv(m/d,q),q);}
function bmark(v,i){
 const r=[693064755647n,7208444259323n][i],x=x0+S*r;
 const [h,A]=gate(v,2n,8,x),[k,B]=gate(v,3n,42,x),g=gcd(h,k);
 const K=[...new Set(A.flatMap(a=>B.map(b=>crt2(a,h,b,k)).filter(x=>x!==null)))];
 return {v,H:h*k/g,K};
}
function residues({v,H,K},p){
 let res=new Set;const F=pow(U,H,D,p);
 const end=p===113n?(a,b)=>mod((8192n*(b*inv(80n,p))**2n-44143n)*inv(27875n,p),p):(a,b)=>mod((32n*(a*inv(27875n,p))**2n-85n)*inv(113n,p),p);
 for(const k of K){const s=mul(v,pow(U,k,D,p),D,p);let a=s;
  do{res.add(Number(end(...a)));a=mul(a,F,D,p);}while(a.join()!==s.join());
 }
 return [...res].sort((a,b)=>a-b);
}
const pps=Array.from({length:1000},(_,i)=>i+1).filter(x=>x>=7&&x!==223&&Array.from({length:Math.floor(Math.sqrt(x))-1},(_,j)=>j+2).every(j=>x%j)).map(BigInt);
function tests(report){
 return report.map((rows,i)=>{
 const marks=R.map((v,j)=>[bmark(v,i),j]).filter(([x])=>x.K.length);
 const book=marks.map(([p,j])=>[j,pps.map(q=>[q,residues(p,q)])]);
 return rows.map(([j,L,w,sa,sb,sd])=>[j,L,w,sa,sb,sd,book.map(([k,p])=>[k,p.filter(([q,z])=>{
 const A=BigInt(sa),B=BigInt(sb),C=BigInt(sd);if(C%q===0n)return false;
 return z.every(x=>{const n=mod((A*BigInt(x)+B)*inv(C,q),q);return n!==0n&&pow([n,0n],(q-1n)/2n,D,q)[0]===q-1n});
 }).map(o=>Number(o[0]))])]);
 });
}
const OUT=tests(REPORT);
if(OUT.map(x=>x.length).join()!=="23,24")throw Error("words");
const A=OUT.flatMap(r=>r.flatMap(x=>x[6].map(([i,p])=>p)));
if(A.length!==188)throw Error("word/orbit rows");
function opt(A,k,cap,max){
 const V=[...new Set(A.flat())].filter(d=>d<=cap).sort((a,b)=>a-b);
 const rows=A.map(a=>a.filter(d=>d<=cap));
 const stk=[], used=new Set();
 function go(){
  let pick=null,s=Infinity;
  for(const row of rows){const left=row.filter(x=>!used.has(x)),need=k-row.length+left.length;if(need<=0)continue;
   if(need>left.length||need>max-stk.length)return null;
   const score=left.length-need;
   if(score<s){s=score;pick=left;}
  }
  if(!pick)return stk.slice();
  for(const d of pick){used.add(d);stk.push(d);const q=go();stk.pop();used.delete(d);if(q)return q;}
  return null;
 }return go();
}
function report(A,k){
 let small=Math.max(...A.map(x=>x[k-1]??Infinity));
 let best=[];
 for(const cap of [small,Infinity]){
   for(let m=k;m<=20;m++){const b=opt(A,k,cap,m);if(b){best.push([cap,m,b.sort((x,y)=>x-y)]);break;}}
 }return best;
}
if(Math.max(...A.map(s=>s[0]))!==53||!opt(A,1,53,6)||opt(A,1,53,5)||!opt(A,1,73,4)||opt(A,1,72,4)||opt(A,1,Infinity,3))throw Error("bank frontier");
```
