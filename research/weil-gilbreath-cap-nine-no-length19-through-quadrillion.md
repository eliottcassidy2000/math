# Cap-nine depth-three ceiling is 18 through 10^15

With every participating half-gap at most nine, no run of **19 strictly positive multiples of three** in the third difference row starts at an odd prime at or below 10^15. This reduces the [length-20 ceiling](https://github.com/eliottcassidy2000/math/blob/4157209bad9f561da1b591322e196a4a78dbfb65/research/weil-gilbreath-cap-nine-no-length20-through-quadrillion.md) by one. It does not show that 18 occurs.

The two nonzero second-difference residue lanes stop at 9 and 6 in the [cap-nine wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/c7498d876d22b8edb768f9b46cc3ed1e6b052e29/abstract-concepts/gilbreath-depth-three-positive-cap-nine-wheel-cutoff.md). In lane zero, the 1155-wheel catalog has 658 marked words. Prime 13 rejects 140 and prime 17 rejects 34 more. The 484 survivors also pass 19 and 23; they have 23 selected sites, so larger primes automatically leave some residue. This is a phase test, not actual occurrence. Direct prime enumeration through 20000 covers starts up to 10007 with maximum 4.

Use the [common physical address](https://github.com/eliottcassidy2000/math/blob/419f128a0baa363fe16ac705c08f02d3d6b19b5ce/research/gilbreath-cap-nine-cross-depth-closure-doublet.md) N+2310k and join marked words sharing at least 22 selected addresses. The 53 groups have at most 31 word bits. CRT through 37 leaves **25,711,608** group/phase classes; two stripes at 41 and 43 give **2,575,962,704** marked starts in [10008,10^15]. Prime tests through 3000 leave **78 marked words at 58 distinct starts**. Every mark has a selected composite; the strongest blocker needed is **10891**, at offset 54 for the start 276628503244439:
```
276628503244439 + 54 = 10891 × 25399734023.
```
A word's selected-site witness need not be on its first site. All 78 witnesses below are checked by exact integer arithmetic, including least selected blocker. No skipped-site test is needed.

## Complete replay

```js
const catalog=function(L){
const W=1155,D=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c)),valid=Array.from({length:2*W},(_,i)=>[3,5,7,11].every(p=>i%p)),U=x=>valid[(x+W)%W],G=new Map(),R=new Map();
for(let u=0;u<W;u++)if(U(u))for(let a=1;a<=9;a++)for(let b=1;b<=9;b++)for(let c=1;c<=9;c++){let d0=D(a,b,c);if(d0%3||!U(u-c)||!U(u-c-b)||!U(u-c-b-a))continue;
let s=1000*u+100*a+10*b+c;let out=[];for(let d=1;d<=9;d++)if(U(u+d)&&D(b,c,d)%3===0&&D(b,c,d)!==d0){let q=(u+d)%W*1000+100*b+10*c+d;out.push(q);if(!R.has(q))R.set(q,[]);R.get(q).push(s);}G.set(s,out);}
let A=[new Set(G.keys())];for(let i=0;i<L;i++){let B=new Set();for(let u of A[i])for(let v of G.get(u))B.add(v);A.push(B);}
let T=[];function back(k,v,w){if(k){for(let p of R.get(v)??[])if(A[k-1].has(p))back(k-1,p,(v%10)+w);}else{w=String(v%1000)+w;let d=[...w].reduce((s,x)=>s+Number(x),0),total=(Math.floor(v/1000)-Number(w[0])-Number(w[1])-Number(w[2])+W)%W;T.push([w,total,d]);}}
for(let v of A[L])back(L,v,"");return T.sort((a,b)=>a[1]-b[1]||a[0].localeCompare(b[0]));
};
function scan(rows,lo,hi,top,onGroup){
const primes=[];for(let p=13;p<=top;p+=2){let yes=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){yes=false;break;}if(yes)primes.push(p);}
const wheel=primes.filter(p=>p<=37), block=primes.filter(p=>p>=47), join=[41,43], J=41*43;
const masks=rows.map(([w,s])=>{let N=2*s%1155;if(!(N%2))N+=1155;let o=[N];for(let g of w)o.push(o.at(-1)+2*+g);return o;});
const todo=new Set(masks.map((_,i)=>i)),groups=[];while(todo.size){let S=[[...todo][0]];todo.delete(S[0]);for(let i of S)for(let j of [...todo])if(masks[i].filter(o=>masks[j].includes(o)).length>=22){S.push(j);todo.delete(j);}groups.push(S);}
const out=[];
for(const [gi,S] of groups.entries()){
let all=2**S.length-1,sites=[...new Set(S.flatMap(i=>masks[i]))], W=1, A=[0],F=[all];
function table(p){let t=new Uint32Array(p),inv=1;while((2310*inv)%p!==1)inv++;for(let x of sites){let bits=0;S.forEach((i,j)=>{if(masks[i].includes(x))bits|=1<<j;});t[((p-x%p)*inv)%p]|=bits;}return t;}
for(const p of wheel){const Z=table(p),B=[],C=[];for(let i=0;i<A.length;i++)for(let d=0,a=A[i];d<p;d++,a+=W){const v=F[i]&~Z[a%p];if(v){B.push(a);C.push(v);}}A=B;F=C;W*=p;}
const hiK=S.map(i=>Number((hi-BigInt(masks[i][0]))/2310n));
const loK=S.map(i=>Number((lo-BigInt(masks[i][0])+2309n)/2310n));
const hi0=Math.max(...hiK),lo0=Math.min(...loK), jmax=Math.floor(hi0/W),jmin=Math.max(0,Math.floor(lo0/W));
const Z43=table(41),Z47=table(43),via=Array(J);
for(let r=0;r<J;r++){let a=r%41,b=r%43,aa=W%41,ab=W%43;
  let t=[];for(let j=jmin;j<=jmax;j++){let v=all&~Z43[(a+j*aa)%41]&~Z47[(b+j*ab)%43];if(v)t.push(j,v);}
  via[r]=Int32Array.from(t);
}
const tab=block.map(table), shift=block.map(p=>Int32Array.from({length:jmax+1},(_,j)=>j*(W%p)%p)),sh=block.map(p=>W%p),phase=new Int32Array(block.length),valid=new Int8Array(block.length);
let max=0,above=0,afterTwo=0,wit=[],live=[];
function pop(x){let c=0;while(x){x&=x-1;c++;}return c;}
for(let i=0;i<A.length;i++){
 const a=A[i], mask=F[i], data=via[a%J];valid.fill(0);
 const low=Math.ceil((lo0-a)/W), high=Math.floor((hi0-a)/W);
 for(let z=0;z<data.length;z+=2){const j=data[z];if(j<low)continue;if(j>high)break;
  let v=mask&data[z+1];if(!v)continue;
  const k=a+j*W;if(j===low||j===high)for(let b=0;b<S.length;b++)if(k<loK[b]||k>hiK[b])v&=~(1<<b);
  if(!v)continue;afterTwo+=pop(v);
  for(let b=0;b<block.length&&v;b++){const p=block[b];if(!valid[b]){valid[b]=1;phase[b]=a%p;}let r=phase[b]+shift[b][j];if(r>=p)r-=p;
   const hit=v&tab[b][r];if(hit){if(p>1291)above+=pop(hit);if(p>max){max=p;const e=31-Math.clz32(hit);wit=[String(2310n*BigInt(k)+BigInt(masks[S[e]][0])),rows[S[e]]];}v^=hit;}}
  if(v)for(let b=0;b<S.length;b++)if(v&(1<<b))live.push([String(2310n*BigInt(k)+BigInt(masks[S[b]][0])),rows[S[b]]]);
 }
}
const r={gi,size:S.length,classes:A.length,W,jmin,jmax,afterTwo,max,above,wit,live};out.push(r);onGroup(r);
}
return out;
}
// [physical start, 22 half-gaps, start phase, [prime divisor, offset, quotient]]
const F=[["325984223127259","6993996993999399969396",2,[3677,324,"88654942379"]],["325984223127271","9939969939993999693969",8,[3677,312,"88654942379"]],["817804056381973","3933699399699399939993",1139,[7243,276,"112909575643"]],["563511454283047","6939993996993999399633",1136,[3067,30,"183733764031"]],["967628032298273","4878151876267848784812",19,[3833,240,"252446655961"]],["443156346500221","8781518762678487848123",23,[3203,148,"138356648923"]],["443156346500213","4878151876267848784812",19,[3203,156,"138356648923"]],["23335422747971","3781518151876267848762",13,[3517,20,"6635036323"]],["181782357770857","2184878487626781518159",191,[3119,4,"58282256419"]],["129482938631171","3732184878487815181237",178,[3347,6,"38686267891"]],["159603604516481","3732184878487815181237",178,[4111,110,"38823547681"]],["887412666341737","2678487626781518781518",191,[5387,172,"164732256607"]],["800076465119471","6784876267815187815187",193,[5417,200,"147697335263"]],["800076465119471","6784876267815187815189",193,[5417,200,"147697335263"]],["800076465119483","7848762678151878151873",199,[5417,188,"147697335263"]],["800076465119479","9848762678151878151873",197,[5417,192,"147697335263"]],["550478093606977","2678487626781518781518",191,[3797,142,"144977111827"]],["629364430816657","2678487626781518781518",191,[5051,204,"124601946311"]],["629364430816657","8784876267815187815189",191,[5051,204,"124601946311"]],["629364430816661","6784876267815187815189",193,[5051,200,"124601946311"]],["19039307153281","8151878151876267848762",323,[4019,162,"4737324497"]],["19039307153281","8151878151876267848784",323,[4019,162,"4737324497"]],["457228595563573","9639336993969993963933",494,[3083,30,"148306388441"]],["159569613617839","9399939969939963393693",482,[4243,288,"37607733589"]],["600907818400699","9399939969939993963933",482,[3527,174,"170373637199"]],["413240592764809","9399939996939963396393",482,[4253,288,"97164493949"]],["820488936155929","9399939963396999399969",482,[5021,234,"163411459103"]],["369015497860871","6784876267818762678489",508,[8521,228,"43306595219"]],["556464310238621","6784878151876267815189",508,[3209,200,"173407388669"]],["121943414813111","3393339336993996993999",523,[5839,216,"20884297793"]],["121943414813111","6933393369939969939993",523,[5839,216,"20884297793"]],["121943414813111","3393339336993969993999",523,[5839,216,"20884297793"]],["121943414813111","3393693369939969939993",523,[5839,216,"20884297793"]],["121943414813111","3396393369939969939993",523,[5839,216,"20884297793"]],["121943414813117","3933393369939969939993",526,[5839,210,"20884297793"]],["121943414813111","6933393369939699939993",523,[5839,216,"20884297793"]],["121943414813111","3393693369939699939993",523,[5839,216,"20884297793"]],["121943414813111","3396393369939699939993",523,[5839,216,"20884297793"]],["121943414813117","3933393369939699939993",526,[5839,210,"20884297793"]],["806198325332291","6933393369939969939993",523,[3769,12,"213902447687"]],["806198325332291","6933393369939969939996",523,[3769,12,"213902447687"]],["121943414813111","3393693999693369939993",523,[5839,216,"20884297793"]],["705466445253461","3393693999693999399939",523,[4637,198,"152138547607"]],["202199395061009","4878487626781518781518",712,[3469,108,"58287516593"]],["722539867002319","9848762678151878151873",722,[4007,190,"180319407787"]],["276628503244439","4878487626781518781518",712,[10891,54,"25399734023"]],["276628503244447","8784876267815187815187",716,[10891,46,"25399734023"]],["276628503244447","8784876267815187815189",716,[10891,46,"25399734023"]],["779029564940909","9399939969939993999693",757,[4259,324,"182913727387"]],["205412742753433","9815181518151876267848",839,[3313,0,"62002035241"]],["205412742753451","8151815181518762678487",848,[3739,46,"54937882523"]],["205412742753451","9518151815187626784876",848,[3739,46,"54937882523"]],["205412742753467","1518151815187626784876",856,[3739,30,"54937882523"]],["456794007678259","5181518151876267848762",857,[3067,130,"148938378767"]],["59245817599217","1518151815187626784876",856,[3323,104,"17829015227"]],["59245817599217","1518151815187626784878",856,[3323,104,"17829015227"]],["59245817599219","5181518151876267848762",857,[3323,102,"17829015227"]],["167732192713991","3781518151876267848762",838,[5981,66,"28044171997"]],["167732192713991","3781518151876267848784",838,[5981,66,"28044171997"]],["167732192713997","7815181518762678487848",841,[5981,60,"28044171997"]],["167732192713993","9815181518762678487848",839,[5981,64,"28044171997"]],["205412742753433","9815187815187626784876",839,[3313,0,"62002035241"]],["425050744706807","7815187815187626784876",841,[3187,104,"133370174053"]],["425050744706803","9815187815187626784876",839,[3187,108,"133370174053"]],["873329954535251","3781518781518762678487",838,[3613,168,"241718780663"]],["873329954535257","7815187815187626784876",841,[3613,162,"241718780663"]],["297521476050011","3781518781518762678489",838,[3499,66,"85030430423"]],["368742432403621","3396393369939969939993",908,[3583,198,"102914438293"]],["221926546246687","3963933699396999399939",911,[3049,234,"72786666529"]],["235728214942111","3393339336993996993999",908,[3061,258,"77010197629"]],["235728214942111","3393339336993969993999",908,[3061,258,"77010197629"]],["228182299785337","3936933699399699399969",911,[6091,72,"37462206499"]],["783531249781171","3393693999399699399969",908,[3271,150,"239538749551"]],["247545592845217","3936939996933699399939",911,[5009,276,"49420162277"]],["444801120805703","3699399939969939963393",1024,[3931,60,"113152154873"]],["90759938831987","3996339369399699399939",1021,[3637,90,"24954616121"]],["563511454283047","6939993996993963933699",1136,[3067,30,"183733764031"]],["563511454283059","9399939969939639336993",1142,[3067,18,"183733764031"]]];
const O=w=>[...w].reduce((s,x)=>(s.push(s.at(-1)+2*+x),s),[0]);
const reject=(w,p)=>new Set(O(w).map(x=>x%p)).size===p;
const A=catalog(19),B=A.filter(([w])=>!reject(w,13)),E=B.filter(([w])=>!reject(w,17));
if(A.length!==658||B.length!==518||E.length!==484||E.some(([w])=>[19,23].some(p=>reject(w,p))))
 throw Error("catalog");
const R=scan(E,10008n,10n**15n,3000,()=>{});
const L=R.flatMap(x=>x.live.map(([n,[w,s]])=>[n,w,s].join("/"))).sort();
if(R.length!==53||Math.max(...R.map(x=>x.size))!==31||
 R.reduce((s,x)=>s+x.classes,0)!==25711608||
 R.reduce((s,x)=>s+x.afterTwo,0)!==2575962704||
 Math.max(...R.map(x=>x.max))!==2971||
 L.length!==78||new Set(F.map(x=>x[0])).size!==58||
 JSON.stringify(L)!==JSON.stringify(F.map(x=>x.slice(0,3).join("/")).sort()))
 throw Error("phase census");
let pList=[];for(let p=2;p<=10891;p++)if(pList.every(d=>d*d>p||p%d))pList.push(p);
for(const [n,w,s,[p,off,q]] of F){
 const V=O(w).map(BigInt),N=BigInt(n);
 if(!V.includes(BigInt(off))||!pList.includes(p)||N+BigInt(off)!==BigInt(p)*BigInt(q)||
 pList.some(d=>d<p&&V.some(x=>(N+x)%BigInt(d)===0n)))throw Error("least selected divisor");
}
const M=20000,t=new Uint8Array(M+1),P=[];
for(let p=2;p*p<=M;p++)if(!t[p])for(let j=p*p;j<=M;j+=p)t[j]=1;
for(let p=3;p<=M;p+=2)if(!t[p])P.push(p);
const g=P.slice(1).map((x,i)=>(x-P[i])/2);
let D=g;for(let i=0;i<3;i++)D=D.slice(1).map((x,j)=>Math.abs(x-D[j]));
let top=0;
for(let i=0;P[i]<=10007;i++){
 let d=0;while(D[i+d]>0&&D[i+d]%3===0&&Math.max(...g.slice(i,i+d+4))<=9)d++;
 top=Math.max(top,d);
}
if(top!==4)throw Error("small starts");
```

This is a finite, capped statement about one depth and one residue condition. It provides neither an uncapped run bound nor a proof of Gilbreath's conjecture.
