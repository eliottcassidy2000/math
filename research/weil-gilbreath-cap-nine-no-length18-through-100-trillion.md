# Cap-nine depth-three ceiling is 17 through 10^14

For actual consecutive odd primes with all participating half-gaps at most nine, no run of **18 positive multiples of three** in the third absolute-difference row of those half-gaps starts at a prime at or below \(10^{14}\). This improves the [length-19 exclusion](https://github.com/eliottcassidy2000/math/blob/f806c6453de2588658e5ff7ac18a706d6cb72dc1/research/weil-gilbreath-cap-nine-no-length19-through-quadrillion.md) on this smaller height interval. It does not establish attainment of 17. The old ceiling 18 still applies through \(10^{15}\).

Use the [three residue lanes](https://github.com/eliottcassidy2000/abstract-structures/blob/c7498d876d22b8edb768f9b46cc3ed1e6b052e29/abstract-concepts/gilbreath-depth-three-positive-cap-nine-wheel-cutoff.md): a run of length 18 in the third row has all 19 second-row inputs in the same residue mod 3, with adjacent inputs unequal. The nonzero lanes stop at 9 and 6. For the zero lane a length-18 run gives exactly 21 input gaps and 22 selected prime sites. The 1155 wheel retains 818 marked words; 13 kills 128 and 17 kills another 18. All 672 remaining words are admissible at 19 and every larger prime, since they have only 22 selected sites. This only means each word avoids a local obstruction at each prime, not that it occurs.

A marked word with wheel phase s uses odd start N+2310k, where N is the odd representative of 2s mod 1155 in [1,2310]. Group words when they overlap in at least 21 **physical** selected addresses, never exceeding 31 bits. The grouping is only an optimization: a mask bit is eliminated by a divisor of one of its own labeled sites, whether or not another word has that site. This gives 63 groups, **52,325,442** group/phase classes through 37, and **610,180,585** marked starts after the 41 and 43 stripes in [10008,10^14]. Sieve through 3000; **38 marks at 27 distinct starts** remain. Each has a selected composite; the largest least selected divisor is 25219, and the corresponding start itself is composite:

    31320366507233 = 25219 × 1241935307.

Thus intervening composite sites need not be tested: no mark even has all the required primes. Direct consecutive-prime enumeration for starts ≤10007 gives maximum four, first at 937; through 20000 there are more than 22 usable prime positions beyond that cutoff. The cap, modulus, and finite height are essential to this conclusion.

## Exact replay

The table lists [start, half-gap word, phase, divisor, offset, quotient]. The replay recomputes the words and checks that every surviving mark has precisely the displayed witness. Counts and phase arithmetic in the sieve fit below the exact integer range of JavaScript numbers (CRT entries below 3212440751, translated quotients below 10^14/2310, and bit indices below 31); witness products are checked with BigInt.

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
const todo=new Set(masks.map((_,i)=>i)),groups=[];while(todo.size){let S=[[...todo][0]];todo.delete(S[0]);for(let i of S)for(let j of [...todo])if(S.length<31&&masks[i].filter(o=>masks[j].includes(o)).length>=21){S.push(j);todo.delete(j);}groups.push(S);}
if(groups.some(S=>S.length>31))throw Error(JSON.stringify(groups.map(g=>g.length)));const out=[];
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
function finish(G){
const P=[];for(let p=3001;p<=1000000;p+=2){let ok=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){ok=false;break;}if(ok)P.push(p);}
const files=[];
for(const [Ns,[w,s]] of G.flatMap(g=>g.live)){
const N=Number(Ns);let o=0,O=[o];for(const d of w)O.push(o+=2*+d);
const p=P.find(p=>O.some(o=>(N+o)%p===0));if(!p)throw Error("Needs exact selected-site primality or larger trial factors "+JSON.stringify([Ns,w,s]));
const off=O.find(o=>(N+o)%p===0);
if(BigInt(Ns)+BigInt(off)!==BigInt(p)*BigInt((N+off)/p))throw Error("factor");
files.push([Ns,w,s,p,off,String((N+off)/p)]);
}
let small=[];for(let n=3;n<=20000;n+=2){let b=true;for(let d=3;d*d<=n;d+=2)if(n%d===0){b=false;break;}if(b)small.push(n);}
const gg=small.slice(1).map((p,i)=>(p-small[i])/2);let max=0,first=null;
for(let i=0;small[i]<=10007;i++)for(let n=1;i+n+2<gg.length;n++){
let g=gg.slice(i,i+n+3);if(g.some(v=>v>9))break;
for(let j=0;j<3;j++)g=g.slice(1).map((x,k)=>Math.abs(x-g[k]));
if(g.some(v=>v<=0||v%3))break;
if(n>max){max=n;first=small[i];}
}
return {small:[max,first],files};
}
const A=catalog(18);if(A.length!==818)throw Error("wheel");
let C=A;
for(const [p,expected] of [[13,690],[17,672],[19,672],[23,672]]){
 C=C.filter(([w])=>{let x=0;const O=[0];for(let d of w)O.push(x+=2*+d);return new Set(O.map(o=>o%p)).size<p});
 if(C.length!==expected)throw Error("admissibility "+p);
}
const G=scan(C,10008n,100000000000000n,3000,()=>{});
if(G.length!==63||G.reduce((a,g)=>a+g.classes,0)!==52325442||
G.reduce((a,g)=>a+g.afterTwo,0)!==610180585)throw Error("grouped counts");
const R=finish(G);
const expected=[["23335422747971","378151815187626784876",13,3517,20,"6635036323"],["23335422747977","781518151876267848762",16,3517,14,"6635036323"],["23335422747971","378151815187626784878",13,3517,20,"6635036323"],["31320366507233","969993996339699939993",94,25219,0,"1241935307"],["2511019412453","784876267815181518784",199,4057,200,"618935029"],["64283562084277","267848762678151815187",191,3373,46,"19058275151"],["98931799302751","951878151876267848762",323,8713,228,"11354504683"],["19039307153281","815187815187626784876",323,4019,162,"4737324497"],["19039307153281","815187815187626784878",323,4019,162,"4737324497"],["19039307153281","951878151876267848762",323,4019,162,"4737324497"],["19039307153297","151878151876267848762",331,4019,146,"4737324497"],["19039307153281","951878151876267848784",323,4019,162,"4737324497"],["19039307153297","151878151876267848784",331,4019,146,"4737324497"],["84740601385243","969993999396999396393",479,3373,48,"25123214167"],["96024804374599","984876267818762678489",512,3457,220,"27776917667"],["96536277344291","678487815187626784876",508,3191,110,"30252672311"],["24894997664333","784878151876267848762",514,12917,224,"1927304921"],["71451691340933","936933699399699399939",529,4871,168,"14668793131"],["60054735237317","781518151876267815189",526,3221,62,"18644748599"],["60054735237313","981518151876267815189",524,3221,66,"18644748599"],["71451691340933","936933699396999399939",529,4871,168,"14668793131"],["22709775886067","693999399699396393363",751,3739,204,"6073756589"],["59245817599217","151815181518762678487",856,3323,104,"17829015227"],["59245817599219","518151815187626784876",857,3323,102,"17829015227"],["59245817599219","518151815187626784878",857,3323,102,"17829015227"],["59245817599229","181518151876267848762",862,3323,92,"17829015227"],["59245817599217","781518151876267848762",856,3323,104,"17829015227"],["35364176135539","518151815187626784878",857,3251,118,"10877937907"],["62212683068447","781518151876267848784",841,4349,162,"14305054741"],["62212683068443","981518151876267848784",839,4349,166,"14305054741"],["59245817599217","151878151876267848762",856,3323,104,"17829015227"],["90759938831987","336993999399699399939",1021,3917,216,"23170778359"],["37723845561811","321848784876267815181",1013,3119,132,"12094852697"],["37723845561811","321848784876267815189",1013,3119,132,"12094852697"],["43815300611539","984876267815181518784",1037,3727,162,"11756184763"],["90759938831987","399633936939969939993",1021,3637,90,"24954616121"],["90759938831993","996339369399699399939",1024,3637,84,"24954616121"],["36558895100803","369939969939639336993",1154,3169,60,"11536413727"]];
if(JSON.stringify(R.files)!==JSON.stringify(expected)||JSON.stringify(R.small)!=="[4,937]"||
new Set(R.files.map(x=>x[0])).size!==27||Math.max(...R.files.map(x=>x[3]))!==25219)throw Error("final witnesses");
```
