# Cap-nine depth-three ceiling is 19 through 10^15

No **20-cell** run of strictly positive multiples of three in the third half-gap difference row, with every participating half-gap at most nine, starts at an odd prime at or below 10^15. This advances the [length-21 exclusion](https://github.com/eliottcassidy2000/math/blob/d31cc9e94fc3a6e1f0e9e8fbe4b7f5bbcc22dbfb/research/weil-gilbreath-cap-nine-no-length21-through-quadrillion.md). Attainment at 19 is not asserted.

The two nonzero second-difference residue lanes have length at most 9 and 6 by the [cap-nine wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/c7498d876d22b8edb768f9b46cc3ed1e6b052e29/abstract-concepts/gilbreath-depth-three-positive-cap-nine-wheel-cutoff.md). In lane zero, the marked 1155-wheel catalog has 511 words, of which 357 pass 13 and 313 pass 17. The latter also pass 19 and 23; there are 24 selected sites, so larger primes leave some residue. This admissibility is not attainment. The small-start direct control through 10007 has maximum 4, attained at 937.

Following the [physical-frame overlap sieve](https://github.com/eliottcassidy2000/math/blob/0be0fb4c83bc20a21fb19d76d6e7d3aa5ffd639e/research/gilbreath-cap-nine-no-length22-through-ten-quadrillion.md), write each start as N+2310k, with N the odd representative. Group words joining pairs that share at least 22 actual sites in this common k frame. The 21 connected groups have at most 26 named word bits each. CRT through37 gives **10,929,516 group/phase classes**. Stripes 41 and 43 leave **1,045,992,350 marked starts** above 10007. Tests through 3000 leave only these fourteen marks at twelve distinct starts; the last three columns give selected composite witnesses.

| Start | Word | Phase | Offset | Divisor | Quotient |
| ---: | --- | ---: | ---: | ---: | ---: |
| 325984223127259 | `69939969939993999693969` | 2 | 324 | 3677 | 88654942379 |
| 563511454283047 | `69399939969939639336993` | 1136 | 30 | 3067 | 183733764031 |
| 443156346500213 | `48781518762678487848123` | 19 | 156 | 3203 | 138356648923 |
| 800076465119471 | `67848762678151878151873` | 193 | 200 | 5417 | 147697335263 |
| 629364430816657 | `26784876267815187815189` | 191 | 204 | 5051 | 124601946311 |
| 121943414813111 | `33933393369939699939993` | 523 | 216 | 5839 | 20884297793 |
| 121943414813111 | `33933393369939969939993` | 523 | 216 | 5839 | 20884297793 |
| 276628503244439 | `48784876267815187815187` | 712 | 54 | 10891 | 25399734023 |
| 276628503244439 | `48784876267815187815189` | 712 | 54 | 10891 | 25399734023 |
| 205412742753433 | `98151815181518762678487` | 839 | 0 | 3313 | 62002035241 |
| 205412742753451 | `81518151815187626784876` | 848 | 46 | 3739 | 54937882523 |
| 873329954535251 | `37815187815187626784876` | 838 | 168 | 3613 | 241718780663 |
| 59245817599217 | `15181518151876267848762` | 856 | 104 | 3323 | 17829015227 |
| 167732192713991 | `37815181518762678487848` | 838 | 66 | 5981 | 28044171997 |

The largest least selected-site divisor is 10891, from two different words sharing offset 54 at the same start. Every other mark is irrelevant once one of its selected sites is composite. No skipped site was tested. This is a finite half-gap run exclusion, not an asymptotic gap bound or the unrestricted conjecture.

## Replay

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
let all=(1<<S.length)-1,sites=[...new Set(S.flatMap(i=>masks[i]))], W=1, A=[0],F=[all];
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
const table=[["325984223127259","69939969939993999693969",2,[3677,324,"88654942379"]],["563511454283047","69399939969939639336993",1136,[3067,30,"183733764031"]],["443156346500213","48781518762678487848123",19,[3203,156,"138356648923"]],["800076465119471","67848762678151878151873",193,[5417,200,"147697335263"]],["629364430816657","26784876267815187815189",191,[5051,204,"124601946311"]],["121943414813111","33933393369939699939993",523,[5839,216,"20884297793"]],["121943414813111","33933393369939969939993",523,[5839,216,"20884297793"]],["276628503244439","48784876267815187815187",712,[10891,54,"25399734023"]],["276628503244439","48784876267815187815189",712,[10891,54,"25399734023"]],["205412742753433","98151815181518762678487",839,[3313,0,"62002035241"]],["205412742753451","81518151815187626784876",848,[3739,46,"54937882523"]],["873329954535251","37815187815187626784876",838,[3613,168,"241718780663"]],["59245817599217","15181518151876267848762",856,[3323,104,"17829015227"]],["167732192713991","37815181518762678487848",838,[5981,66,"28044171997"]]];
const offsets=w=>[...w].reduce((a,d)=>(a.push(a.at(-1)+2*Number(d)),a),[0]);
const covers=(w,p)=>new Set(offsets(w).map(x=>x%p)).size===p;
const A=catalog(20),B=A.filter(([w])=>!covers(w,13)),E=B.filter(([w])=>!covers(w,17));
if(A.length!==511||B.length!==357||E.length!==313||E.some(([w])=>[19,23].some(p=>covers(w,p))))throw Error("word count");
const R=scan(E,10008n,10n**15n,3000,()=>{});
if(R.length!==21||Math.max(...R.map(x=>x.size))!==26||
   R.reduce((s,x)=>s+x.classes,0)!==10929516||
   R.reduce((s,x)=>s+x.afterTwo,0)!==1045992350||
   Math.max(...R.map(x=>x.max))!==2797)throw Error("group census");
const live=R.flatMap(x=>x.live.map(([n,[w,s]])=>[n,w,s].join("/"))).sort();
const expected=table.map(x=>x.slice(0,3).join("/")).sort();
if(JSON.stringify(live)!==JSON.stringify(expected))throw Error("survivor list");
let ps=[];for(let p=2;p<=10891;p++)if(ps.every(d=>d*d>p||p%d))ps.push(p);
for(const [n,w,s,[p,off,q]] of table){
 const O=offsets(w).map(BigInt);
 if(!O.includes(BigInt(off))||!ps.includes(p)||BigInt(n)+BigInt(off)!==BigInt(p)*BigInt(q)||
  ps.some(d=>d<p&&O.some(o=>(BigInt(n)+o)%BigInt(d)===0n)))throw Error("least blocker");
}
const M=20000,t=new Uint8Array(M+1),P=[];
for(let p=2;p*p<=M;p++)if(!t[p])for(let j=p*p;j<=M;j+=p)t[j]=1;
for(let p=3;p<=M;p+=2)if(!t[p])P.push(p);
const g=P.slice(1).map((x,i)=>(x-P[i])/2);
let a=g;for(let j=0;j<3;j++)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
let max=0,first=0;
for(let i=0;P[i]<=10007;i++){
 let n=0;while(a[i+n]>0&&a[i+n]%3===0&&Math.max(...g.slice(i,i+n+4))<=9)n++;
 if(n>max){max=n;first=P[i];}
}
if(max!==4||first!==937)throw Error("small starts");
```
