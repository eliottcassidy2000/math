# Cap-nine depth-three ceiling is 16 through 10^13

With every participating half-gap in [1,9], no run of length 17 of positive multiples of 3 in the third absolute-difference row of those half-gaps starts at an odd prime at or below 10^13. This improves the [length-18 exclusion](https://github.com/eliottcassidy2000/math/blob/cd20b1afbddf4ffd98fc223cfc6c8cfab4366423/research/weil-gilbreath-cap-nine-no-length18-through-100-trillion.md) on the smaller height interval. Attainment at 16 is not established, and neither result removes the cap.

A length-17 run fixes one common second-row residue mod 3 and requires each consecutive pair of second-row values to differ. The [1155 wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/c7498d876d22b8edb768f9b46cc3ed1e6b052e29/abstract-concepts/gilbreath-depth-three-positive-cap-nine-wheel-cutoff.md) already bounds the other two residue lanes by 9 and 6. In the zero lane the graph has 1026 possible marked words of 20 half-gaps. Screening their 21 sites at 13,17 removes 118 and 12 respectively, leaving 896. They pass 19; any larger prime automatically has more residue classes than sites.

Merge word masks sharing at least 20 named physical addresses in 91 groups of at most 31 bits. CRT through 31 leaves 4,671,532 classes; the stripes at 37 and 41 leave **227,973,289** marked starts in [10008,10^13]. Sieve through 3000 leaves **11 marks at 10 distinct starts**. All have a selected composite: the greatest least selected divisor is 7639, witnessing
 
    581397193357 + 12 = 7639 × 76109071.

No skipped-site test is needed since not one mark has all selected primes. Direct enumeration of actual consecutive primes for starts up to 10007 finds a maximum run of four, first at 937. All arithmetic for the bounded CRT walk is exactly representable and candidate divisor products are explicitly checked with BigInt.

## Full replay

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
const wheel=primes.filter(p=>p<=31), block=primes.filter(p=>p>=43), J=37*41;
const masks=rows.map(([w,s])=>{let N=2*s%1155;if(!(N%2))N+=1155;let o=[N];for(let g of w)o.push(o.at(-1)+2*+g);return o;});
const todo=new Set(masks.map((_,i)=>i)),groups=[];while(todo.size){let S=[[...todo][0]];todo.delete(S[0]);for(let i of S)for(let j of [...todo])if(S.length<31&&masks[i].filter(o=>masks[j].includes(o)).length>=20){S.push(j);todo.delete(j);}groups.push(S);}
if(groups.some(S=>S.length>31))throw Error(JSON.stringify(groups.map(g=>g.length)));const out=[];
for(const [gi,S] of groups.entries()){
let all=2**S.length-1,sites=[...new Set(S.flatMap(i=>masks[i]))], W=1, A=[0],F=[all];
function table(p){let t=new Uint32Array(p),inv=1;while((2310*inv)%p!==1)inv++;for(let x of sites){let bits=0;S.forEach((i,j)=>{if(masks[i].includes(x))bits|=1<<j;});t[((p-x%p)*inv)%p]|=bits;}return t;}
for(const p of wheel){const Z=table(p),B=[],C=[];for(let i=0;i<A.length;i++)for(let d=0,a=A[i];d<p;d++,a+=W){const v=F[i]&~Z[a%p];if(v){B.push(a);C.push(v);}}A=B;F=C;W*=p;}
const hiK=S.map(i=>Number((hi-BigInt(masks[i][0]))/2310n));
const loK=S.map(i=>Number((lo-BigInt(masks[i][0])+2309n)/2310n));
const hi0=Math.max(...hiK),lo0=Math.min(...loK), jmax=Math.floor(hi0/W),jmin=Math.max(0,Math.floor(lo0/W));
const Z43=table(37),Z47=table(41),via=Array(J);
for(let r=0;r<J;r++){let a=r%37,b=r%41,aa=W%37,ab=W%41;
  let t=[];for(let j=jmin;j<=jmax;j++){let v=all&~Z43[(a+j*aa)%37]&~Z47[(b+j*ab)%41];if(v)t.push(j,v);}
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
let A=catalog(17);if(A.length!==1026)throw Error("catalog");
for(const [p,n] of [[13,908],[17,896],[19,896],[23,896]]){
 A=A.filter(([w])=>{let x=0,O=[0];for(const d of w)O.push(x+=2*+d);return new Set(O.map(v=>v%p)).size<p;});
 if(A.length!==n)throw Error("admissibility "+p);
}
const G=scan(A,10008n,10000000000000n,3000,()=>{});
if(G.length!==91||G.reduce((x,g)=>x+g.classes,0)!==4671532||
G.reduce((x,g)=>x+g.afterTwo,0)!==227973289)throw Error("grouped counts");
const R=finish(G);
const E=[["6665417366677","33699399699399939963",1151,3361,24,"1983164941"],["161998982339","93999399969399939639",97,5077,0,"31908407"],["2511019412453","78487626781518151873",199,4057,200,"618935029"],["2511019412453","78487626781518151878",199,4057,200,"618935029"],["2511019412467","84876267815181518784",206,4057,186,"618935029"],["581397193357","69396999399939969939",221,7639,12,"76109071"],["7552455381101","67848762678187626784",508,3331,170,"2267323741"],["312029124221","37815181518762678489",523,7321,126,"42621107"],["9054512500417","84876267815187815189",731,7043,126,"1285604501"],["7538753600627","15187815187626784878",856,3187,74,"2365470223"],["4350205888241","67848781518762678489",838,3541,98,"1228524679"]];
if(JSON.stringify(R.files)!==JSON.stringify(E)||JSON.stringify(R.small)!=="[4,937]"||
new Set(R.files.map(x=>x[0])).size!==10||Math.max(...R.files.map(x=>x[3]))!==7639)throw Error("witnesses");
```
