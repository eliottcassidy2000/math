# Cap-nine depth-three ceiling is 15 through 10^12

No run of 16 positive multiples of three occurs in the third absolute-difference row of consecutive-prime half-gaps when all its input half-gaps are at most 9 and the odd starting prime is at most 10^12. This improves the [length-17 exclusion](https://github.com/eliottcassidy2000/math/blob/8113264dc8dceb27338169f0a2d7d543fdbdf7cd/research/weil-gilbreath-cap-nine-no-length17-through-10-trillion.md) on the smaller interval. Attainment at 15 is not established.

The [cap-nine wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/c7498d876d22b8edb768f9b46cc3ed1e6b052e29/abstract-concepts/gilbreath-depth-three-positive-cap-nine-wheel-cutoff.md) rules out length 16 on both nonzero second-row residue lanes, whose ceilings are 9 and 6. In the remaining lane the modulo-1155 graph has 1205 words of 19 marked half-gaps. Prime 13 rejects 106 words and 17 rejects another 8, leaving 1091. They pass 19; each subsequent prime has more residue classes than the 20 selected sites.

Share masks by physical site overlap of at least 19, with 96 groups of at most 31 names. CRT through 31 leaves **8,167,518** phase classes. The 37 and 41 stripes leave **42,848,250** marks in [10008,10^12]. Sieve through 3000 leaves **13 marks at 12 distinct starts**; all 13 have a selected composite. The maximum least selected divisor is **87547**, at offset 24 of 161998982357:

    161998982357 + 24 = 87547 × 1850423.

Both factors and all the residual witnesses are checked by exact integer arithmetic. This search need not test skipped positions, since a mark with a missing selected prime cannot be a consecutive block. The actual consecutive-prime check through 20000 covers starts up to 10007, with maximum four first at 937. These are finite, capped exclusions, not an all-height or all-gap result.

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
const todo=new Set(masks.map((_,i)=>i)),groups=[];while(todo.size){let S=[[...todo][0]];todo.delete(S[0]);for(let i of S)for(let j of [...todo])if(S.length<31&&masks[i].filter(o=>masks[j].includes(o)).length>=19){S.push(j);todo.delete(j);}groups.push(S);}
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
let C=catalog(16);if(C.length!==1205)throw Error("wheel");
for(const [p,n] of [[13,1099],[17,1091],[19,1091],[23,1091]]){
 C=C.filter(([w])=>{let x=0,O=[0];for(const d of w)O.push(x+=2*+d);return new Set(O.map(v=>v%p)).size<p;});
 if(C.length!==n)throw Error("admissibility "+p);
}
const G=scan(C,10008n,1000000000000n,3000,()=>{});
if(G.length!==96||G.reduce((x,g)=>x+g.classes,0)!==8167518||
G.reduce((x,g)=>x+g.afterTwo,0)!==42848250)throw Error("grouped counts");
const R=finish(G),E=[["161998982339","9399939996939993963",97,5077,0,"31908407"],["161998982339","9399939996939993999",97,5077,0,"31908407"],["161998982357","3999399969399939639",106,87547,24,"1850423"],["786042668947","8784876267815187815",191,4889,142,"160777801"],["581397193357","6939699939993996993",221,7639,12,"76109071"],["581397193369","9396999399939969939",227,7639,0,"76109071"],["893808655643","9333933699396999399",529,3251,60,"274933453"],["898968645871","9518151876267815187",533,3697,58,"243161657"],["312029124221","3781518151876267848",523,7321,126,"42621107"],["312029124227","7815181518762678489",526,7321,120,"42621107"],["76436583193","9815187626781518151",524,3001,178,"25470371"],["621389725037","3732151876267815187",541,3221,86,"192918263"],["441694689361","8151815187626784878",848,8663,48,"50986343"]];
if(JSON.stringify(R.files)!==JSON.stringify(E)||JSON.stringify(R.small)!=="[4,937]"||
new Set(R.files.map(x=>x[0])).size!==12||Math.max(...R.files.map(x=>x[3]))!==87547)throw Error("witnesses");
```
