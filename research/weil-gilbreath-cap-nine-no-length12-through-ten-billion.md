# Cap-nine depth-three ceiling is 11 through 10^10

There is no length-12 run of positive multiples of three in the third absolute-difference row of the half-gaps of consecutive odd primes with all its input half-gaps at most 9 and starting prime at most 10^10. This sharpens the [length-13 exclusion](https://github.com/eliottcassidy2000/math/blob/5af38e59660a72e2d5e89ef7f4b50746497b09ef/research/weil-gilbreath-cap-nine-no-length13-through-ten-billion.md) at the same height. It does not establish attainment of 11.

The [1155 wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/c7498d876d22b8edb768f9b46cc3ed1e6b052e29/abstract-concepts/gilbreath-depth-three-positive-cap-nine-wheel-cutoff.md) already excludes this length in the two nonzero second-row residue lanes. For the zero lane there are 2191 marked words of 15 half-gaps. Local prime 13 eliminates 62 and the 2129 survivors pass the remaining local admissibility tests. Grouping words sharing at least 15 physical selected addresses gives 178 groups of size at most 31. CRT through 29 leaves **4,287,873** group/phase classes, and 31/37 stripes reduce the bounded search to **7,775,535** marked starts. Of these, 15 marks at 14 distinct starts survive all selected-site divisibility tests through 3000. Each has a selected composite. The largest least divisor is 6961, shared by two marks at distinct starts:

    8452178237 + 222 = 8452178243 + 216 = 6961 × 1214219.

No skipped-site checks are necessary because not one mark has all selected primes. Small starts through 10007 are checked directly with actual consecutive primes through 20000 (maximum four first at 937). This is a finite capped result, not an all-height or prime-2-wall assertion.

## Exact replay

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
const wheel=primes.filter(p=>p<=29), block=primes.filter(p=>p>=41), J=31*37;
const masks=rows.map(([w,s])=>{let N=2*s%1155;if(!(N%2))N+=1155;let o=[N];for(let g of w)o.push(o.at(-1)+2*+g);return o;});
const todo=new Set(masks.map((_,i)=>i)),groups=[];while(todo.size){let S=[[...todo][0]];todo.delete(S[0]);for(let i of S)for(let j of [...todo])if(S.length<31&&masks[i].filter(o=>masks[j].includes(o)).length>=15){S.push(j);todo.delete(j);}groups.push(S);}
if(groups.some(S=>S.length>31))throw Error(JSON.stringify(groups.map(g=>g.length)));const out=[];
for(const [gi,S] of groups.entries()){
let all=2**S.length-1,sites=[...new Set(S.flatMap(i=>masks[i]))], W=1, A=[0],F=[all];
function table(p){let t=new Uint32Array(p),inv=1;while((2310*inv)%p!==1)inv++;for(let x of sites){let bits=0;S.forEach((i,j)=>{if(masks[i].includes(x))bits|=1<<j;});t[((p-x%p)*inv)%p]|=bits;}return t;}
for(const p of wheel){const Z=table(p),B=[],C=[];for(let i=0;i<A.length;i++)for(let d=0,a=A[i];d<p;d++,a+=W){const v=F[i]&~Z[a%p];if(v){B.push(a);C.push(v);}}A=B;F=C;W*=p;}
const hiK=S.map(i=>Number((hi-BigInt(masks[i][0]))/2310n));
const loK=S.map(i=>Number((lo-BigInt(masks[i][0])+2309n)/2310n));
const hi0=Math.max(...hiK),lo0=Math.min(...loK), jmax=Math.floor(hi0/W),jmin=Math.max(0,Math.floor(lo0/W));
const Z43=table(31),Z47=table(37),via=Array(J);
for(let r=0;r<J;r++){let a=r%31,b=r%37,aa=W%31,ab=W%37;
  let t=[];for(let j=jmin;j<=jmax;j++){let v=all&~Z43[(a+j*aa)%31]&~Z47[(b+j*ab)%37];if(v)t.push(j,v);}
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
let C=catalog(12);if(C.length!==2191)throw Error("catalog");
for(const p of [13,17,19,23]){C=C.filter(([w])=>{let x=0,O=[0];for(const d of w)O.push(x+=2*+d);return new Set(O.map(v=>v%p)).size<p;});if(C.length!==2129)throw Error("admissibility");}
const G=scan(C,10008n,10000000000n,3000,()=>{});
if(G.length!==178||G.reduce((x,g)=>x+g.classes,0)!==4287873||G.reduce((x,g)=>x+g.afterTwo,0)!==7775535)throw Error("classes");
const R=finish(G),E=[["6620883979","699399939996939",47,4357,150,"1519597"],["4664048377","393693999693969",71,3581,6,"1302443"],["9976410869","939993999396999",97,3023,18,"3300169"],["8452178237","399969399939996",136,6961,222,"1214219"],["8452178243","999693999399969",139,6961,216,"1214219"],["6114714659","969396999396393",142,3593,54,"1701841"],["6114714677","693969993963933",151,3593,36,"1701841"],["4530486811","339699939639336",233,4177,168,"1084627"],["6198543083","999693999399939",559,5179,36,"1196861"],["7856679529","969399633963933",542,4001,150,"1963679"],["4968757151","678487626781512",718,3119,108,"1593061"],["4968757163","784876267815121",724,3119,96,"1593061"],["1027396109","939993999693369",832,6709,24,"153137"],["1027396109","939993999693963",832,6709,24,"153137"],["9866907299","151815181512373",1087,6569,30,"1502041"]];
if(JSON.stringify(R.files)!==JSON.stringify(E)||JSON.stringify(R.small)!=="[4,937]"||new Set(R.files.map(x=>x[0])).size!==14||Math.max(...R.files.map(x=>x[3]))!==6961)throw Error("witnesses");
```
