# The sharp cap-nine depth-three maximum is nine through ten billion

For actual consecutive odd primes with participating half-gaps at most nine, take the third absolute-difference row of the half-gaps. For run starts at or below 10^10, the longest run of positive multiples of three has **length nine**, and the only start attaining nine is **1,311,466,727**. It is above the [length-eight census through 10^9](https://github.com/eliottcassidy2000/abstract-structures/blob/b1e23324a1a460aaa2a32eb1e9e893dba9ef25c8/abstract-concepts/gilbreath-cap-nine-length-eight-attainment.md). The [length-ten exclusion](https://github.com/eliottcassidy2000/math/blob/d6e83148e0ca60e666f482f1d98ad4a5d7685a3b/research/weil-gilbreath-cap-nine-no-length10-through-ten-billion.md) gives the upper bound.

## Witness and its local certificate

```
Actual consecutive primes:
1311466727, 1311466733, 1311466747, 1311466753, 1311466757, 1311466759, 1311466769, 1311466771, 1311466787, 1311466789, 1311466799, 1311466801, 1311466817
Half-gaps and their three difference rows:
3, 7, 3, 2, 1, 5, 1, 8, 1, 5, 1, 8
4, 4, 1, 1, 4, 4, 7, 7, 4, 4, 7
0, 3, 0, 3, 0, 3, 0, 3, 0, 3
3, 3, 3, 3, 3, 3, 3, 3, 3
```

All thirteen marked addresses pass exact trial division. The 33 skipped odd addresses between the endpoints are all composite; their least factors in increasing address order are
```
269, 3, 5, 3, 11, 13, 3, 5, 3, 7, 3, 3, 2693, 5, 3, 3, 5, 67, 3, 4093, 11, 3, 3, 7, 5, 3, 3, 5, 7, 3, 19, 37, 3
```
This proves attainment independently of the large search or any prime-tuple conjecture.

## Uniqueness through the stated height

At length nine the [1155 wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/c7498d876d22b8edb768f9b46cc3ed1e6b052e29/abstract-concepts/gilbreath-depth-three-positive-cap-nine-wheel-cutoff.md) admits two residue lanes, not just the zero lane used at longer lengths. The complete counts of marked words in second-row residue classes 0,1,2 are 2,718; 2; 0. The two additional residue-one words are 293127332733 at phase 422 and 337233721392 at phase 688. All 2,720 marks survive the small admissibility screens. Grouping words sharing at least 12 named sites gives 184 groups, 18,754,993 group-phase CRT classes through prime 29, and 45,015,465 bounded marks after 31 and 37. Selected-site filtering through 3,000 leaves 1,723 marks at 1,419 distinct starts. Exact trial division rejects 1,709, with maximum least proper selected divisor 90,001. Fourteen have all thirteen selected values prime, of which thirteen miss intervening primes. In the replay the zero-length list of missing primes is the sole actual witness. Starts at most 10,007 are independently checked directly.

The carry-mask locality is why the CRT pass is cheap, but the passage to adjacency is a second, exact test. Neither a uniform-in-height bound nor a result without the half-gap cap follows.

## Complete replay
```js
const catalog=function(L,r){
const W=1155,D=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c)),valid=Array.from({length:2*W},(_,i)=>[3,5,7,11].every(p=>i%p)),U=x=>valid[(x+W)%W],G=new Map(),R=new Map();
for(let u=0;u<W;u++)if(U(u))for(let a=1;a<=9;a++)for(let b=1;b<=9;b++)for(let c=1;c<=9;c++){let d0=D(a,b,c);if(d0%3!==r||!U(u-c)||!U(u-c-b)||!U(u-c-b-a))continue;
let s=1000*u+100*a+10*b+c;let out=[];for(let d=1;d<=9;d++)if(U(u+d)&&D(b,c,d)%3===r&&D(b,c,d)!==d0){let q=(u+d)%W*1000+100*b+10*c+d;out.push(q);if(!R.has(q))R.set(q,[]);R.get(q).push(s);}G.set(s,out);}
let A=[new Set(G.keys())];for(let i=0;i<L;i++){let B=new Set();for(let u of A[i])for(let v of G.get(u))B.add(v);A.push(B);}
let T=[];function back(k,v,w){if(k){for(let p of R.get(v)??[])if(A[k-1].has(p))back(k-1,p,(v%10)+w);}else{w=String(v%1000)+w;let d=[...w].reduce((s,x)=>s+Number(x),0),total=(Math.floor(v/1000)-Number(w[0])-Number(w[1])-Number(w[2])+W)%W;T.push([w,total,d]);}}
for(let v of A[L])back(L,v,"");return T.sort((a,b)=>a[1]-b[1]||a[0].localeCompare(b[0]));
};
function scan(rows,lo,hi,top,onGroup){
const primes=[];for(let p=13;p<=top;p+=2){let yes=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){yes=false;break;}if(yes)primes.push(p);}
const wheel=primes.filter(p=>p<=29), block=primes.filter(p=>p>=41), J=31*37;
const masks=rows.map(([w,s])=>{let N=2*s%1155;if(!(N%2))N+=1155;let o=[N];for(let g of w)o.push(o.at(-1)+2*+g);return o;});
const todo=new Set(masks.map((_,i)=>i)),groups=[];while(todo.size){let S=[[...todo][0]];todo.delete(S[0]);for(let i of S)for(let j of [...todo])if(S.length<31&&masks[i].filter(o=>masks[j].includes(o)).length>=12){S.push(j);todo.delete(j);}groups.push(S);}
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
function classify(G){
function least(n){if(n%2===0)return 2;for(let d=3;d*d<=n;d+=2)if(n%d===0)return d;return 0;}
const composites=[],allPrime=[];
for(let [Ns,[w,s]] of G.flatMap(g=>g.live)){
 const N=Number(Ns),A=[N];for(const d of w)A.push(A.at(-1)+2*+d);
 let z=0,off=0;for(const v of A){let d=least(v);if(d&&(z===0||d<z)){z=d;off=v-N;}}
 if(z){composites.push([Ns,w,s,z,off,(N+off)/z]);continue;}
 let E=[];for(let v=N+2;v<A.at(-1);v+=2)if(!A.includes(v)&&!least(v))E.push(v);
 allPrime.push([Ns,w,s,E]);
}
return {composites,allPrime};
}
let byLane=[0,1,2].map(r=>catalog(9,r));if(JSON.stringify(byLane.map(r=>r.length))!=="[2718,2,0]")throw Error("catalog");let C=byLane.flat();
for(const p of [13,17,19,23]){C=C.filter(([w])=>{let x=0,O=[0];for(const d of w)O.push(x+=2*+d);return new Set(O.map(v=>v%p)).size<p;});if(C.length!==2720)throw Error("admissibility");}
const G=scan(C,10008n,10000000000n,3000,()=>{});
if(G.length!==184||G.reduce((x,g)=>x+g.classes,0)!==18754993||G.reduce((x,g)=>x+g.afterTwo,0)!==45015465)throw Error("phase counts");
const R=classify(G);
if(R.composites.length!==1709||new Set(G.flatMap(g=>g.live).map(x=>x[0])).size!==1419||Math.max(...R.composites.map(x=>x[3]))!==90001)throw Error("composites");
if(JSON.stringify(R.allPrime)!==JSON.stringify([["1311466727","373215181518",16,[]],["253607009","939993996339",97,[253607083,253607149]],["3635064053","996993999399",349,[3635064079,3635064091,3635064109,3635064229]],["5288335729","923732184878",377,[5288335831,5288335847]],["390343","267818762678",554,[390353,390367,390413,390419]],["390343","878187626784",554,[390347,390353,390367,390413,390419]],["390347","678187626784",556,[390353,390367,390413,390419]],["390353","378187626784",559,[390367,390413,390419]],["390359","781876267848",562,[390367,390413,390419,390491,390493,390499]],["6762545771","996933699399",568,[6762545899]],["471663019","984876267818",722,[471663029,471663043,471663083,471663089,471663131]],["1803445081","333933699396",758,[1803445139,1803445207]],["32917","848762678489",866,[32939,32969,32993,33023,33049]],["8000327861","678487626781",1033,[8000327869,8000327917,8000327939,8000327963,8000327989]]]))throw Error("prime and adjacency data");
let small=[];for(let n=3;n<=20000;n+=2){let b=true;for(let d=3;d*d<=n;d+=2)if(n%d===0){b=false;break;}if(b)small.push(n);}
const gg=small.slice(1).map((p,i)=>(p-small[i])/2);let max=0,first=null;
for(let i=0;small[i]<=10007;i++)for(let n=1;i+n+2<gg.length;n++){
let g=gg.slice(i,i+n+3);if(g.some(v=>v>9))break;
for(let j=0;j<3;j++)g=g.slice(1).map((x,k)=>Math.abs(x-g[k]));
if(g.some(v=>v<=0||v%3))break;
if(n>max){max=n;first=small[i];}
}

if(max!==4||first!==937)throw Error("small controls");
```
