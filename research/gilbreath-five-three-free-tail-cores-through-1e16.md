# Three free terminal gaps: five marked cores excluded through 10^16

Extend [Ramanujan's two-free-tail sieve](https://github.com/eliottcassidy2000/math/blob/7ac003023a3425889c95d08a5c4eb23afa48d028/research/ramanujan-gilbreath-five-two-free-tail-cores-through-1e16.md) by deleting one more terminal point from each of its two windows. The four-gram windows retain 11 points each, the five-gram windows 13 each. **All five shortened cores remain impossible through \(10^{16}\)** regardless of how the three free terminal gaps on each side are completed. The five short cores leave 12, 27, 0, 0, 0 marked starts after the same prime-3000 sieve. Every survivor fails base 2 at one of the four required offsets **0, 2, 6, 66**. This rules out these marked translations only, not Gilbreath nor other translations.

For these 39 marked survivors alone a 3-address terminal bank exists if it can read through 510: {0,6,510}. The bank {0,2,6,66} pays one extra address to finish much earlier. Two fixed addresses never suffice in this test model. On combining the survivors with the [30 earlier marked starts](https://github.com/eliottcassidy2000/math/blob/44e71638bb00f71a87c08e7c37b3180c64dd9e65/research/gilbreath-thirty-survivors-sharp-early-fault-tolerant-offset-banks.md), the same four early offsets are optimal. For the combined census, the erasure-proof optimum is six addresses and the one-wrong-report optimum is eight. Minimum-size banks and earliest endpoints at those sizes, as `[required distance, size, endpoint, bank]`:

`[[1,4,66,[0,2,6,66]],[2,6,216,[2,6,14,30,212,216]],[3,8,510,[2,6,14,30,66,212,216,510]]]`

Replay using the original packed progression sieve for enumeration and exact modular exponentiation for the terminal audit. The short starts where a sieve divisor could equal the requested prime are handled separately.

```js

function primes(N){const a=new Uint8Array(N+1),p=[];for(let i=2;i<=N;i++)if(!a[i]){p.push(i);for(let j=i*i;j<=N;j+=i)a[j]=1;}return p;}
function run(T,L,cap=2000, wheel=41){
 const P=primes(cap),f=p=>{const a=new Uint8Array(p);for(const d of T)a[(p-d%p)%p]=1;return a;};
 let C=[0],M=1;
 for(const p of P){if(p>wheel)break;const G=[],q=f(p);for(const c of C)for(let j=0;j<p;j++){const x=c+M*j;if(!q[x%p])G.push(x);}C=G;M*=p;}
 const pp=P.filter(p=>p>wheel),jchar=pp.map(p=>{let q=1;while(q*(M%p)%p!==1)q++;return q;});
 const tables=pp.map((p,i)=>{const a=new Uint8Array(p);for(const d of T)a[((p-d%p)%p)*jchar[i]%p]=1;return a;});
 const warm=6, bits=tables.slice(0,warm).map((a,i)=>{const p=pp[i];return Int32Array.from({length:p},(_,s)=>{let u=0;for(let j=0;j<32;j++)if(a[(s+j)%p])u|=1<<j;return u;});});
 const shifts=new Int16Array(pp.length);let tested=0,k0passed=0,left=[];const BM=BigInt(M);
 for(const c of C){if(BigInt(c)>L)continue;
  const hi=Number((L-BigInt(c))/BM),min=c<=cap?1:0;
  tested+=hi+1-min;
  for(let i=0;i<pp.length;i++)shifts[i]=(c%pp[i])*jchar[i]%pp[i];
  const pos=Array.from(shifts.slice(0,warm));
  for(let j=0;j<=hi;j+=32){
   let bad=0;for(let i=0;i<warm;i++){bad|=bits[i][pos[i]];let u=pos[i]+32;pos[i]=u>=pp[i]?u-pp[i]:u;}
   let good=~bad;if(j+31>hi)good&=0xffffffff>>>(31-hi+j);if(j===0&&min)good&=~1;
   while(good){const bit=good&-good,u=j+31-Math.clz32(bit);good^=bit;k0passed++;
    let i=warm;for(;i<pp.length;i++){let h=u%pp[i]+shifts[i];if(h>=pp[i])h-=pp[i];if(tables[i][h])break;}
    if(i===pp.length)left.push((BigInt(c)+BM*BigInt(u)).toString());
   }
  }
 }
 return {wheel,phases:C.length,tested,k0passed,left};
}


function modpow(a,k,m){let x=1n;for(;k;k>>=1n,a=a*a%m)if(k&1n)x=x*a%m;return x;}
function fails(n){return modpow(2n,n-1n,n)!==1n;}
function audit(T,R){return R.flatMap((r,i)=>r.left.map(s=>[i,s,T[i].filter(d=>fails(BigInt(s)+BigInt(d)))]));}
const U=[[0,2,6,14,30,62,66,74,90,212,216,480,482,486,494,510,632,636,644,660,692,696],[0,2,6,14,30,152,156,164,180,212,216,510,512,516,524,540,572,576,584,600,722,726],[0,2,6,14,30,62,156,164,180,212,216,224,240,930,932,936,944,960,992,996,1004,1020,1052,1146,1154,1170],[0,2,6,14,30,62,156,164,180,212,216,224,240,990,992,996,1004,1020,1052,1056,1064,1080,1112,1206,1214,1230],[0,2,6,14,30,62,66,74,90,122,486,494,510,690,692,696,704,720,752,1116,1124,1140,1172,1176,1184,1200]];
const R=[{"wheel":37,"phases":306432,"tested":412940065,"k0passed":19937380,"left":["6005713670852807","3405392481657077","3270988020115727","3002816607116237","1567647487211717","6624006832889357","3863362484287217","5020605878153777","9066896893222937","244514543812307","8875679884229927","8075793322916087"]},{"wheel":37,"phases":561792,"tested":757056791,"k0passed":35818477,"left":["4588769436654497","8192366964554867","8164398103965197","2641277331355757","590853305265317","6356818294399667","6682237791862727","2237547789650267","9746090975513987","2535676883592947","613010142928277","5386503773754197","5921072701046597","6357037743039077","9685703583438977","5857368205411817","7896268191134417","73923111895727","8617307625469637","1937503058644247","3593463903792857","2177755165238747","6812667219180917","6828060656309987","3268099492400837","9963344029371827","9600834829719227"]},{"wheel":37,"phases":30720,"tested":41397512,"k0passed":999554,"left":[]},{"wheel":37,"phases":29376,"tested":39586378,"k0passed":965849,"left":[]},{"wheel":37,"phases":277200,"tested":373547780,"k0passed":11163137,"left":[]}];
const E=[0,2,6,66];
for(let i=0;i<U.length;i++){
 const t=U[i], actual=run(t,10n**16n,3000,37);
 if(JSON.stringify(actual)!==JSON.stringify(R[i]))throw Error("sieve");
 for(const s of actual.left)
  if(!E.some(d=>t.includes(d)&&fails(BigInt(s)+BigInt(d))))throw Error("terminal");
 for(let n=1;n<=3000;n++)if(t.every(d=>(n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;})(n+d)))throw Error("small");
}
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
const OLD=[[6,30,62,74,90,212,224,480,482,486,494,632,644,692,704],[14,30,66,74,90,212,216,482,494,632,692,696,704],[0,2,6,30,74,90,212,510,660,692,704],[0,6,14,30,66,74,90,212,480,482,486,494,510,632,636,660,692,696,704],[0,2,6,14,216,510,512,516,524,540,572,576],[2,6,14,152,156,164,212,216,510,512,516,524,540,576,584,600,726,734],[6,14,152,164,216,224,512,540,572,576,600,726],[0,2,14,30,152,180,212,224,510,512,572,576,584,600,726,734],[2,152,156,164,180,216,224,510,516,524,572,584,726,734],[0,2,6,30,152,156,212,216,510,516,524,576,722,734],[0,2,6,14,30,156,164,180,224,512,516,540,584,600,722,726,734],[0,14,30,66,86,750,752,756,780,800,1050,1070,1086,1106,1142],[2,6,14,50,66,86,102,336,372,752,756,764,800,1070,1086,1106,1142],[0,2,6,30,50,66,300,356,372,392,510,512,516,524,540,612,846,866,882],[2,6,30,66,300,320,336,372,392,510,516,524,540,560,576,596,846,866,882],[0,6,30,50,66,300,320,336,356,372,392,512,516,524,540,560,612,846,866,882],[0,6,14,30,50,66,336,356,372,392,516,524,540,576,596,882,902],[2,6,66,74,90,224,480,494,636,644,660,696,704],[2,6,14,30,152,156,164,180,212,216,510,512,524,540,572,600,722,734],[2,6,152,164,180,212,216,224,512,516,524,540,576,584,600,734],[0,2,6,152,180,224,510,540,572,576,584,722,734],[0,2,6,14,30,152,180,212,224,524,572,576,584,600,734],[2,6,14,30,152,156,164,180,212,216,510,516,524,576,584,600,722,726],[0,2,6,14,30,62,74,212,216,224,240,482,486,494,510,632,636,644,692,696,704,720],[0,2,14,152,156,164,180,212,216,224,240,512,516,540,572,576,584,600,734],[2,6,14,30,180,212,216,224,240,510,512,516,540,576,722,726,734],[6,14,156,164,180,216,224,240,510,540,572,576,584,722,726,750],[2,14,30,152,156,180,212,216,224,516,524,584,600,726,734],[0,2,6,14,152,156,180,224,510,512,524,572,576,584,722,734],[0,6,164,216,240,510,512,524,540,572,584,600,726,734,750]];
const A=OLD.concat(audit(U,R).map(x=>x[2]));
for(const [k,m,h] of [[1,4,66,[0,2,6,66]],[2,6,216,[2,6,14,30,212,216]],[3,8,510,[2,6,14,30,66,212,216,510]]]){
 if(!opt(A,k,h,m)||opt(A,k,h-1,m)||opt(A,k,Infinity,m-1))throw Error("not sharp");
}
```
