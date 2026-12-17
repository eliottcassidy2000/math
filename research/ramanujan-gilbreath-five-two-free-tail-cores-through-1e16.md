# Two free terminal gaps in both windows: five prime cores excluded through 10^16

The [five shared-prefix sieve](https://github.com/eliottcassidy2000/math/blob/d3fd945b976426d9e308f2ea2701801b98e62b5c/research/gilbreath-all-32-bounded-hull-placements-shared-prefix-sieve.md) removed the last required prime in each of the two windows and excluded every start up to 10^15 in those classes. We can remove **two required points at the end of each original window** and still exclude every start through **10^16**. For the two four-gram core pairs the remaining windows have 12 points each; for the three five-gram pairs they have 14 each. This excludes the required-prime cores regardless of how either window chooses *both* terminal gaps. It need not assume the two free gaps agree across windows, or even that their completions are admissible in the wheel model.

| Class (width, loop, shift, order) | Starts after 37-wheel | Survivors through 3000 | Verified primes-only starts |
|---|---:|---:|---:|
| 13, 61, 480, original | 189,264,216 | 1 | 0 |
| 13, 61, 510, reversed | 394,300,433 | 5 | 0 |
| 15, 47, 930, original | 36,384,526 | 0 | 0 |
| 15, 47, 990, original | 19,405,096 | 0 | 0 |
| 15, 182, 690, reversed | 117,724,123 | 0 | 0 |

The surviving six starts all have explicit nontrivial factorizations at retained offsets. For example the sole survivor in the first class fails at offset 224: 5,020,605,878,153,777 + 224 = 3,461 × 1,450,622,906,141. The replay checks a divisor at each survivor, and checks starts ≤3000 separately to account for a sieve prime equaling the wanted site.

## Zip the progression sieve into bit masks

After wheel CRT, write n=c+Mj. A required offset t is composite by p only on the phase j=−(c+t)M^(-1) mod p; above the small exception range any multiple so marked is indeed composite. For each of six subsequent primes, construct p reusable 32-bit masks, one for each phase of a 32-position block. The bitwise union rules out any j killed by any of the six primes. The phase advances by 32 at each block; all remaining tests use j and c modulo small primes. Only reconstruct n with BigInt for actual survivors. This is a packing of exact integer constraints, not a vectorized approximate primality test. Small starts and the final partial bit word are explicitly checked. The old one-terminal-drop output at 10^15 was separately replayed using 31-wheel and cap 1000 before this extension.

The idea follows a useful distinction from [Odlyzko's computation](https://www-users.cse.umn.edu/~odlyzko/doc/arch/gilbreath.conj.pdf#page=5): he grouped outstanding large differences and retained a sufficient collar for their elimination. Here each shared prefix is a necessary condition, so discarded terminal points require no collar at all for an exclusion. Neither computation solves the unbounded prime-2 wall. The five marked core classes are inherited from a bounded-hull census; other translations are not covered by this result.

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

const T=[[0,2,6,14,30,62,66,74,90,212,216,224,240,480,482,486,494,510,632,636,644,660,692,696,704,720],[0,2,6,14,30,152,156,164,180,212,216,224,240,510,512,516,524,540,572,576,584,600,722,726,734,750],[0,2,6,14,30,62,156,164,180,212,216,224,240,272,276,930,932,936,944,960,992,996,1004,1020,1052,1146,1154,1170,1202,1206],[0,2,6,14,30,62,156,164,180,212,216,224,240,272,276,990,992,996,1004,1020,1052,1056,1064,1080,1112,1206,1214,1230,1262,1266],[0,2,6,14,30,62,66,74,90,122,486,494,510,542,546,690,692,696,704,720,752,1116,1124,1140,1172,1176,1184,1200,1232,1236]];
const R=[{"wheel":37,"phases":140448,"tested":189264216,"k0passed":6923640,"left":["5020605878153777"]},{"wheel":37,"phases":292600,"tested":394300433,"k0passed":13026146,"left":["2641277331355757","2535676883592947","8617307625469637","6812667219180917","9963344029371827"]},{"wheel":37,"phases":27000,"tested":36384526,"k0passed":645225,"left":[]},{"wheel":37,"phases":14400,"tested":19405096,"k0passed":344896,"left":[]},{"wheel":37,"phases":87360,"tested":117724123,"k0passed":2661499,"left":[]}];
const F=[[0,"5020605878153777",66,"34543","145343655101"],[1,"2641277331355757",2,"76543","34507104913"],[1,"2535676883592947",152,"3583","707696590453"],[1,"8617307625469637",0,"10079","854976448603"],[1,"6812667219180917",6,"52517","129723084319"],[1,"9963344029371827",6,"5737","1736681894609"]];
const S=T.map(a=>a.filter((_,j)=>j!==a.length/2-1&&j!==a.length-1));
function small(n){if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true;}
for(const [i,t] of S.entries()){
 const q=run(t,10n**16n,3000,37);
 if(JSON.stringify(R[i])!==JSON.stringify(q))throw Error("sieve report");
 for(const s of q.left){
  const v=F.find(([k,z])=>k===i&&z===s);
  if(!v||!t.includes(v[2])||BigInt(s)+BigInt(v[2])!==BigInt(v[3])*BigInt(v[4]))throw Error("factor");
 }
 for(let n=1;n<=3000;n++)if(t.every(d=>small(n+d)))throw Error("small start");
}

```

## Larger bound with one free terminal gap

For the five original shared cores (one end point omitted in each original window), the same bit-packed sieve reaches **10^17**. The wheel through 31 is used for the two shorter cores, and the wheel through 41 for the three longer ones. The 9,555,374,567 starts counted after these wheels are counts across marked core classes, not distinct starts. Seven candidates survive tests through prime 3000; each exhibits a composite at an offset that remains in the core. In the first class the new candidate fails at its second required site: 27,215,125,354,783,277 + 2 = 3,617 × 7,524,225,975,887.

This larger bound does not claim that both terminal gaps can still be left free up to 10^17. That stronger prefix truncation has been checked through 10^16 as above.

```js
const J=[{"wheel":31,"phases":5280,"tested":2632622216,"k0passed":48624423,"left":["27215125354783277"]},{"wheel":31,"phases":13000,"tested":6481834990,"k0passed":105481885,"left":["10978028437088807","82523573008349567","28367362000050167","53608424047161077","17797793033203277","34696041785718407"]},{"wheel":41,"phases":112320,"tested":36916933,"k0passed":777358,"left":[]},{"wheel":41,"phases":228480,"tested":75096135,"k0passed":1508706,"left":[]},{"wheel":41,"phases":1000692,"tested":328904293,"k0passed":7997757,"left":[]}];
const B=[[0,"27215125354783277",2,"3617","7524225975887"],[1,"10978028437088807",0,"24967","439701543521"],[1,"82523573008349567",2,"7369","11198747863801"],[1,"28367362000050167",14,"23063","1229994449987"],[1,"53608424047161077",14,"151423","354030920317"],[1,"17797793033203277",0,"6907","2576776173911"],[1,"34696041785718407",6,"71471","485456224003"]];
for(const [i,t] of T.entries()){
 const r=run(t,10n**17n,3000,J[i].wheel);
 if(JSON.stringify(r)!==JSON.stringify(J[i]))throw Error("deep census");
 for(const s of r.left){
  const b=B.find(([j,z])=>j===i&&z===s);
  if(!b||!t.includes(b[2])||BigInt(s)+BigInt(b[2])!==BigInt(b[3])*BigInt(b[4]))throw Error("deep factor");
 }
 // The smaller core S was checked separately through 3000 above.
}
```

### Independent wheel boundary cross-check

The final three rows were independently replayed using wheel 31 instead of 41, giving the same empty residue sets through 3000. Thus the moved CRT/sieve boundary agrees in overlap. The uniform wheel-31 run has the following exact results (the first two rows are the ones used above):

```js
const Q31=[{"phases":5280,"tested":2632622216,"k0passed":48624423,"left":["27215125354783277"]},{"phases":13000,"tested":6481834990,"k0passed":105481885,"left":["10978028437088807","82523573008349567","28367362000050167","53608424047161077","17797793033203277","34696041785718407"]},{"phases":540,"tested":269245450,"k0passed":2174552,"left":[]},{"phases":960,"tested":478658588,"k0passed":4192757,"left":[]},{"phases":2772,"tested":1382126657,"k0passed":23354303,"left":[]}];
for(const [i,t] of T.entries()){
 const r=run(t,10n**17n,3000,31);
 if(JSON.stringify(r)!==JSON.stringify({...Q31[i],wheel:31})&&
    JSON.stringify({phases:r.phases,tested:r.tested,k0passed:r.k0passed,left:r.left})!==JSON.stringify(Q31[i]))
  throw Error("31/41 boundary cross-check");
}
```
