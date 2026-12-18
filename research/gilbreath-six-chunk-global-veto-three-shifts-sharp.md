# Three marked shifts, not four, are necessary and sufficient

For the global six-chunk all-nine-address veto with extra prime bank {11,17,23}, the [previous four-shift certificate](https://github.com/eliottcassidy2000/math/blob/5c9bd969341de9948f568b0e2d7a39aa36efac0b/research/hardy-gilbreath-six-chunk-minimum-global-wheel-veto.md) can be shortened to exactly **three**: use shifts {0,42,294}. Shift 42 can be replaced by any other marked shift except 2 and the endpoints. No pair of the sixteen shifts works, even if both radix histograms are read at each shift.

For the upper bound, among the 1,229,045 candidates below 64^6 passing the prime bank and original wheel, one profile (19 words) covers all nine addresses when only shifts 0 and 294 are read. Splitting the 19 words by the joint histogram at 42 destroys full coverage. Directly taking the nine-address support of each third signature shows the same for all other third shifts except 2. For the lower bound there are explicit witnesses for every pair using actual six-chunk words (range [64^5,64^6)). Nine selected witness boards suffice to certify all 120 pairs without repeating the exhaustive scan. Each witness board is a list of nine starts, one for each address; each checks multiple pairs where possible.

```js
const H=[0,2,42,54,68,80,120,144,150,152,194,200,222,228,270,294];
const R=[449,659,1289,1814,2024,2654,3179,3389,4019], P=[11,17,23];
const Boards=[[20521839059,41073964499,19034568659,61950746579,25260406739,17780079059,52571776979,47846810579,37437476819],[61839979559,23067676199,64619371559,47680670759,59399651879,55424906279,63608145959,47720668199,56308989479],[32437306259,35138638739,56003704499,49950758579,21638592179,28404933299,28808721299,18763399859,41291363219],[64783686689,19031537729,24942580769,21640426529,28954367009,36135842849,35764660289,50890681409,47693789249],[21154360949,37030979189,46564885109,32744543189,27711665549,58511496149,28798000589,54989399669,65693230709],[41061261599,27127852319,40118061089,22127903519,39477403169,42224485409,56796187169,19990532129,28795863839],[59205854429,66872030429,41897142029,67679643389,36908052749,23657837309,37432946909,37983126749,34479928589],[67989178979,63203295359,42262653539,36201132689,23764912739,53556365969,59318060159,64830036839,33329569379],[61506212489,32087020169,28942937129,35320576649,65668204169,21880361609,45295568039,60727698599,21120556199]];
const hkey=(n,b)=>n.toString(b).split("").sort().join("");
const covered=new Set();
for(const B of Boards){
 if(B.length!==9||B.some((n,i)=>n<64**5||n>=64**6||n%4095!==R[i]||
  H.some(h=>[2,3,5,7,13,...P].some(p=>(n+h)%p===0))))throw Error("bad board");
 const A=H.filter(h=>[4,8].every(b=>new Set(B.map(n=>hkey(n+h,b))).size===1));
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)covered.add(A[i]+":"+A[j]);
}
if(covered.size!==120)throw Error("missing pair");
function key(n){
 let a=0;
 for(let x=n;x;x=Math.floor(x/4))a+=32**(x%4);
 for(let x=n;x;x=Math.floor(x/8))a+=2**20*16**(x%8);
 return a;
}
const L=8190*11*17, allow=P.map(p=>Array.from({length:p},(_,a)=>H.every(h=>(a+h)%p)));
const E=R.map(()=>[]);
for(let j=0;j<9;j++)for(let a=R[j]+(R[j]%2?0:4095);a<L;a+=8190)
 if(allow[0][a%11]&&allow[1][a%17])for(let n=a;n<64**6;n+=L)
  if(allow[2][n%23])E[j].push(n);
const M=new Map();
for(let j=0;j<9;j++)for(const n of E[j]){
 const k=key(n)+":"+key(n+294);M.set(k,(M.get(k)||0)|(1<<j));
}
const J=E.map(B=>B.filter(n=>M.get(key(n)+":"+key(n+294))===511));
if(E.flat().length!==1229045||J.flat().length!==19)throw Error("bad census");
for(const h of H.filter(h=>h!==0&&h!==294)){
 const N=new Map();
 for(let j=0;j<9;j++)for(const n of J[j]){
  const k=key(n+h);N.set(k,(N.get(k)||0)|(1<<j));
 }
 if([...N.values()].some(v=>v===511)!==(h===2))throw Error("bad third read");
}
```

This is a minimal read budget for the fixed prime bank and the all-nine coverage question. The witnesses pass the small-prime gates; they are not consecutive-prime blocks.
