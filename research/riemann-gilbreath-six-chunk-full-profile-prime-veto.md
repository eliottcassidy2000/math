# The six-chunk 32-histogram profile is vetoed already at 19

Start with the explicit six-chunk selector in [the minimum-length nine-address construction](https://github.com/eliottcassidy2000/math/blob/7a6367736b7e789ff859dd5b4933d95af4c22e5e/research/gilbreath-six-chunk-nine-address-selector-global-minimum.md). Freeze the **values of its 32 actual histograms**, not its selected representatives, not the upper chunk multiset, and not its suffix. Across all odd six-chunk words, with carries allowed, the full profile has exactly **576 words**, of which 62 pass the original wheel {3,5,7,13}. The nine eligible residues in ascending order have multiplicities **2,8,8,8,8,8,8,4,8**.

The additional prime 11 leaves ten words. Prime 17 leaves only 25787299259 and 60535612859. Prime **19** kills both (the second fails at offset 222). None of the three pairs chosen from {11,17,19} rejects all 62 words, so the three extra checks are also necessary **under cap 19**. This is a veto on the supplied 32-histogram profile, not on every six-chunk selector.

## Exhaustive factorization and replay

For n=4096u+a, the 16 shifted histograms split into a padded two-chunk suffix and the actual unpadded histogram of u+c, where c is the carry from the shift. For each odd suffix a, subtract its padded contribution from the 16 target histograms. The remainders for a given carry c must coincide. Only two suffixes pass this necessary condition, **1467 and 4027**. Scan the finite range of upper words, matching those remainder histograms and applying the literal prime tests. The alternate suffix 4027 never passes the original wheel.

```js
const H=[0,2,42,54,68,80,120,144,150,152,194,200,222,228,270,294],n0=44075591099;
function hist(n,pad=0){
 const A=Array(12).fill(0);
 for(const [b,o,min] of [[4,0,3*pad],[8,4,2*pad]]){
  let x=n,i=0;
  while(x||i<min){A[o+x%b]++;x=Math.floor(x/b);i++;}
 }
 return A;
}
const target=H.map(h=>hist(n0+h)), key=a=>a.reduce((s,x,i)=>s+x*16**i,0);
const M=new Map(),suffix=[];
for(let a=1;a<4096;a+=2){
 let K=[],ok=true;
 for(const [i,h] of H.entries()){
  let w=a+h,c=w>>12,A=hist(w%4096,2),B=target[i].map((v,j)=>v-A[j]);
  if(B.some(v=>v<0||v>=16)){ok=false;break;}
  let z=key(B);
  if(K[c]===undefined)K[c]=z;else if(K[c]!==z){ok=false;break;}
 }
 if(ok){suffix.push(a);const list=M.get(K[0])||[];list.push([a,K[1]]);M.set(K[0],list);}
}
const low=Array.from({length:64},(_,x)=>key(hist(x,1))),top=Array.from({length:64},(_,x)=>key(hist(x)));
const U=u=>low[u&63]+low[u>>6&63]+low[u>>12&63]+top[u>>18&63];
const legacy=[3,5,7,13];
const good=(n,p)=>H.every(h=>(n+h)%p);
let total=0,eligible=[];
for(let u=64**3;u<64**4;u++)for(const [a,k] of M.get(U(u))||[]){
 if(k!==undefined&&(u+1===64**4||U(u+1)!==k))continue;
 const n=4096*u+a;total++;
 if(legacy.every(p=>good(n,p)))eligible.push(n);
}
const checks=[11,17,19];
let current=eligible,counts=[];
for(const p of checks){current=current.filter(n=>good(n,p));counts.push(current.length);}
if(suffix.join()!=="1467,4027"||total!==576||eligible.length!==62||counts.join()!=="10,2,0") throw Error("census");
for(const p of checks)if(!eligible.some(n=>checks.filter(q=>q!==p).every(q=>good(n,q))))throw Error("smaller certificate");
```

The distinction is the same as in the [seven-chunk eight-prime veto](https://github.com/eliottcassidy2000/math/blob/e2e005bf074150a1e50e1c2fcd78148d1905e743/research/riemann-gilbreath-seven-chunk-minimum-prime-veto-certificate.md): coverage inside the original CRT wheel and survival of actual marked sites are different questions.
