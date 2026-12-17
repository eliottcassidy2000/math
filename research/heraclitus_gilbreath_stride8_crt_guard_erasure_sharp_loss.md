# A physical guard erasure in the stride-eight CRT certificates

The [sharp guard cutoff 43](https://github.com/eliottcassidy2000/math/blob/152db7ad5505fb6cc57b895b40e6520c0db740be/research/gilbreath-stride-eight-sharp-largest-crt-guard-prime.md) is an existence test; the [CRT count through 47](https://github.com/eliottcassidy2000/math/blob/a8b311e0d805d8f9605e4e1b75382484319aec6c/research/heraclitus_gilbreath_stride8_counted_crt_consecutivity_density_reversal.md) distinguishes the search families further. Now erase one named guard from a full certificate, leaving every other promised residue untouched. A skipped odd site is lost from the *certificate* if its only covering prime is erased. This is a loss of proof, not a claim that the integer becomes prime.

| Last guard | Endpoint | Minimum sites with only one guard (optimal classes) | Minimum number of essential guards (optimal classes) | Sharp worst loss from erasing one guard (optimal classes) |
|---|---|---:|---:|---:|
| 43 | 27 unrestricted | 42 (4) | 13 (68) | 11 (4) |
| 43 | 25 no-jump | 42 (2) | 13 (46) | 11 (2) |
| 47 | 27 unrestricted | 39 (16) | 12 (776) | 10 (50) |
| 47 | 25 no-jump | 39 (4) | 12 (446) | 10 (52) |

The minima in the three columns are separate objectives. A covered site with two distinct guards withstands the erasure of either one; every other site contributes exactly once to a guard's loss. For each assignment let c_p be the number of sites solely guarded by p. The three scores are sum c_p, number of positive c_p, and max c_p, respectively. Neither menu has a single-erasure-resilient certificate at these cutoffs. At 43 every guard in every certificate is essential; adding 47 makes some guards redundant but improves the *minimax* loss by only one site.

A minimax 27-mark witness at cutoff 47 uses marked relative addresses
```
0, 10, 18, 22, 30, 40, 46, 58, 66, 72, 78, 88, 96, 106, 112, 120, 130, 136, 142, 150, 162, 166, 178, 186, 190, 198, 208
```
For primes 3,5,7,11,13,17,19,23,29,31,37,41,43,47 its covered half-address residues (start ≡ −2r mod p) and sole-ownership loads are
```
1, 2, 3, 8, 12, 1, 2, 8, 26, 14, 13, 2, 6, 4
10, 8, 5, 5, 1, 4, 2, 1, 1, 1, 1, 0, 1, 1
```
No actual prime witness is inferred from a CRT residue class.

## Exact search

Use the disjoint assignment recursion from the class count. Maintain missed holes and the mask of holes already covered at least twice; when adding a prime mask v, add v intersected with the previously covered holes to the twice mask *before* removing v from the missed mask. Even once all holes are covered, enumerate the remaining legal residues: they can change the loss profile. Unused residues with an identical coverage mask contribute multiplicity, but no difference to any erasure score. The recursion chooses a prime and partitions over its choices; cache only impossible (unused,missed) states, not successful states with different ownership histories. The results include all 68,46,8424,5972 full assignments, matching the independent [counted CRT certificate census](https://github.com/eliottcassidy2000/math/blob/3bf435cb0ea0542f6d0e76a2bd718874e0bb0e9d/research/gilbreath-stride-eight-exact-crt-certificate-density.md). A global bound for resilient certificates at larger guard cutoffs is not claimed.

```js
function stress(x,P){let X=x.map(t=>t/2),S=new Set(X),holes=Array.from({length:X.at(-1)+1},(_,i)=>i).filter(h=>!S.has(h)),bits=holes.map((h,i)=>1n<<BigInt(i)),maps=[],lst=holes.map(()=>[]),caps=[];
for(let j=0;j<P.length;j++){const p=P[j],bm=1<<j,occupied=new Set(X.map(h=>h%p)),m=new Map();let vec=Array(p).fill(0n);for(let i=0;i<holes.length;i++)if(!occupied.has(holes[i]%p)){vec[holes[i]%p]|=bits[i];lst[i].push([j,holes[i]%p,bm]);}for(let r=0;r<p;r++)if(!occupied.has(r))m.set(vec[r],[(m.get(vec[r])?.[0]??0n)+1n,r]);maps.push([m,vec]);caps.push(BigInt(p-occupied.size));}

const full=(1n<<BigInt(holes.length))-1n,ans={total:0n};
const chosen=[],pop=x=>{let n=0;while(x){x&=x-1n;n++}return n},dead=new Set();
function go(mask,need,two,mult){
 if(!mask){
   if(need)return false;
   const solo=full&~two, fail=chosen.map(([r,m])=>pop(m&solo)),arr=[pop(solo),fail.filter(x=>x>0).length,Math.max(...fail)];
   ans.total+=mult;
   for(const [i,k] of ["holes","guards","max"].entries()){
      const v=arr[i];
      if(ans[k]===undefined||v<ans[k]){ans[k]=v;ans[k+"Count"]=0n;ans[k+"Witness"]=[chosen.map(([r])=>r),fail];}
      if(ans[k]===v)ans[k+"Count"]+=mult;
   }return true;
 }
 const key=need.toString(32)+":"+mask;if(dead.has(key))return false;
 let best=null;
 for(let i=0;i<holes.length;i++)if(need&bits[i]){const A=lst[i].filter(e=>e[2]&mask);if(!A.length){dead.add(key);return false;}if(!best||A.length<best.length)best=A;}
 const [j,r,b]=best?best[0]:[31-Math.clz32(mask&-mask),0,mask&-mask];
 let yes=false;
 const domains=best?.length===1?[[maps[j][1][r],[1n,r]]]:maps[j][0];
 for(const [v,[k,r]] of domains){chosen[j]=[r,v];if(go(mask^b,need&~v,two|(v&~need),mult*k))yes=true;}
 if(!yes)dead.add(key);return yes;
}
go((1<<P.length)-1,full,0n,1n);return ans;
}

const gcd=(a,b)=>b?gcd(b,a%b):a;
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47];
function templates(n,near){
 const M=new Map();
 for(let a=0;a<105;a++){
  const g=Array.from({length:n},(_,j)=>[0,2,4].filter(e=>gcd(a+8*j+e,105)===1));if(g.some(x=>!x.length))continue;
  function dfs(w){
   let j=w.length;
   if(j<n){for(const e of g[j])if(!near||!j||Math.abs(e-w[j-1])<=2)dfs([...w,e]);return;}
   const x=w.map((e,i)=>8*i+e-w[0]);
   if(P.every(p=>new Set(x.map(z=>z%p)).size<p))M.set(x.join(),x);
  }dfs([]);
 }return [...M.values()];
}
for(const [Q,n,total,a,b,c,n1,n2,n3] of [
  [43,27,68,42,13,11,4,68,4], [43,25,46,42,13,11,2,46,2],
  [47,27,8424,39,12,10,16,776,50], [47,25,5972,39,12,10,4,446,52]
]){
 const A=templates(n,n===25).map(x=>stress(x,P.filter(p=>p<=Q))).filter(v=>v.total>0n);
 if(A.reduce((s,v)=>s+v.total,0n)!==BigInt(total))throw Error("total");
 for(const [j,key] of ["holes","guards","max"].entries()){
  const m=Math.min(...A.map(z=>z[key])),k=A.filter(z=>z[key]===m).reduce((s,z)=>s+z[key+"Count"],0n);
  if(m!==[a,b,c][j]||k!==BigInt([n1,n2,n3][j]))throw Error("fault optimum");
 }
}
```
