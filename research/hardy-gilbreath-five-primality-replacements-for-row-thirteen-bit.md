# Replacing the row-13 bit by one primality check: five exact locations

Keep the [eight wheel predicates and rows 1–12](https://github.com/eliottcassidy2000/abstract-structures/blob/922f84582a713795b392ac46e2cfabfaae7423d2/abstract-concepts/gilbreath-nine-wheel-predicates-thirteen-rows-full-binary-reset.md#addendum-one-bit-replaces-the-thirteenth-row) on the finite 8,192-gap panel, but do not read the later interior bit. Exactly five possible **one-site exact primality checks** through cut 84 replace that bit: cuts **11, 14, 20, 24, 28**. Each clears the wall through depth 83; the cited wheel-free binary reset already uses only twelve measured rows. No measured cell beyond row 12, exact gap, or extra prime anchor is needed.

The smallest single-site replacement is cut 11. The surviving reconstructed marks at that site on *bad* histories were exactly 329, 361, and 425. They admit no common prime divisor, so one individual divisibility predicate cannot serve as the extra test. In fact no single divisibility test anywhere through cut 84 suffices, even allowing any testing prime. The table gives the exact failure marks and the cheapest wheel replacements confined to that one site.

| Site | Bad reconstructed marks | Minimum individual predicates at the site | One minimum bank |
| ---: | :--- | ---: | :--- |
| 11 | 329, 361, 425 | 3 | 5, 7, 19 |
| 14 | 437, 469, 533 | 3 | 7, 13, 19 |
| 20 | 671, 703, 767 | 3 | 11, 13, 19 |
| 24 | 869, 901, 965 | 3 | 5, 11, 17 |
| 28 | 961, 993, 1025, 1057, 1089 | 4 | 3, 5, 7, 31 |

For every other location there is a bad tape that passes exact primality there and passes all eight original predicates. Ten tapes cover these 79 sites. Each exactly rejoins the actual depth-83 diagonal at append 85. At the five good locations, the tabulated set of possible failure marks agrees with the set realized by such splices. This proves both the upper checks and the lower bounds with the rest of the supplied colors included. At a given site, wheel replacement is an ordinary hitting set on the prime divisors of those marks (excluding equality). No optimality is asserted for combinations of added predicates at more than one site.

## Replay

This uses the [two backward supports](https://github.com/eliottcassidy2000/math/blob/7bfc41b13f409dca0dd3beaa6e8e587dee828aab/research/hardy-gilbreath-three-primality-sites-sharp-through-65.md), with only off-wall residues through depth 12 enforced. The final append-84 filter or exact append-85 splice retains the historical failure mark.

```js
(() => {
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=83, P=[3,5,7], actual=primePanel();
const subsets=(k)=>Array.from({length:512},(_,mask)=>Array.from({length:9},(_,i)=>i+1).filter(i=>mask&(1<<(i-1)))).filter(x=>x.length===k);
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};
const rejects=(p)=>P.some(q=>p!==q&&p%q===0);
function shapes(end,splice,m){
 const symbol=String.fromCharCode(40);
 const key=(f,b)=>String.fromCharCode(...f)+(b?symbol:"");
 const live=[new Map([[key([],false),{d:[],b:false}]])], edge=[null];
 let a=[];
 for(let n=1;n<=end;n++){
  a=step(a,actual[n-1]);const dest=new Map(), to=new Map();
  for(const [k,{d,b}] of live[n-1]) {
   const g=[];
   for(let u=a[0]%8||8;u<=36;u+=8){
    const f=step(d,u);
    if(f.some((x,j)=>j>0&&n!==j+1&&j<=12&&(x-a[j])%8))continue;
    const c=b||(n<=D+1&&f.at(-1)>1),l=key(f,c);
    if(!dest.has(l))dest.set(l,{d:f,b:c});g.push([u,l]);
   }
   if(g.length)to.set(k,g);
  }
  edge.push(to);live.push(dest);
 }
 let good=new Set([...live[end]].filter(([k,{d,b}])=>b&&(!splice||d.every((u,j)=>u===a[j]))).map(([k])=>k));
 const support=[];support[end]=good;
 for(let n=end;n>0;n--){
  const prev=new Set();
  for(const [k,links] of edge[n]) if(links.some(([,l])=>good.has(l))) prev.add(k);
  good=prev;support[n-1]=good;
 }
 return {good:support[m],edge,support};
}


const isPrime=Array.from({length:6200},(_,x)=>x>=2&&Array.from({length:Math.floor(Math.sqrt(x))-1},(_,i)=>i+2).every(p=>x%p)); 
function search(base, m, lo, maxExtra){
 const S=shapes(85,true,84),T=shapes(84,false,84);const last=Math.max(...Object.keys(base).map(Number));
 function witness(sh,m,bank){
  const fail=new Set(), lastTest=Math.max(last,...bank);
  function rec(n,k,p,tail){
   if(n===m)return sh.support[n].has(k)?tail:null;
   const z=n+"|"+k+"|"+(n<lastTest?p:0);if(fail.has(z))return null;
   for(const [u,l] of sh.edge[n+1].get(k)||[]){
    if(!sh.support[n+1].has(l))continue;
    const h=p+2*u;
    if(base[n+1]?.some(q=>h!==q&&h%q===0)||bank.includes(n+1)&&!isPrime[h])continue;
    const res=rec(n+1,l,h,tail.concat(u));if(res)return res;
   }
   fail.add(z);return null;
  }
  return rec(0,"",3,[]);
 }
 let inter=[],rest=[],sol=[];
 for(let k=1;k<=maxExtra;k++){
  const W=[], survivor=[], ambiguity=[],seen=new Set;
  function bankKey(xs){return xs.join(",");}
  function cover(t){
   let p=3, primes=[];for(let i=1;i<=m;i++){p+=2*t[i-1];if(isPrime[p])primes.push(i);}
   if(k===1)for(const i of primes)seen.add(bankKey([i]));
   else for(let i=0;i<primes.length;i++)for(let j=i+1;j<primes.length;j++)seen.add(bankKey([primes[i],primes[j]]));
  }
  function each(bank){
   const key=bankKey(bank);if(seen.has(key))return;
   const sp=witness(S,85,bank);
   if(sp){cover(sp);W.push(sp);}
   else if(witness(T,84,bank))ambiguity.push(bank);else survivor.push(bank);
  }
  if(k===1){for(let i=1;i<=m;i++)each([i]);}
  else{for(let i=1;i<=m;i++)for(let j=i+1;j<=m;j++)each([i,j]);}
  sol.push({k,survivor,ambiguity,n:W.length,covered:seen.size,W});
  if(survivor.length)break;
 }
 return sol;
}
const eight={5:[3],7:[3],8:[5,7],10:[3],12:[3,5],13:[3]};

const r=search(eight,84,1,1)[0];
if(r.covered!==79||r.n!==10||r.ambiguity.length||r.survivor.flat().join()!=="11,14,20,24,28")throw Error("wrong site census");
console.log({survivors:r.survivor,covered:r.covered,witnesses:r.n});
function exactMarks(base, m, lo, maxExtra){
 const S=shapes(85,true,84),T=shapes(84,false,84);const last=Math.max(...Object.keys(base).map(Number));
 function witness(sh,m,bank,target=0){
  const fail=new Set(), lastTest=Math.max(last,...bank);
  function rec(n,k,p,tail){
   if(n===m)return sh.support[n].has(k)?tail:null;
   const z=n+"|"+k+"|"+(n<lastTest?p:0);if(fail.has(z))return null;
   for(const [u,l] of sh.edge[n+1].get(k)||[]){
    if(!sh.support[n+1].has(l))continue;
    const h=p+2*u;
    if(base[n+1]?.some(q=>h!==q&&h%q===0)||bank.includes(n+1)&&(target?h!==target:!isPrime[h]))continue;
    const res=rec(n+1,l,h,tail.concat(u));if(res)return res;
   }
   fail.add(z);return null;
  }
  return rec(0,"",3,[]);
 }
 const res=[];
 for(const i of [11,14,20,24,28]){
  const p0=3+2*actual.slice(0,i).reduce((a,b)=>a+((b%8)||8),0);
  const vals=[];
  for(let z=p0;z<=3+72*i;z+=16){const a=!!witness(T,84,[i],z),b=!!witness(S,85,[i],z);if(a!==b)throw Error([i,z,a,b]);if(a)vals.push(z);}
  res.push([i,vals]);
 }
 return res;

}
console.log(exactMarks(eight,84,1,1));
})();
```
