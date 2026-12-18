# A ten-return window pins one order among 15,335 long-bank survivors

Apply the [fixed multiset order test](https://github.com/eliottcassidy2000/math/blob/2354ede905e9ace247b385c474b3af45089fb8ac/research/riemann-gilbreath-hub-reentry-exact-multiset-order-fibers.md) to the [forced ten-window at thirteen](https://github.com/eliottcassidy2000/math/blob/4c21cf86613af4289561e3e6e9127f4a4da7ab11/research/gilbreath-hub-reentry-forced-interior-window.md).

Fix the multiset of the witness `72,6,29,72,48,103,15,75,86,87,84,32,0`. Of 13!/2 = 3,113,510,400 distinct orders, 15,335 pass the depth-thirteen bank. Of those, exactly **one** has a passing ten-return window: the displayed witness, at zero-based start 2. The unique minimum short bank selecting that word within the 15,335 is **307,359,419**. Prior work excludes every other window start independently of the multiset.

Omitting 307 or 359 from the entire short bank leaves four or two orders respectively, so those primes are compulsory even with a larger bank. Omitting 419 still leaves only the target order. In that case the minimum is four primes, and the four banks are:
- 257,307,331,359
- 257,307,337,359
- 257,307,359,389
- 293,307,331,359

By contrast, the named fifteen-return witness `37,96,0,2,84,99,18,26,90,95,1,0,84,0,0` has 386 distinct passing orders in its multiset, and none can pass the ten-window test by the general placement exclusion. All tests are depth-selected wheel tests, not actual prime runs.

## Exact replay

Generate `O` in the [mixed-radix basis](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md). At a partial ordering, reserve the remaining counts of each word and filter each prime's whole-horizon phase rows; the slot with fewest possible remaining letters is chosen next. Duplicate letters are not labelled. To test smaller banks, encode each short guard as a mask of the 15,334 competing orders that pass it and intersect the masks. A zero intersection means the witness is uniquely selected. Primes with a full phase row can be removed before the search; beyond 180m+1 every prime is automatic.

```js
function boxes(m,O){
let P=[];for(let p=2;p<=180*m+1;p++)if(P.every(q=>p%q))P.push(p);
return P.filter(p=>p>13).flatMap(p=>{
const R=Array(p).fill(0n);
for(let w=0;w<108;w++){const bad=new Uint8Array(p);for(const o of O[w])bad[(p-o%p)%p]=1;for(let r=0;r<p;r++)if(!bad[r])R[r]|=1n<<BigInt(w);}
const rows=R.map((_,r)=>Array.from({length:m},(_,j)=>R[(r+60060*j)%p])).filter(row=>row.every(Boolean));
return rows.length?[[p,rows]]:[];
});}
function disjoint(A,B){return !A.some(a=>B.some(b=>a.every((x,i)=>x&b[i])));}

function fiberMRV(B,w){
const F=(1n<<108n)-1n,m=w.length,I=[...new Set(w)],n=I.length,all=(1<<n)-1,c=I.map(x=>w.filter(y=>y===x).length),Z=Array(m),out=[],calls=Array(m+1).fill(0);
const a=B.filter(([,X])=>!X.some(r=>r.every(s=>s===F))).map(([p,X])=>[p,X.map(r=>r.map(s=>I.reduce((q,x,i)=>q|((s>>BigInt(x)&1n)?1<<i:0),0))).filter(r=>r.every(Boolean))]);
const pop=x=>{let j=0;for(;x;x&=x-1)j++;return j;};
function dfs(J,A,R){
 calls[m-J.length]++;
 if(!J.length){out.push(Z.map(i=>I[i]));return;}
 let best=-1,mask=0,size=n+1;
 for(const j of J){
  let s=R;
  for(const [,X] of A){let u=0;for(const r of X)u|=r[j];s&=u;if(!s)return;}
  const k=pop(s);if(k<size){best=j;mask=s;size=k;}
 }
 const K=J.filter(j=>j!==best);
 while(mask){const b=mask&-mask,i=31-Math.clz32(b);mask^=b;
  c[i]--; const Y=c[i]?R:R^b,T=[];let ok=true;
  for(const [p,X] of A){
    const L=X.filter(r=>(r[best]&b)&&K.every(j=>r[j]&Y));
    if(!L.length){ok=false;break;}
    if(!L.some(r=>K.every(j=>(r[j]&Y)===Y)))T.push([p,L]);
  }
  if(ok){Z[best]=i;dfs(K,T,Y);}c[i]++;
 }
}
if(a.every(([,r])=>r.length))dfs(Array.from({length:m},(_,j)=>j),a,all);
return {out,calls};
}
const F=(1n<<108n)-1n,w=[72,6,29,72,48,103,15,75,86,87,84,32,0];
const L=fiberMRV(boxes(13,O),w).out;
if(L.length!==15335||!L.some(row=>row.join()===w.join()))throw Error("long fiber");
const Q=L.filter(a=>a.join()!==w.join());
const S=boxes(10,O).filter(([,X])=>!X.some(r=>r.every(x=>x===F))).map(([p,X])=>{
 const ok=v=>X.some(r=>r.every((s,j)=>s&(1n<<BigInt(v[j+2]))));
 if(!ok(w))throw Error("witness");
 return [p,BigInt("0b"+Q.map(v=>ok(v)?"1":"0").reverse().join(""))];
});
const U=(1n<<BigInt(Q.length))-1n,meet=B=>B.reduce((x,[p,s])=>x&s,U);
function banks(S,k){
 const out=[];function go(i,h,M,A){if(!h){if(!M)out.push(A);return;}for(let j=i;j<=S.length-h;j++)go(j+1,h-1,M&S[j][1],[...A,S[j][0]]);}
 go(0,k,U,[]);return out;
}
if(meet(S)||banks(S,1).length||banks(S,2).length||JSON.stringify(banks(S,3))!=='[[307,359,419]]')throw Error("minimum");
const rest=S.filter(([p])=>p!==419);
if(JSON.stringify(banks(rest,4))!=='[[257,307,331,359],[257,307,337,359],[257,307,359,389],[293,307,331,359]]')throw Error("replacement");
const pop=x=>x.toString(2).split("1").length-1;
if([307,359,419].map(p=>1+pop(meet(S.filter(([q])=>q!==p)))).join()!=='4,2,1')throw Error("omission");
if(fiberMRV(boxes(15,O),[37,96,0,2,84,99,18,26,90,95,1,0,84,0,0]).out.length!==386)throw Error("fifteen");
```
