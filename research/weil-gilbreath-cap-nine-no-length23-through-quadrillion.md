# Cap-nine depth-three ceiling falls to 22 below a quadrillion

Let (g_i=(p_{i+1}-p_i)/2) for consecutive odd primes, and let (D) take forward absolute differences. If (p_i\le10^{15}), there cannot be **23 consecutive strictly positive multiples of three** in (D^3g) starting at (i) with every participating half-gap at most nine. Thus the finite ceiling is 22; attainment is not asserted.

This uses the [length-24 replay](https://github.com/eliottcassidy2000/math/blob/0607e2f2d45eb4d8c2e4bf117a3935f379616d65/research/weil-gilbreath-cap-nine-no-length24-through-quadrillion.md) with one fewer append. The [three-lane wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/c7498d876d22b8edb768f9b46cc3ed1e6b052e29/abstract-concepts/gilbreath-depth-three-positive-cap-nine-wheel-cutoff.md) gives maxima 9 and 6 for the other two lanes at starts above 41. In the remaining lane, record the terminal half-coordinate modulo 1155, the last three half-gaps and their second difference. Appending produces a strictly positive multiple of three exactly when the new second difference shares the old residue mod 3 and differs as an integer. Checking backward from the twenty-third append yields 188 marked words, each with 26 gaps and 27 selected sites.

| First rejection or sieve stage | Count |
| --- | ---: |
| Marked words modulo 1155 | 188 |
| Words excluded modulo 13 | 116 |
| Further words excluded modulo 17 | 4 |
| Remaining words, admissible at all primes | 68 |
| Word/phase pairs after CRT through 41, before fixing parity | 32,466,004 |
| Marked odd starts in (41, 10^15] | 106,703,912 |
| Starts with no selected-site divisor ≤1091 | 0 |

Admissibility in the fourth row only means that each prime leaves some available residue: 27 sites cannot cover all residues modulo any prime greater than 27, and the smaller primes are checked explicitly. It does not establish a consecutive-prime occurrence. For prime starts 3 through 41, direct trial division to 400 gives enough primes to check 26 gaps from each start or reject the initial cell; none even starts the required run. The calculation tests selected sites only. It does not check skipped sites and does not assume any distribution theorem for prime constellations.

The largest least selected-site blocker occurs for word `33933699399699399939996933`, half-coordinate phase 751 and start 49,367,952,346,367. The offset is 312, and
```
49367952346367 + 312 = 1091 × 45250185469.
```
A separate BigInt replay of all 27 sites gives no smaller prime divisor at a selected site.

## Executable JavaScript replay

```js
const catalog=function(L){
const W=1155,D=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c)),valid=Array.from({length:2*W},(_,i)=>[3,5,7,11].every(p=>i%p)),U=x=>valid[(x+W)%W],G=new Map(),R=new Map();
for(let u=0;u<W;u++)if(U(u))for(let a=1;a<=9;a++)for(let b=1;b<=9;b++)for(let c=1;c<=9;c++){let d0=D(a,b,c);if(d0%3||!U(u-c)||!U(u-c-b)||!U(u-c-b-a))continue;
let s=1000*u+100*a+10*b+c;let out=[];for(let d=1;d<=9;d++)if(U(u+d)&&D(b,c,d)%3===0&&D(b,c,d)!==d0){let q=(u+d)%W*1000+100*b+10*c+d;out.push(q);if(!R.has(q))R.set(q,[]);R.get(q).push(s);}G.set(s,out);}
let A=[new Set(G.keys())];for(let i=0;i<L;i++){let B=new Set();for(let u of A[i])for(let v of G.get(u))B.add(v);A.push(B);}
let T=[];function back(k,v,w){if(k){for(let p of R.get(v)??[])if(A[k-1].has(p))back(k-1,p,(v%10)+w);}else{w=String(v%1000)+w;let d=[...w].reduce((s,x)=>s+Number(x),0),total=(Math.floor(v/1000)-Number(w[0])-Number(w[1])-Number(w[2])+W)%W;T.push([w,total,d]);}}
for(let v of A[L])back(L,v,"");return T.sort((a,b)=>a[1]-b[1]||a[0].localeCompare(b[0]));
};
const scan=function(rows,X,top){
const ps=[];for(let p=13;p<=top;p+=2){let yes=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){yes=false;break;}if(yes)ps.push(p);}
let out=[];
for(const [w,phase,d] of rows){
let O=[0];for(let a of w)O.push(O.at(-1)+2*Number(a));
let tab=ps.map(p=>[p,Uint8Array.from({length:p},(_,r)=>+O.some(o=>(r+o)%p===0))]);
let wheel=tab.filter(([p])=>p<=41),block=tab.filter(([p])=>p>41),resCount=0,size=0,max=0,maxAt=0,surv=[],Z=1155;
function expand(k,a,W){if(k===wheel.length){resCount++;for(let n=(a%2?a:a+W);n<=X;n+=2*W){if(n<=41)continue;size++;let p=0;for(let [q,s] of block)if(q<n&&s[n%q]){p=q;break;}if(!p){if(surv.length<50)surv.push(n);}else if(p>max){max=p;maxAt=n;}}return;}
let [p,S]=wheel[k];for(let j=0;j<p;j++){let y=a+j*W;if(!S[y%p])expand(k+1,y,W*p);}}
expand(0,2*phase%Z,Z);
out.push({w,phase,span:2*d,resCount,size,max,maxAt,surv});}
return out;
};
const A=catalog(23);
const offsets=w=>[...w].reduce((a,d)=>(a.push(a.at(-1)+2*Number(d)),a),[0]);
const covers=(w,p)=>new Set(offsets(w).map(x=>x%p)).size===p;
const B=A.filter(([w])=>!covers(w,13));
const E=B.filter(([w])=>!covers(w,17));
const R=scan(B,10**15,1091);
if(A.length!==188||B.length!==72||E.length!==68||
   E.some(([w])=>[19,23].some(p=>covers(w,p)))||
   R.reduce((s,x)=>s+x.resCount,0)!==32466004||
   R.reduce((s,x)=>s+x.size,0)!==106703912||
   R.some(x=>x.surv.length)||Math.max(...R.map(x=>x.max))!==1091) throw Error("wheel");
const primes=Array.from({length:398},(_,i)=>i+3).filter(x=>{
  for(let d=2;d*d<=x;d++)if(x%d===0)return false;
  return true;
});
for(let i=0;primes[i]<=41;i++){
  const g=primes.slice(i,i+27).slice(1).map((x,j)=>(x-primes[i+j])/2);
  if(g.length!==26)throw Error("small-start input");
  let a=g;
  for(let j=0;j<3;j++)a=a.slice(1).map((x,k)=>Math.abs(x-a[k]));
  if(g.every(x=>x<=9)&&a.every(x=>x>0&&x%3===0)) throw Error("small start");
}
```

The finite test keeps a marked phase alongside each word (the [observation-gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md)), separates selected-site exclusion from [skipped-site guarding](https://github.com/eliottcassidy2000/math/blob/94e94f4db26c8491587b907dc410f2a941192c26/research/gilbreath-cap-nine-span330-minimum-blocker-modulus.md), and uses [recurrent-wheel words](https://github.com/eliottcassidy2000/math/blob/d0f614e0a20ed45ad488b25de9ca5d76b80/research/weil-gilbreath-cap-nine-sharp-affine-transfer-thresholds.md) only to enumerate candidates, not to assert realizability. This is not an uncapped divisibility estimate or a proof of Gilbreath’s conjecture.
