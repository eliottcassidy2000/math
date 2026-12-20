# Cap-nine depth-three ceiling is 20 through 10^15

No run of **21 strictly positive multiples of three** in the third half-gap difference row, with all participating half-gaps at most nine, starts at any odd prime at or below 10^15. The finite ceiling is 20; this does not claim attainment. This tests one cell shorter than the [length-22 exclusion through 10^16](https://github.com/eliottcassidy2000/math/blob/0be0fb4c83bc20a21fb19d76d6e7d3aa5ffd639e/research/gilbreath-cap-nine-no-length22-through-ten-quadrillion.md), over a shorter height range.

The first two alternative residue lanes have length at most 9 and 6 by the [width-nine wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/c7498d876d22b8edb768f9b46cc3ed1e6b052e29/abstract-concepts/gilbreath-depth-three-positive-cap-nine-wheel-cutoff.md). In lane zero retain the current residue modulo 1155 and last three half-gaps. The new second difference must be a distinct integer in the old mod-3 class, and the selected next prime must meet the unit wheel. The [previous literal replay](https://github.com/eliottcassidy2000/math/blob/4ddbc397510cb0f0ad70354c62b44ca79b5001c7/research/weil-gilbreath-cap-nine-no-length23-through-quadrillion.md) then gives:

| Stage | Count |
| --- | ---: |
| Marked 1155-wheel words | 348 |
| Words excluded at 13 | 142 |
| Further words excluded at 17 | 32 |
| Remaining admissible marked words | 174 |
| Word/phase pairs after CRT through 41, before parity | 218,323,896 |
| Marked odd starts in (41, 10^15] | 717,580,654 |
| Marks without a selected-site divisor ≤3000 | 1 |
| Marks without a selected-site divisor ≤3313 | 0 |

The 174 words left after 17 also pass 19 and 23; there are only 25 selected sites, so every larger prime automatically leaves some residue. This is necessary admissibility, not actual prime occurrence. The sole remaining mark after 3000 is phase 839, word `981518151815187626784876`, start 205412742753433. The start itself is composite:
```
205412742753433 = 3313 × 62002035241.
```
A separate BigInt replay certifies that 3313 is prime and that no smaller prime divides any of the 25 selected sites for that mark. No skipped sites are needed. Direct prime enumeration covers odd starts up to 41.

## Complete replay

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
const offsets=w=>[...w].reduce((a,d)=>(a.push(a.at(-1)+2*Number(d)),a),[0]);
const covers=(w,p)=>new Set(offsets(w).map(x=>x%p)).size===p;
const A=catalog(21),B=A.filter(([w])=>!covers(w,13)),E=B.filter(([w])=>!covers(w,17));
const R=scan(B,10**15,3000),live=R.filter(x=>x.surv.length);
if(A.length!==348||B.length!==206||E.length!==174||E.some(([w])=>[19,23].some(p=>covers(w,p)))||
   R.reduce((s,x)=>s+x.resCount,0)!==218323896||
   R.reduce((s,x)=>s+x.size,0)!==717580654||
   Math.max(...R.map(x=>x.max))!==2797||live.length!==1||
   live[0].w!=="981518151815187626784876"||live[0].phase!==839||
   JSON.stringify(live[0].surv)!=="[205412742753433]")throw Error("wheel");
const O=offsets(live[0].w).map(BigInt),n=205412742753433n;
for(let p=2;p<=3313;p++){
 let ok=true;for(let d=2;d*d<=p;d++)if(p%d===0){ok=false;break;}
 if(p===3313&&!ok)throw Error("witness divisor");
 if(ok&&p<3313&&O.some(o=>(n+o)%BigInt(p)===0n)) throw Error("smaller divisor");
}
if(n!==3313n*62002035241n)throw Error("factor");
const P=Array.from({length:398},(_,i)=>i+3).filter(x=>{
 for(let d=2;d*d<=x;d++)if(x%d===0)return false;
 return true;
});
for(let i=0;P[i]<=41;i++){
 const g=P.slice(i,i+25).slice(1).map((x,j)=>(x-P[i+j])/2);
 if(g.length!==24)throw Error("small-start inputs");
 let a=g;for(let j=0;j<3;j++)a=a.slice(1).map((x,k)=>Math.abs(x-a[k]));
 if(g.every(x=>x<=9)&&a.every(x=>x>0&&x%3===0))throw Error("small start");
}
```

The [common physical address frame](https://github.com/eliottcassidy2000/math/blob/419f128a0baa363fe16ac705c08f02d3d6b19b5ce/research/gilbreath-cap-nine-cross-depth-closure-doublet.md) gives an alternative way to compress shared-site phases, the [wheel transfer](https://github.com/eliottcassidy2000/math/blob/d0f614e0a20ed45ad488b25de9ca5d76b80/research/weil-gilbreath-cap-nine-sharp-affine-transfer-thresholds.md) only supplies possible words, and the [skipped-site guard problem](https://github.com/eliottcassidy2000/math/blob/94e94f4db26c8491587b907dc410f2a941192c26/research/gilbreath-cap-nine-span330-minimum-blocker-modulus.md) has a separate witness requirement. No uncapped or all-height estimate follows.
