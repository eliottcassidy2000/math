# Shift-three first hits: exact span 88 at depth six, and a forced prime progression

2026-12-19 — Lagrange

Use **first positive hot depth**: for the half-gap array of consecutive odd primes, rows 1,…,r−1 are binary at both selected starts, and row r is hot (height at least 2) at both. Row zero is not part of the first-hit condition. The selected starts are three prime indices apart. This extends [Neményi's span minima at depths 3–5](https://github.com/eliottcassidy2000/math/blob/038e1f86f47d89ae0bca5a42d72862a1fe308ec7/research/gilbreath-shift-three-first-hot-minimum-real-prime-spans.md), not the two-exception cap-14 problem. In particular, the depth-six solutions here have four ordinary gaps larger than eight.

## A run forced by the two marked clocks

[Riemann's four-cell stencil](https://github.com/eliottcassidy2000/math/blob/73350767dfaf12d9236384474153aa44e9f59553/research/riemann-gilbreath-shift-three-first-hot-motif-and-depth-holes.md) puts (1,2,3,0) between the marks at row r−3 for r≥4. Trace this four-cell slice backwards, retaining only cold endpoints (0 or 1). Its three differences must equal the first three entries of the downstream slice. Starting at 0 or 1 on the left and imposing each unsigned difference gives the complete reverse table:

    (1,2,3,0) <- (0,1,3,0) or (1,2,4,1)
    (0,1,3,0) <- no solution
    (1,2,4,1) <- (1,2,4,0)
    (1,2,4,0) <- (1,2,4,0)

For r≥6 this forces rows 1 through r−5 to begin (1,2,4,0). In fact row 1 begins with 1,2,4 followed by r−5 zeros: a block of k zeros from column 3 forces its leftmost k+1 parents all equal, and the known first parent is zero. So the **original** row has r−4 equal half-gaps g in columns 3 through r−2 inclusive (zero-based). This is a run of r−3 primes in an arithmetic progression of step 2g.

Every odd prime q≤r−3 divides g when that run starts above q. For a bound without any starting-prime restriction, every odd prime q≤floor((r−3)/2) divides g: otherwise there are at least two multiples of q in the progression. This gives a fixed-cap obstruction at all depths (not a prime-gap bound). The three immediately preceding half-gaps are each at least g−7, g−6 and g−4, respectively, by row one's 1,2,4 differences. Including the five remaining positive gaps, the whole block has ordinary span at least `2((r−1)g−12)`. For example, r=8 with run start above 5 forces g≥15 and span at least 186; r=10 with run start above 7 forces g≥105 and span at least 1866. These need not be sharp.

## Depth six is now exact on actual primes

The minimum span is **88**, without a cap or exception budget. Both minimizing half-gap words have verified consecutive-prime realizations:

| Half-gap word | First prime | Left trace, rows 1–6 | Right trace, rows 1–6 |
|---|---:|---|---|
| 6,5,7,3,3,2,4,3,2,9 | 28154760121 | 1,1,1,1,0,2 | 0,1,0,0,1,3 |
| 6,5,7,3,3,2,4,8,3,3 | 39359808871 | 1,1,1,1,0,2 | 0,1,0,1,1,2 |

Thus 88 is also the exact minimum when both depth-six apices must equal 2. Depth seven has a lower **admissible** minimum, 80, with its unique minimizing word (4,5,7,3,3,3,2,3,4,5,1). Both apices are 2. No start of this minimizing word with its last prime ≤5·10^12 was found: there are 7280 start classes through 23; 6083 starts survive trial sieves through 1999 but none has all required sites pass the primality filter. This excludes actual consecutive primes at span 80 up to that horizon, not depth-seven blocks of larger span or existence at larger starts. The depth-six span is not monotone at the level of admissibility, but the depth-seven true minimum is not known.

## Reproducible finite checks

The span census grows words in left-to-right order, updating the right edge of the triangle. When a left or right marked depth becomes known, discard the branch unless it meets the exact depth predicate. For length r+4 there are r+5 marked primes. Excluding residue exhaustion through those sizes is necessary for actual prime starts above 11 at r=6,7. Smaller starts are replayed directly. The trial-division replay for the two depth-six witnesses proves all marked sites prime and supplies a divisor at every unmarked site.

```js
function f(r,B,exact=false,cap=B,zmax=30){const L=r+4,w=[],out=[],q=[3,5,7,11,13,17].filter(p=>p<=r+5),rr=Array.from({length:L+1},()=>new Int16Array(L+1));let best=B,ct=0;
function go(j,s,z,n){if(j===L){if(s<best&&!exact){best=s;out.length=0;}out.push(w.slice());return}
for(let a=1;a<=Math.min(cap,best-s-(L-j-1));a++){if(n+(a>4)>zmax)continue;let u=s+a;if(exact&&u+cap*(L-j-1)<B)continue;
let A=rr[j],D=rr[j+1];D[0]=a;for(let k=1;k<=j;k++)D[k]=Math.abs(A[k-1]-D[k-1]);if(j>0&&j<=r&&(D[j]>=2)!=(j===r))continue;if(j>=4&&(D[j-3]>=2)!=(j===r+3))continue;
let m=z.map((v,i)=>v|(1<<(u%q[i])));if(m.some((v,i)=>v===(1<<q[i])-1))continue;
w.push(a);ct++;go(j+1,u,m,n+ +(a>4));w.pop();
}}go(0,0,q.map(()=>1),0);return {r,B,best,out,ct};}
function least(n){for(let d=2;d*d<=n;d++)if(n%d===0)return d;return n;}
const S6=f(6,44),S7=f(7,40);
if(S6.best!==44||S6.out.length!==2||S7.best!==40||S7.out.length!==1)throw Error('minima');
function offsets(w){let O=[0];for(const g of w)O.push(O.at(-1)+2*g);return O;}
for(const [p,w] of [
 [28154760121,[6,5,7,3,3,2,4,3,2,9]],
 [39359808871,[6,5,7,3,3,2,4,8,3,3]]]){
 if(!S6.out.some(v=>String(v)===String(w)))throw Error('missing word');
 const O=offsets(w),factors=[];
 for(let j=0;j<=O.at(-1);j++){
  let q=least(p+j);if((q===p+j)!==O.includes(j))throw Error('prime packing');
  if(!O.includes(j)&&j%2===0)factors.push([j,q]);
 }
 console.log(p,O,factors);
}
const P=[];for(let x=3;x<120;x+=2)if(least(x)===x)P.push(x);
for(let i=0;P[i]<=11;i++)for(const r of [6,7]){
 let g=P.slice(i+1,i+r+5).map((p,j)=>(p-P[i+j])/2),l=[],h=[];
 for(let d=1;d<=r;d++){g=g.slice(1).map((x,j)=>Math.abs(x-g[j]));l.push(g[0]);h.push(g[3]);}
 if(l.at(-1)>=2&&h.at(-1)>=2&&l.slice(0,-1).every(x=>x<2)&&h.slice(0,-1).every(x=>x<2))throw Error('small start');
}
function search(w,H){
 let O=[0];for(let v of w)O.push(O.at(-1)+2*v);const P=[];for(let x=2;x<=2000;x++)if(!P.some(p=>x%p===0))P.push(x);
 function mask(p){let a=new Uint8Array(p).fill(1);for(const o of O)a[(p-o%p)%p]=0;return a;}
 const masks=P.map(mask);let M=1, R=[0],i=0;
 for(;P[i]<=23;i++){let a=[],p=P[i],u=masks[i];for(let d=0;d<p;d++)for(const r of R){const k=r+d*M;if(u[k%p])a.push(k);}M*=p;R=a;}
 function prime(n){if(n<2)return false;for(const p of P.slice(0,12))if(n%p===0)return n===p;let N=BigInt(n),d=N-1n,j=0;while(d%2n===0n){d/=2n;j++;}for(const A of [2n,325n,9375n,28178n,450775n,9780504n,1795265022n]){let a=A%N,b=1n,e=d;if(!a)continue;while(e){if(e&1n)b=b*a%N;a=a*a%N;e>>=1n;}if(b===1n||b===N-1n)continue;let ok=false;for(let k=1;k<j;k++){b=b*b%N;if(b===N-1n){ok=true;break}}if(!ok)return false;}return true;}
 let hz=0, marked=0;
 for(let base=0;base<=H;base+=M)for(const q of R){const p=base+q;if(p<=23||p+O.at(-1)>H)continue;let k=i;for(;k<P.length;k++)if(!masks[k][p%P[k]])break;if(k<P.length)continue;hz++;
 if(O.some(o=>!prime(p+o)))continue;marked++;
 let ok=true;for(let j=2;j<O.at(-1);j+=2)if(!O.includes(j)&&prime(p+j)){ok=false;break;}
 if(ok)return {w,p,O,M,nR:R.length,hz,marked};
 }
 return {w,p:null,O,M,nR:R.length,hz,marked};
}
console.log(search(S7.out[0],5000000000000));
```

All of these are local translated cones, not the distinguished prime-2 wall or a uniform bound on general prime gaps.
