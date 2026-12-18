# The depth-118 integer wall can stay cool for 250 appends, at wildly nonmonotone gap cost

Fix the [unique joint seventh/eighth witness inside the previous gap box](https://github.com/eliottcassidy2000/abstract-structures/blob/dafa22c1464de4c5a916123306d829c8c93f3e3e/abstract-concepts/gilbreath-depth118-seventh-eighth-joint-cooling-aperture.md): the first six marks are 6,56,60,90,114,132 and half-gaps seven and eight are 184,046,565 and 20,490,146,037. Now choose at each subsequent step the **least positive half-gap that both cools the new terminal half-height to 0 or 1 and passes the full updated prime wheel**.

This minimization is well-defined on this fixed named tape through mark **256**. From mark 7 that makes **250 consecutive cooled appends**. The largest selected half-gap is **25,319,043,224,150,342,161,832,186,841,744,940,593,933** at mark 181. Yet the selection is only **1** at mark 256 (and already plummets to **6,703,962,430** at mark 17 after exceeding 4·10²⁰ at mark 16). Among the 248 steps from mark 9, there are 99 strict decreases and the terminal half-heights are 0 at 98 steps and 1 at 150. The greedy choice exceeds the unrestricted first cooling gap by at most **18** in every one of those 248 continuations. It maximizes neither global persistence nor the efficiency of an unconstrained future choice; only each next gap is minimized on its own fixed predecessor.

| Mark | First integer cooling half-gap | First full-wheel cooling half-gap | Half-height |
|---:|---:|---:|---:|
| 9 | 1,097,971,331,520 | 1,097,971,331,520 | 1 |
| 10 | 38,062,931,313,211 | 38,062,931,313,217 | 1 |
| 11 | 965,901,008,490,352 | 965,901,008,490,353 | 0 |
| 12 | 19,172,604,172,927,500 | 19,172,604,172,927,500 | 1 |
| 16 | 414,082,374,330,370,674,466 | 414,082,374,330,370,674,467 | 0 |
| 17 | 6,703,962,427 | 6,703,962,430 | 0 |

At mark 10 the six smaller cooling choices fail at primes {5,37}, {3}, {7,11}, {29}, {3,17}, and {5}, respectively. At mark 11 the first choice fails at 3. At marks 9 and 12 the unconstrained minimum already passes. Contrast the [seven short continuations that all break cooling](https://github.com/eliottcassidy2000/math/blob/18d28a50c85429799acb4d5259a0b970ffef124e/research/erdos-gilbreath-irregular-terminal-cooling-breaks-next-append.md): the obstruction is to short continuation, not to persistent cooling with unrestricted gaps.

## How the finite search certifies a global first hit at each step

Compose the scalar folds x↦|x−a| for the existing right-edge boundary. The image of every consecutive integer interval is exactly an interval; applying this only to [1,U] gives a yes/no test for cooling by U using two endpoints at every fold. Doubling and integer bisection find the exact unconstrained first hit m without enumerating the enormous gaps. Use the clipped backward interval method only on [m,m+128] or successive doublings of the small slack range; that determines every remaining cooling gap in order until the updated wheel permits one. A fixed prefix short exactly one residue modulo p excludes that residue, and larger primes than the new tape size cannot exclude all residues. This short backward test is not a bound on the first raw gap; it is the margin spent after the already certified lower fence.

All sites here are synthetic offsets. Passing a full wheel proves admissibility as a finite tuple for every prime, not that a translate consists of consecutive primes, not a prime-gap upper bound, and not Gilbreath's wall at 2.

## Exact replay (JavaScript)
```js
const rows=(() => {
const spans=[[6,56,60,90,114,116],[6,56,60,90,114,132],
 [6,56,60,90,114,134],[6,56,60,90,114,144],
 [6,56,60,90,116,132],[6,56,60,90,116,134],[6,56,60,90,116,144]];
const sign="010000010000111101010010100110101011011010110110110101011010001001110011010110010000010011010101001101110110010000010";
const F=[108,107,89,88,68,67,51,49,48,47,44,43,41,2];
let H=(1n<<118n)+1n,E=0n,u=0n,old=[2n*H,u];
for(let i=0;i<sign.length;i++){
 const p=117-i,b=1n<<BigInt(p);
 H+=(sign[i]==="1"?1n:-1n)*(b+E);u-=2n*H;old.push(u);
 if(F.includes(p))E+=b;
}
old.reverse();
const ab=x=>x<0n?-x:x, mx=(a,b)=>a>b?a:b,mi=(a,b)=>a<b?a:b;
const primes=Array.from({length:old.length+256},(_,i)=>i+1)
 .filter(p=>p>=2&&!Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2)
 .some(d=>p%d===0)).map(BigInt);
function image([l,r],a){
 return a<=l?[l-a,r-a]:a>=r?[a-r,a-l]:[0n,mx(r-a,a-l)];
}
function inv(v,range){
 let W=[range];for(const a of v)W.push(image(W.at(-1),a));
 let I=W.at(-1)[0]>1n?[]:[[W.at(-1)[0],mi(1n,W.at(-1)[1])]];
 for(let i=v.length-1;i>=0&&I.length;i--){
   const a=v[i],[L,R]=W[i],J=[];
   for(const [l,r] of I)for(const [x,y] of [[a-r,a-l],[a+l,a+r]])
     if(mx(L,x)<=mi(R,y))J.push([mx(L,x),mi(R,y)]);
   J.sort((a,b)=>a[0]<b[0]?-1:a[0]>b[0]?1:0);I=[];
   for(const [l,r] of J){let p=I.at(-1);
     if(p&&p[1]+1n>=l)p[1]=mx(p[1],r);else I.push([l,r]);}
 }
 return I;
}
function adv(v,g){const a=[g];for(const x of v)a.push(ab(a.at(-1)-x));return a;}
const mod=(n,p)=>(n%p+p)%p;
function wheel(A){
 return primes.flatMap(p=>{
   const S=new Set(A.map(x=>mod(x,p)));
   if(S.size===Number(p))throw Error("prefix already vetoed");
   if(S.size!==Number(p)-1)return [];
   let r=0n;while(S.has(r))r++;return [[p,r]];
 });
}
const ok=(W,x)=>W.every(([p,r])=>mod(x,p)!==r);
let base=[];for(let i=1;i<old.length;i++)base=adv(base,(old[i]-old[i-1])/2n);

const B=spans[1], A=old.concat(B.map(v=>old.at(-1)+BigInt(v)));
let V=B.reduce((v,x,i)=>adv(v,BigInt(x-(B[i-1]??0))/2n),base);
let p=A.at(-1),out=[];
for(const z of [184046565n,20490146037n]){p+=2n*z;A.push(p);V=adv(V,z);}
for(let t=9;t<=256;t++){
 const reachable=h=>V.reduce(image,[1n,h])[0]<=1n;
 let lo=0n,hi=1n;while(!reachable(hi))hi*=2n;
 while(hi-lo>1n){let m=(hi+lo)>>1n;if(reachable(m))hi=m;else lo=m;}
 const W=wheel(A);let g=null;
 outer:for(let d=128n;d<=65536n;d*=2n)for(const [a,b] of inv(V,[hi,hi+d]))for(let k=a;k<=b;k++)if(ok(W,p+2n*k)){g=k;break outer;}
 out.push([t,hi,g,g===null?null:adv(V,g).at(-1),p,g===null?null:p+2n*g].map(String));
 if(g===null||adv(V,g).at(-1)>1n)throw Error('greedy continuation '+t);
 p+=2n*g;A.push(p);V=adv(V,g);
}
return out;
})();
const desc=rows.filter((a,i)=>i>0&&BigInt(a[2])<BigInt(rows[i-1][2])).length;
const max=rows.reduce((a,b)=>BigInt(a[2])>BigInt(b[2])?a:b);
const margin=rows.reduce((a,b)=>Math.max(a,Number(BigInt(b[2])-BigInt(b[1]))),0);
if(rows.length!==248||rows.at(-1)[2]!=="1"||max[0]!=="181"||
 max[2]!=="25319043224150342161832186841744940593933"||desc!==99||margin!==18||
 rows.filter(a=>a[3]==="0").length!==98)throw Error("persistent cooling replay");
```

## Extended finite replay through mark 1,024

The identical minimization continues through mark **1,024**, hence **1,018 consecutive cooled appends** from mark 7. Among marks 9…1,024 the wheel adjustment is positive at 809 steps, never exceeds 43, and the terminal half-heights are 0 at 459 steps and 1 at 557. There are 414 adjacent strict decreases in the chosen half-gaps over marks 9…1,024. The largest half-gap occurs at mark 959 and is exactly `16918445175572168269440319078124097133397920322973`. At mark 1,024 the half-gap is just 23. Unbounded persistent cooling, a small-gap persistent trajectory, and an actual consecutive-prime realization are all separate claims not provided by this replay.

To reproduce the extension use `old.length+1024` for the prime-loop ceiling and `t<=1024` for the mark loop, then replace the last assertion with:

```js
if(rows.length!==1016||rows.at(-1)[2]!=="23"||max[0]!=="959"||
 max[2]!=="16918445175572168269440319078124097133397920322973"||
 desc!==414||margin!==43||rows.filter(a=>a[3]==="0").length!==459)
 throw Error("extended cooling replay");
```
