# Width seven: repair for one wrong sign

Use the [width-seven bank](https://github.com/eliottcassidy2000/math/blob/97e0fadfda28d0ea8c9dc1f01869b12d9dfe3888/research/hardy-gilbreath-width-seven-transcript-selected-second-bit-bank.md): seven half-gaps in 1..7 with at most two above 4, marked prime sites passing the 3–5–7 wheel. Trust all parities, allow at most one erroneous ternary sign report (ties included), and ask for the first positive depth where the left entry exceeds 1. This complements the [three-label example with a span trit](https://github.com/eliottcassidy2000/math/blob/6c7f941829b7a779e3d7cb7649ed8257f1080740/research/gilbreath-width-seven-one-wrong-sign-three-labels.md). No span report is used here.

* All 28 second bits can fail. Consecutive-prime starts **267643 and 36887** give (2,1,6,3,2,3,1) and (6,1,6,3,2,3,1). They first hit at depths **2 and 1**. Parities and second bits coincide; the sign distance is two, so a shared report is one error away from each.
* Read the **third bit of the first half-gap**, then at most one second bit selected from the remaining candidates. This always works on the full wheel model. Of 417,962 sign/parity reports, 2,966 are mixed-label. They give 983 distinct unlike-label pairs, 36 with equal second-bit words. Exactly two single third-bit coordinates separate all 36: (0,0) and (1,0), depth first. Only (0,0) then guarantees one further read; the (1,0) pin leaves 14 branches needing two distinct second-bit reads.
* A separate second-bit error cannot be absorbed even if all third bits are trusted. Starts **3887549 and 2671** first hit at depth 1 and never, with equal parities and third bits, sign distance two and second-bit distance two. The two midpoint reports can be chosen independently. This is a separate one-error budget in each register, not one total error.

For replay, enumerate the radius-one sign balls, retaining parity exactly; then intersect the pairwise second-bit disagreement masks inside each report and each branch of the third-bit pin. A nonempty intersection supplies the one-bit bank; for an empty intersection the code tests all two-bit banks meeting the first mask. Trial division independently verifies all endpoints and intervening composites of the four actual windows.

```js
const units=Array.from({length:105},(_,j)=>j).filter(x=>x%3&&x%5&&x%7);
const live=Array.from({length:105},(_,o)=>units.reduce((r,x,i)=>{const y=x+o;return y%3&&y%5&&y%7?r|(1n<<BigInt(i)):r},0n));
const G=new Map();let words=0;
function measure(w){
 let h=w.slice(), a=[], b=[], hit=-1,mask=0,j=0,d=0;
 while(h.length){
  a.push(h.map(x=>x%2).join(''));
  for(const x of h)mask|=((x>>1)&1)<<j++;
  if(d&&hit<0&&h[0]>1)hit=d;
  const t=h.slice(1).map((x,i)=>x-h[i]);b.push(t.map(x=>Math.sign(x)+1).join(''));h=t.map(Math.abs);d++;
 }
 return [a.join('.')+'/'+b.join('.'),mask,hit];
}
function gen(w,s,k,phases){
 if(w.length===7){
  words++;const [a,b,c]=measure(w),g=G.get(a)||[];
  g.push([b,c,w,a]);G.set(a,g);return;
 }
 for(let x=1;x<=7;x++){
  const c=k+Number(x>4),q=(s+2*x)%105,p=phases&live[q];
  if(c<=2&&p)gen([...w,x],q,c,p);
 }
}

gen([],0,0,live[0]);const H=new Map();
for(const g of G.values())for(const [b,c,w,a] of g){let [p,s]=a.split('/');s=s.replaceAll('.','');for(let i=-1;i<21;i++) for(const t of i<0?[null]:['0','1','2'].filter(t=>t!==s[i])){
const z=i<0?s:s.slice(0,i)+t+s.slice(i+1),k=p+'/'+z;let g=H.get(k);if(!g)H.set(k,g=[]);g.push({b,c,w,a,i});}}
const hist={}, example={}, pairs=new Map();let amb=0, max=0;
for(const [k,g] of H){let yes=false;for(let i=0;i<g.length;i++)for(let j=i+1;j<g.length;j++){let u=g[i],v=g[j];if(u.c===v.c)continue;yes=true;let d=(u.b^v.b).toString(2).replaceAll('0','').length;hist[d]=(hist[d]||0)+1;if(!example[d])example[d]={k,u,v};let kk=[u.w.join(''),v.w.join('')].sort().join('/');pairs.set(kk,{k,u,v,d});}if(yes){amb++;max=Math.max(max,g.length)}}

function T(w){let m=0,j=0;while(w.length){for(const x of w)m|=(x>>2&1)<<j++;w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}return m;}
const P=[...pairs.values()].filter(x=>!x.d);
let pin=P.reduce((m,{u,v})=>m&(T(u.w)^T(v.w)),(1<<28)-1);
let need=[0,0],two=0;
for(const g of H.values())for(const [k,i] of [[0,0],[7,1]])for(let b=0;b<2;b++){
 const q=g.filter(x=>((T(x.w)>>k)&1)===b), ds=[];
 for(let i=0;i<q.length;i++)for(let j=i+1;j<q.length;j++)if(q[i].c!==q[j].c)ds.push(q[i].b^q[j].b);
 if(!ds.length)continue;
 if(ds.reduce((a,b)=>a&b)){need[i]++;continue;}
 let m=ds[0];for(;m;m&=m-1){const b=m&-m,rest=ds.filter(d=>!(d&b));if(rest.reduce((a,b)=>a&b))break;}
 if(k===0||!m)throw Error('pin');two++;
}
function prime(x){if(x<2)return false;for(let j=2;j*j<=x;j++)if(x%j===0)return false;return true;}
function check(start,w){let x=start;if(!prime(x))throw Error('start');for(const d of w){for(let j=1;j<2*d;j++)if(prime(x+j))throw Error('interloper');x+=2*d;if(!prime(x))throw Error('endpoint');}return measure(w);}
const a=check(267643,[2,1,6,3,2,3,1]),b=check(36887,[6,1,6,3,2,3,1]),c=check(3887549,[1,3,2,1,2,3,4]),d=check(2671,[3,3,2,1,2,3,4]);
function ds([a],[b]){const x=a.split('/')[1],y=b.split('/')[1];return [...x].filter((s,i)=>s!==y[i]).length;}
if(a[0].split('/')[0]!==b[0].split('/')[0]||c[0].split('/')[0]!==d[0].split('/')[0]||ds(a,b)!==2||ds(c,d)!==2||a[1]!==b[1]||a[2]!==2||b[2]!==1||c[2]!==1||d[2]!==-1||(c[1]^d[1]).toString(2).replaceAll('0','').length!==2||T([1,3,2,1,2,3,4])!==T([3,3,2,1,2,3,4]))throw Error('witness');
if(words!==10146||H.size!==417962||amb!==2966||pairs.size!==983||P.length!==36||pin!==129||two!==14)throw Error('census');
console.log({words,reports:H.size,amb,pairs:pairs.size,identicalSecond:P.length,pin,need,two});
```

This finite first-hit result does not settle the prime-2 wall.
