# Sharp ten-guard certificate for the span-182 four-gram pair

Apply [Ramanujan's guard-cover method for trigrams](https://github.com/eliottcassidy2000/math/blob/47f37277b15404b5799b702c16e0e253da234c5a/research/ramanujan-gilbreath-trigram-seven-shared-guard-primes.md) to the [span-182 four-gram pair](https://github.com/eliottcassidy2000/math/blob/22941764a9ae2eebdcbfc4c055f83e8b8eea30f2/research/gilbreath-width-thirteen-no-universal-signed-gap-comparison.md), which has first-failure depths 8 and 6. Both windows have 14 required prime sites and 78 unwanted odd sites. Fix the base wheel through 19, and allow the two starts to use different residues at each prime. **Ten distinct further prime names are necessary and sufficient to guard both windows. The least possible largest guard prime is 61.**

Independently A needs ten, with unique base phase 8,560,547 modulo 9,699,690; B needs nine, with two base phases. Exactly 16 B phases permit at most ten. These are exact all-prime minima: count the leftover sites, and subtract the maximum savings from covering multiple sites with one prime. Only primes at most 182 can give a nonsingleton block on one tape. For each prime a single start chooses one allowed residue block. Additional distinct primes beyond the span can always cover singletons. The branch bound sums the maximum additional savings at each remaining prime; ignoring overlaps can only raise that bound.

With ten primes and cap 61 the guard names must be the first ten primes after 19, from 23 through 61. Exhausting the allowed residue blocks gives **4 complete start phases for A and 104 for B** modulo 117,288,381,359,406,970,983,270. The exact smallest disjoint separations at that cap are:

* **A first:** 36,640,348,600,459,854,510. Representative starts 95,223,049,780,535,280,616,007 and 95,259,690,129,135,740,470,517.
* **B first:** 199,239,637,419,495,272,340. Representative starts 95,023,810,143,115,785,343,667 (B) and 95,223,049,780,535,280,616,007 (A).

These are CRT certificates, not actual prime windows. They ensure composite unwanted sites on the indicated progressions above the guard primes. All 28 required linear forms survive the wheel, and any unlisted prime exceeds 28; under Dickson the certificate would give paired consecutive-prime windows.

## Exact replay

The guard-cover branch bound is adapted from the trigram proof linked above. For the cap-61 catalogue, branch on an uncovered site and every unused divisor that can cover it. When all sites are covered, fill in all allowed residues at unused primes, including ones that cover no new site; they may still affect the separation. The final object reports both exact counts and the minimizing CRT representatives.

```js

const P=[2,3,5,7,11,13,17,19],D=a=>{let t=0;return [0,...a.map(x=>t+=2*x)]};
function profile(sets,required=sets.flat()){
 const E=sets.map(a=>Array.from({length:a.at(-1)/2-1},(_,i)=>2+2*i).filter(i=>!a.includes(i)));
 let M=1,R=[0];
 for(const p of P){let b=new Set(required.map(t=>(p-t%p)%p)),S=[];for(const x of R)for(let j=0;j<p;j++){let v=x+j*M;if(!b.has(v%p))S.push(v);}M*=p;R=S;}
 const stats=[],hist={},pareto={},miss=[],best=[];
 for(const r of R){
  const left=E.map(a=>a.filter(t=>P.every(p=>(r+t)%p!==0)));let c=left.map(a=>a.length),s=c.reduce((x,y)=>x+y);
  hist[s]=(hist[s]??0)+1;const k=c.join();pareto[k]=(pareto[k]??0)+1;
  stats.push({r,c,s,left});
 }
 stats.sort((a,b)=>a.s-b.s||a.r-b.r);
 const nd=Object.keys(pareto).map(k=>k.split(",").map(Number)).filter(c=>!stats.some(a=>a.c.every((x,i)=>x<=c[i])&&a.c.some((x,i)=>x<c[i])));
 return {M,N:R.length,E,stats,hist,nd};
}
function gfast(E,O,minP=23){
 const V=[...new Set(E.flat())],p=x=>{for(let j=2;j*j<=x;j++)if(x%j===0)return false;return true;},opt=[];
 function pop(x){let n=0;while(x){x&=x-1n;n++;}return n;}
 for(let q=minP;q<=Math.max(...O);q+=2)if(p(q)){let bans=new Set(O.map(x=>x%q)),rows=new Map;for(let i=0;i<V.length;i++)if(!bans.has(V[i]%q)){let a=V[i]%q;rows.set(a,(rows.get(a)??0n)|(1n<<BigInt(i)));}let R=[...rows].filter(x=>pop(x[1])>1);if(R.length)opt.push([q,R]);}
 opt.sort((a,b)=>Math.max(...b[1].map(x=>pop(x[1])))-Math.max(...a[1].map(x=>pop(x[1])))||a[1].length-b[1].length);
 let best=0,plan=[],vis=0,mem=opt.map(()=>new Map());
 function go(i,m,ch,gain){
  vis++;
  if(gain>best){best=gain;plan=ch.slice();}
  if(i===opt.length)return;
  let upper=0;for(let j=i;j<opt.length;j++)upper+=Math.max(0,...opt[j][1].map(q=>pop(q[1]&~m)-1));
  if(gain+upper<=best)return;
  if((mem[i].get(m)??-1)>=gain)return;mem[i].set(m,gain);
  const [p,R]=opt[i], V=R.map(([r,q])=>[r,q,pop(q&~m)-1]).sort((a,b)=>b[2]-a[2]);
  for(const [r,q,x] of V)if(x>0){ch.push([p,r]);go(i+1,m|q,ch,gain+x);ch.pop();}
  go(i+1,m,ch,gain);
 }
 go(0,0n,[],0);return [V.length-best,plan,vis];
}


const W=[[1,2,4,8,10,8,10,8,9,10,8,10,3],[1,2,4,8,10,8,9,10,8,10,8,10,3]];
const data=W.map(w=>{const O=D(w),q=profile([O]),R=[];let min=Infinity,count=0;
  for(const z of q.stats){const k=gfast(z.left,O)[0];if(k<min){min=k;count=0}if(k===min)count++;
    if(k<=10)R.push([z.r,z.left[0],k]);}
  return [O,R,q.N,min,count];
});
const base=data.map(([O,R,N,min,count])=>[R.length,N,min,count]);
if(JSON.stringify(base)!=="[[1,576,10,1],[16,1152,9,2]]")throw Error("base census");

function catalogue(data){
const P=[23,29,31,37,41,43,47,53,59,61],M0=9699690n;const [[A,R],[B,S]]=data;
function crt(r,row){let x=BigInt(r),m=M0;for(let i=0;i<P.length;i++){const p=BigInt(P[i]);let j=0n;while((x+m*j+BigInt(row[i]))%p)j++;x+=m*j;m*=p;}return [x,m]}
function all(O,[r,E]){
 const full=(1<<E.length)-1,opts=P.map(q=>{
   const ban=new Set(O.map(x=>x%q)),slots=[];
   for(let a=0;a<q;a++)if(!ban.has(a))slots.push([a,E.reduce((m,x,i)=>m|((x%q===a?1:0)<<i),0)]);
   return slots;});
 const ix=E.map((_,i)=>opts.flatMap((z,j)=>z.filter(x=>x[1]&(1<<i)).map(x=>[j,...x])));
 const pc=x=>{let n=0;while(x){x&=x-1;n++}return n};
 const out=new Set(),seen=new Set(),row=Array(P.length).fill(-1);
 function fill(i){if(i===P.length){out.add(crt(r,row)[0].toString());return}if(row[i]>=0)return fill(i+1);for(const [a] of opts[i]){row[i]=a;fill(i+1)}row[i]=-1;}
 function walk(m,u){
   const key=row.join(",");if(seen.has(key))return;seen.add(key);
   if(m===full){fill(0);return;}
   let max=0,union=0;for(let j=0;j<P.length;j++)if(!(u&(1<<j))){max+=Math.max(0,...opts[j].map(x=>pc(x[1]&~m)));for(const x of opts[j])union|=x[1];}
   if(max<pc(full&~m)||(m|union)!==full)return;
   let best=null;for(let i=0;i<E.length;i++)if(!(m&(1<<i))){const h=ix[i].filter(([j])=>!(u&(1<<j)));if(!h.length)return;if(!best||best.length>h.length)best=h;}
   for(const [j,a,v] of best){row[j]=a;walk(m|v,u|(1<<j));row[j]=-1;}
 }
 walk(0,0);return [...out].map(BigInt);
}
const AA=all(A,R[0]),BB=S.map(s=>all(B,s)),B1=BB.flat(),M=P.reduce((a,p)=>a*BigInt(p),M0);
let b1=null,b2=null,v1,v2;for(let a of AA)for(let b of B1){
 let h=(b-a+M)%M,g=(a-b+M)%M;if(h<183n)h+=M;if(g<183n)g+=M;
 if(b1===null||h<b1){b1=h;v1=[a,b]}if(b2===null||g<b2){b2=g;v2=[a,b]}
}
return {a:AA.length,b:BB.map(w=>w.length),M:String(M),Afirst:String(b1),Bfirst:String(b2),v1:v1.map(String),v2:v2.map(String)};
}
return catalogue(data);
```
