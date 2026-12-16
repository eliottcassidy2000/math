# One Pell clock lifts both singleton endpoints, but not the repeats by quadratic splitting

The [minimum-phase singleton-6016 menus](https://github.com/eliottcassidy2000/math/blob/890d99c49b2c187a66091184d3e4d24d59639732/research/collatz-price-three-singleton-6016-endpoints-at-7708.md) put two literal minus endpoint products on the same rail. They are proportional: both are multiples of H=4N−1, with multipliers 376 and 387. There is one Pell orbit on which both products have balanced integral factors and keep the same quotient words. But on **no** positive rational twist of this endpoint clock can the same branch-splitting construction supply the two mandatory repeats in any of the 20 menus at phase cap 7708.

## Two endpoints, one orbit

Put L=2124, N=Lv²−895v, X=2Lv−895 and E=895²+L=803149. Then X²−E=LH. At T=2, v=12289, H₀=1283017855795. The two endpoint factorizations there are
```
376H₀ = 20184385 · 23900392
387H₀ = 20911155 · 23744643
```
Run X²−LH₀U²=E from this seed at U=1. The coefficient LH₀ is nonsquare. A positive power of a norm-one Pell unit keeps X fixed modulo 2L·6144, so the growing orbit stays on the original T rail. Both coordinates in either factorization are multiplied by the same U; no new factor search is needed. The greatest coordinate divided by v tends to approximately 1944.894, below the mandatory phase-7708 product floor sqrt(2124·1927). This is a simultaneous lift of the *two endpoints*, not of a whole fourteen-product bank.

## Why splitting cannot supply both repeats on this clock

For a phase y=4l and offset c, the prospective product is lN+c. On the X-line its branch values are X=±sqrt(B), where B=895²−8496c/l. Under any twist X²−D U²=E with D positive, if B is square, the product can already be factored over the rational X-line. Otherwise each branch value lies in the real quadratic field Q(sqrt(B)); a branch fiber splits over that field exactly if (B−E)/D is a square there. A nonzero rational number is square in Q(sqrt(B)) iff it is a rational square or B times one. Hence B<E gives no such twist, while B>E allows exactly the two positive square classes [B−E] and [B(B−E)]. If B=E it is the endpoint itself, which also has a square lift for every D. The test below includes this exception.

All twenty menus repeat 7316 and at least one of 7544 or 7708. Their strips contain no noncentral B square and contain no endpoint c=−l/4, so each repeat needs a noncentral c from its strip. The sets of possible twist classes for those repeats are disjoint: the 7316 set has empty intersection with each of the other two. This proves the obstruction uniformly over twists, without assumptions about the seed or factor balancing. It does not rule out individual integral factors that vary along the orbit or another covering construction.

## Exact replay

```js
const a=[164,184,84,124,94,144,104,129,59,64],w=[1,2,1,1,2,1,1,2,2,1];
const pop=x=>{let r=0;for(;x;x&=x-1)r++;return r},g=(a,b)=>b?g(b,a%b):a;
function window(y,r,j){
 const d=a.map(x=>(x*j-4*r+6144)%6144);
 const I=a.flatMap((x,i)=>y%x?[]:[i]);
 return [Math.max(...I.map(i=>Math.ceil(-y/a[i]*d[i]/4))),
   Math.min(...I.map(i=>Math.ceil(y/a[i]*(48-d[i])/4)-1))];
}
function scan(cap,forced,count=1){
 let X=[];
 for(let y=1;y<=cap;y++){
  const J=a.flatMap((v,i)=>y%v?[]:[i]);
  if(J.reduce((s,i)=>s+w[i],0)!==3)continue;
  if(y%4)throw Error("bad price-three phase");
  const word=a.reduce((s,v,i)=>{const b=Math.floor(y/v)&1;
    return s|(b<<i)|((b^Number(y%v===0))<<(i+10));},0);
  X.push({y,J,word});
 }
 const by=a.map((_,i)=>X.flatMap((r,j)=>r.J.includes(i)?[j]:[])),use=[],N=a.map(()=>3);
 let good=0,minRepeat=15,best=null,all=[];
 function go(block){
  if(N.every(x=>!x)){
   if(use.filter(x=>x===t).length!==count)return;
   if(use.length!==14)throw Error("weight");
   const M=Array.from({length:20},(_,i)=>use.reduce((s,j,h)=>s|((X[j].word>>i&1)<<h),0));
   if(!M.every((x,i)=>M.slice(0,i).every(y=>pop(x^y)>=3)))return;
   good++; all.push(use.map(j=>X[j].y).sort((a,b)=>a-b)); const rr=14-new Set(use).size;if(rr<minRepeat){best=use.map(j=>X[j].y).sort((a,b)=>a-b);minRepeat=rr;}
   return;
  }
  let v=-1,J,b=Infinity;
  for(let i=0;i<10;i++)if(N[i]){
   const Q=by[i].filter(j=>!(block>>BigInt(j)&1n)&&X[j].J.every(k=>N[k]>0));
   const merit=Q.length**N[i];if(!merit)return;
   if(merit<b){b=merit;v=i;J=Q;}
  }
  const B=by[v].reduce((s,j)=>s|1n<<BigInt(j),block);
  function take(i,k){
   if(!k){go(B);return;}
   for(;i<J.length;i++){
    const j=J[i],I=X[j].J;if(!I.every(v=>N[v]>0))continue;
    I.forEach(v=>N[v]--);use.push(j);take(i,k-1);use.pop();I.forEach(v=>N[v]++);
   }
  }
  take(0,N[v]);
 }
 const t=X.findIndex(x=>x.y===forced); if(t<0)return null;for(let i=0;i<count;i++)use.push(t);X[t].J.forEach(i=>N[i]-=count);go(0n);return {best,good,minRepeat,all};
}



const L=2124n,V=12289n,H=4n*V*(L*V-895n)-1n,E=895n**2n+L;
function sf(x){
 let r=1n;
 for(let p=2n;p*p<=x;p+=p===2n?1n:2n){
  let odd=false;
  while(x%p===0n){odd=!odd;x/=p}
  if(odd)r*=p;
 }
 return r*x;
}
if(376n*H!==20184385n*23900392n||387n*H!==20911155n*23744643n||
   (2n*L*V-895n)**2n-L*H!==E||sf(L*H)===1n||
   23900392n**2n>=1927n*H/4n) throw Error('endpoint lift');
const {all:menus}=scan(7708,6016,1);
if(menus.length!==20||menus.some(m=>m.filter(y=>y===7316).length<2||
  [7544,7708].every(z=>m.filter(y=>y===z).length<2)))throw Error('mandatory repeats');
function twist(y){
 const l=BigInt(y)/4n, [lo,hi]=window(y,1227,1229), S=new Set();
 for(let c=lo;c<=hi;c++){
  if(!c)continue;
  const b=895n**2n*l-8496n*BigInt(c), e=b-E*l;
  if(b<=0n||e===0n||sf(b*l)===1n)throw Error('exceptional branch');
  if(e>0n){ S.add(sf(e*l)); S.add(sf(e)*sf(b)/g(sf(e),sf(b))**2n); }
 }
 return S;
}
const S=twist(7316);
for(const y of [7544,7708])if([...twist(y)].some(d=>S.has(d)))throw Error('common twist');
```
