# Minimum dyadic-only banks on both width-83 free-count prefixes

The [unlinked dyadic-only menu](https://github.com/eliottcassidy2000/math/blob/77091ae8fc1e9a86d5442d3adc25da0afec9b27f/research/collatz-83-dyadic-prime-menu-sharp-prefix-cutoffs-72-70.md) can be trimmed from all primes through 150000 to **14 primes**, and no smaller bank from that menu cuts both named prefixes at depths 72 and 70. The separate minima are **11 and 12**. These tests allow every final odd count meeting the slope condition, and keep the existing dyadic endpoint guard. They read neither a ternary exponent nor the original integrality exponent. The underlying pair remains.

If we keep one common member of the four old dyadic exponent marks across all primes, a stronger cut, at depths **71 and 70**, needs only **10 primes jointly**, or **9 and 8 separately**, in the different, smaller menu through 4000. The common bank is {5,7,29,31,127,193,317,769,1279,3583}. Both new cutoffs are sharp for that full small-prime menu: one step earlier the nearest dyadic-mark survivors have final count 54 and end in the 20-step suffixes shown below. This second operation is only a matching of the named dyadic marks, not a claim that passing forces a common full CRT exponent. For the reported vetoes the relaxation suffices.

| Test | Rows, first / second | Separate minima | Joint minimum |
|---|---:|---:|---:|
| Separate local yes/no through 150000, depths 72 / 70 | 166 / 170 | 11 / 12 | 14 |
| Common dyadic mark through 4000, depths 71 / 70 | 412 / 170 | 9 / 8 | 10 |

For the second table, the first passing suffix when allowing one extra step before the cut is `11111110101010101011` on the first branch and `10101111010111001011` on the second. These are formal passes, not an integer join. The common-mark operation is analogous to the [shared suffix atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/4f81f2f31a2f82200acdf1d380662eaba16dad12/abstract-concepts/phase-keys-and-common-suffix-masks.md): a row may not choose a different mark at each gate.

## Why the minima are exact

An atom in the independent cover is a suffix row; the prime covers it only if all four old exponent marks fail. An atom in the linked cover is a pair (row, dyadic mark); a single-prime veto to that mark covers the pair. The prime-test enumerates all exponents in the coset modulo the gcd of the norm-group bound and 131072. Each retained class is therefore evaluated exactly in the stated relaxation. The cover solver removes duplicate/subset masks, forces unique gates in the reduced instance, then branches on an uncovered atom. It uses a lower bound from disjoint supports, and increases the allowed size from zero until a cover exists. The replay separately asserts that each returned bank really covers the unreduced atoms.

## Standalone JavaScript replay

~~~js
const rr=[{"t":[4,83,54,"-1013430850948736385620396616","00111000111111100001101101101101101011110001011100111011011111111111111011001111000"]},{"t":[4,83,54,"-329661329354970509162689425","00111010111111000000100011010110111010111101011101011111111111110101101101011010111"]}];
const pow3=Array.from({length:90},(_,i)=>3n**BigInt(i));
function dyad(L,h,c){
 const H=pow3[h],ca=27n*(2n**BigInt(L)+H),co=c-7n*H;
 if(!co)throw Error("zero");let v=0;for(let a=co;!(a&1n);a>>=1n)v++;
 for(let k=7;k<=Math.max(7,Math.floor((v+9)/3));k++){
  let t=3*k-4,N=t+3;
  let z=(ca*(1n<<BigInt(t))+co)&((1n<<BigInt(N))-1n);if(!z)return true;
  let s=0;while(!(z&1n)){s++;z>>=1n;}if(!(s%2)&&(z*H&((1n<<BigInt(Math.min(3,N-s)))-1n))===1n)return true;
 }return false;
}

const rows=(()=>{
function candidates(word,rmax){
 let j=83-rmax,h=0,c=-14n;for(let i=1;i<j;i++){c*=2n;if(word[i]==="1")c-=pow3[h++];}
 let cand=[];
 function dfs(r,h,c,ws,k){
  if(h+r<53)return;
  if(!r){if(dyad(83,h,c))cand.push([rmax-k,h,String(c),ws]);return;}
  dfs(r-1,h,2n*c,ws+"0",k===ws.length&&word[j+k]==="0"?k+1:k);
  dfs(r-1,h+1,2n*c-pow3[h],ws+"1",k===ws.length&&word[j+k]==="1"?k+1:k);
 }
 dfs(rmax,h,c,"",0);return cand;
}
return rr.map(x=>candidates(x.t[4],20));})();
const independent=((rows)=>{
const cap=150000,N=131072,marks=[23573,64920,89109,130456],P=14755320499n,J=3n**20n,K=92064214136n;
let primes=[],comp=new Uint8Array(cap+1);for(let n=2;n<=cap;n++)if(!comp[n]){if(n>=5)primes.push(n);for(let i=n*n;i<=cap;i+=n)comp[i]=1;}
function mp(a,n,p){let z=1;for(;n;n>>=1,a=a*a%p)if(n&1)z=z*a%p;return z}
function mm([a,b],[c,d],p){return [(a*c+6*b*d)%p,(a*d+b*c)%p]}
function uu(n,p){let z=[1,0],a=[5,2];for(;n;n>>=1,a=mm(a,a,p))if(n&1)z=mm(z,a,p);return z}
function g(a,b){while(b)[a,b]=[b,a%b];return a}
function md(k,p){let n=BigInt(p);return Number((k%n+n)%n)}
const pre=rows.map(xs=>xs.map(([r,h,c,w])=>{
 let H=3n**BigInt(h),ca=27n*(2n**83n+H),F=16n*H*P;
 return [r,h,F*8n*J*ca,F*(ca*K+16n*P*(BigInt(c)-7n*H)),w];
}).sort((a,b)=>a[0]-b[0]));

const B=[];for(let j=0;j<2;j++)for(let row of pre[j])if(row[0]<=(j?13:11))B.push([j,...row]);
const cover=[];
for(let p of primes){
 const d=p-(mp(6,(p-1)/2,p)===1?1:-1),step=g(d,N);
 const rs=[...new Set(marks.map(e=>e%step))].map(e=>mm([1,1],uu(e,p),p)),u=uu(step,p);
 const Y=[];
 for(let j=0;j<Math.min(8,d/step);j++)for(let k=0;k<rs.length;k++){
  const z=rs[k];Y.push(z[1]*z[1]%p);rs[k]=mm(z,u,p);
 }
 let mask=0n;
 for(let i=0;i<B.length;i++){
  const [,r,h,aa,bb]=B[i],a=md(aa,p),b=md(bb,p);let yes=false;
  const test=v=>{let y=(a*v+b)%p;return !y||mp(y,(p-1)/2,p)===1;};
  for(let y of Y)if(test(y)){yes=true;break;}
  if(!yes)for(let z of rs){
    for(let j=8;j<d/step;j++,z=mm(z,u,p))if(test(z[1]*z[1]%p)){yes=true;break;}
    if(yes)break;
  }
  if(!yes)mask|=1n<<BigInt(i);
 }
 if(mask)cover.push([p,mask.toString(16)]);
}
return [B.map(r=>r.slice(0,3)),cover];})(rows);
const linked=((rows)=>{
const cap=4000,N=131072,marks=[23573,64920,89109,130456],P=14755320499n,J=3n**20n,K=92064214136n;
let primes=[],comp=new Uint8Array(cap+1);for(let n=2;n<=cap;n++)if(!comp[n]){if(n>=5)primes.push(n);for(let i=n*n;i<=cap;i+=n)comp[i]=1;}
function mp(a,n,p){let z=1;for(;n;n>>=1,a=a*a%p)if(n&1)z=z*a%p;return z}
function mm([a,b],[c,d],p){return [(a*c+6*b*d)%p,(a*d+b*c)%p]}
function uu(n,p){let z=[1,0],a=[5,2];for(;n;n>>=1,a=mm(a,a,p))if(n&1)z=mm(z,a,p);return z}
function g(a,b){while(b)[a,b]=[b,a%b];return a}
function md(k,p){let n=BigInt(p);return Number((k%n+n)%n)}
const pre=rows.map(xs=>xs.map(([r,h,c,w])=>{
 let H=3n**BigInt(h),ca=27n*(2n**83n+H),F=16n*H*P;
 return [r,h,F*8n*J*ca,F*(ca*K+16n*P*(BigInt(c)-7n*H)),w];
}).sort((a,b)=>a[0]-b[0]));


const bank=primes.map(p=>{const d=p-(mp(6,(p-1)/2,p)===1?1:-1),step=g(d,N);
 const ys=marks.map(e=>{let z=mm([1,1],uu(e%step,p),p),u=uu(step,p),arr=[];
 for(let j=0;j<d/step;j++){arr.push(z[1]*z[1]%p);z=mm(z,u,p);}return [...new Set(arr)]});
 const sq=new Uint8Array(p);for(let j=0;j<p;j++)sq[j*j%p]=1;return [p,ys,sq]});

const B=[];
for(let j=0;j<2;j++)for(let row of pre[j])if(row[0]<=(j?13:12))B.push([j,...row]);
const cover=bank.map(([p,ys,sq])=>{
 let z=0n,i=0n;
 for(let [j,r,h,a,b,w] of B){
  const A=md(a,p),D=md(b,p);let m=0;for(let k=0;k<4;k++)if(!ys[k].some(y=>sq[(A*y+D)%p]))m|=1<<k;
  z|=BigInt(m)<<i;i+=4n;
 }
 return [p,z];
}).filter(x=>x[1]);
const n=4*B.length,F=(1n<<BigInt(n))-1n;
const pc=x=>{let z=0;while(x){x&=x-1n;z++}return z};
let left=F,greed=[];
while(left){let b=0,k=-1;for(let i=0;i<cover.length;i++){let n=pc(left&cover[i][1]);if(n>b){b=n;k=i;}}
 if(k<0)throw Error('uncovered');greed.push([cover[k][0],b]);left&=~cover[k][1];}
return [B.map(r=>r.slice(0,3)),cover.map(([p,m])=>[p,m.toString(16)]),greed];})(rows);

function solve(F,cs){
 const forced=[];while(F){
  let a=cs.filter(([p,m])=>F&m).map(([p,m])=>[p,F&m]);
  a=a.filter(([p,m],i)=>!a.some(([q,t],j)=>i!==j&&(m&t)===m&&(m!==t||q<p)));
  cs=a;let c1=0n,c2=0n;
  for(let [,m] of cs){c2|=c1&m;c1|=m;}
  if(c1!==F)throw Error('uncovered');
  let u=c1&~c2;if(!u)break;
  for(let [p,m] of cs)if(u&m){forced.push(p);F&=~m;}
 }
 let pts=[];for(let x=F;x;x&=x-1n){let a=x&-x;pts.push(cs.map(([,m],i)=>(m&a)?i:-1).filter(i=>i>=0));}
 const unique=[...new Map(pts.map(p=>[p.join(),p])).values()].sort((a,b)=>a.length-b.length);
 let w=unique.filter((a,i)=>!unique.slice(0,i).some(b=>b.every(j=>a.includes(j))));
 let best=null,nodes=0;
 function go(R,S){nodes++;
   if(!R.length){best=S;return true}
   if(S.length===limit)return false;
   let B=0n,l=0;
   for(let z of R){let m=z.reduce((mask,i)=>mask|(1n<<BigInt(i)),0n);if(!(B&m)){B|=m;l++;}}
   if(S.length+l>limit)return false;
   let T=R[0];for(let i of T){let z=R.filter(x=>!x.includes(i));if(go(z,[...S,i]))return true;}
   return false;
 }
 let limit=0;for(;limit<=25&&!go(w,[]);limit++);
 return {forced,reduced:[cs.length,w.length],limit,best:best?.map(i=>cs[i][0]),nodes};
}
function both(rows,raw,bits){
 let cs=raw.map(([p,m])=>[p,BigInt("0x"+m)]);
 return [-1,0,1].map(j=>{let f=0n;rows.forEach(([i],k)=>{if(j<0||j===i)f|=((1n<<BigInt(bits))-1n)<<BigInt(bits*k)});
 let z=solve(f,cs), sel=[...z.forced,...z.best]; if(sel.reduce((a,p)=>a|(cs.find(r=>r[0]===p)[1]&f),0n)!==f)throw Error('bad bank');return [j,sel,z.reduced,z.nodes];
 });
}
const actual=[both(...independent,1),both(linked[0],linked[1],4)];
const expected=[[[-1,[2017,2521,4801,5119,51199,52609,131071,7,127,2377,769,3583,31,29],[22,29],107],[0,[4801,5119,52609,131071,5,769,3583,317,31,1279,29],[19,21],28],[1,[2017,2521,51199,769,19,5119,1279,3583,131071,52609,29,1039],[33,64],206]],[[-1,[31,127,193,769,1279,3583,5,7,29,317],[2,0],1],[0,[31,127,193,769,1279,3583,5,7,317],[1,0],1],[1,[769,1279,7,3583,5,127,29,31],[7,7],9]]];
if(JSON.stringify(actual)!==JSON.stringify(expected))throw Error(JSON.stringify(actual));
console.log(actual);
~~~
